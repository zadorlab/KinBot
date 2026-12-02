"""Unit tests for bimolecular geometry and force helpers."""

import copy
import unittest
import os
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.calculators.calculator import Calculator, all_changes
from kinbot import bimol
from kinbot.bimol_network import symmetry_rmsd
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reactions.reac_abstraction import _roles, generate_encounters
from kinbot.stationary_pt import StationaryPoint


class ZeroCalculator(Calculator):
    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms=None, properties=('energy', 'forces'),
                  system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {'energy': 0., 'forces': np.zeros((len(atoms), 3))}


def stationary(atoms, mult):
    species = StationaryPoint('test', 0, mult,
                              atom=atoms.get_chemical_symbols(),
                              geom=atoms.positions.copy())
    species.characterize()
    return species


def combined(first, second, mult=2):
    atoms = list(first.atom) + list(second.atom)
    geom = np.vstack((first.geom, second.geom + np.array([6., 0., 0.])))
    species = StationaryPoint('bimol', 0, mult, atom=atoms, geom=geom,
                              fragA=first, fragB=second)
    species.characterize()
    return species


def default_parameters():
    with TemporaryDirectory() as directory:
        path = Path(directory, 'input.json')
        path.write_text(json.dumps({'barrier_threshold': 50.}))
        return Parameters(path).par


class TestBimol(unittest.TestCase):
    def setUp(self):
        # A theory change in one test must not restart another test's jobs.
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(directory.name)

    @classmethod
    def setUpClass(cls):
        cls.methane = stationary(molecule('CH4'), 1)
        cls.hydroxyl = stationary(molecule('OH'), 2)

    def test_fragment_roles_are_order_independent(self):
        forward = combined(self.methane, self.hydroxyl)
        reverse = combined(self.hydroxyl, self.methane)
        self.assertEqual(_roles(forward, [5, 1, 0]),
                         ((1, 0), (0, 1), (0, 0)))
        self.assertEqual(_roles(reverse, [0, 3, 2]),
                         ((0, 0), (1, 1), (1, 0)))

    def test_encounter_preserves_canonical_order(self):
        settings = bimol.DEFAULTS.copy()
        forward = combined(self.methane, self.hydroxyl)
        reverse = combined(self.hydroxyl, self.methane)
        first = next(generate_encounters(
            forward, self.methane.geom, self.hydroxyl.geom,
            [5, 1, 0], settings))[0]
        second = next(generate_encounters(
            reverse, self.hydroxyl.geom, self.methane.geom,
            [0, 3, 2], settings))[0]
        self.assertEqual(first.get_chemical_symbols(), forward.atom)
        self.assertEqual(second.get_chemical_symbols(), reverse.atom)
        # An O radical must approach the transferred H from outside the
        # bond-forming region in either fragment order.
        self.assertGreater(first.get_distance(5, 1), 3.)
        self.assertGreater(second.get_distance(0, 3), 3.)
        np.testing.assert_allclose(first.positions[:5], self.methane.geom)
        np.testing.assert_allclose(second.positions[2:], self.methane.geom)

    def test_explicit_shorter_encounter_gap(self):
        settings = bimol.validate_search_kwargs({'encounter_extra_distance': 1.})
        for species, instance in (
                (combined(self.methane, self.hydroxyl), [5, 1, 0]),
                (combined(self.hydroxyl, self.methane), [0, 3, 2])):
            encounter, _ = next(generate_encounters(
                species, species.fragA.geom, species.fragB.geom, instance, settings))
            self.assertAlmostEqual(encounter.get_distance(*instance[:2]), 1.97)

    def test_open_direction_environments(self):
        atomic = stationary(Atoms('Cl', positions=[[0., 0., 0.]]), 2)
        self.assertEqual(len(bimol.open_directions(
            atomic, atomic.geom, 0)), 1)
        oh_direction = bimol.open_directions(
            self.hydroxyl, self.hydroxyl.geom, 0)[0]
        oh_bond = bimol.unit_vector(
            self.hydroxyl.geom[1] - self.hydroxyl.geom[0])
        angle = np.degrees(np.arccos(np.dot(oh_direction, oh_bond)))
        self.assertAlmostEqual(angle, 104.5, places=6)

        methyl = stationary(molecule('CH3'), 2)
        directions = bimol.open_directions(methyl, methyl.geom, 0)
        self.assertEqual(len(directions), 2)
        np.testing.assert_allclose(directions[0], -directions[1])
        for neighbor in np.flatnonzero(methyl.bond01[0]):
            bond = bimol.unit_vector(methyl.geom[neighbor] - methyl.geom[0])
            self.assertAlmostEqual(np.dot(directions[0], bond), 0., places=6)

    def test_approach_schedule(self):
        settings = bimol.DEFAULTS.copy()
        directions = list(bimol.approach_directions(
            np.array([0., 0., 1.]), settings))
        self.assertEqual(len(directions), 13)
        angles = [round(np.degrees(np.arccos(direction[2])))
                  for direction in directions]
        self.assertEqual(angles.count(0), 1)
        self.assertEqual(angles.count(20), 4)
        self.assertEqual(angles.count(40), 4)
        self.assertEqual(angles.count(60), 4)

    def test_linear_bias_force_signs(self):
        atoms = Atoms(['C', 'H', 'O'], positions=[[0., 0., 0.],
                                                  [1., 0., 0.],
                                                  [3., 0., 0.]])
        atoms.calc = ZeroCalculator()
        settings = {'break_scale': 1., 'form_scale': 1.}
        atoms.set_constraint(bimol._bias_constraints(
            1., [[2, 1]], [[1, 0]], settings))
        forces = atoms.get_forces()
        np.testing.assert_allclose(forces, [[-1., 0., 0.],
                                           [2., 0., 0.],
                                           [-1., 0., 0.]])
        self.assertAlmostEqual(atoms.get_potential_energy(), 1.)
        self.assertAlmostEqual(
            atoms.get_potential_energy(apply_constraint=False), 0.)

    def test_force_path_frames_do_not_retain_bias(self):
        atoms = Atoms(['O', 'H', 'C'], positions=[[3., 0., 0.],
                                                  [1., 0., 0.],
                                                  [0., 0., 0.]])
        settings = bimol.DEFAULTS.copy()
        settings['path_steps'] = 1
        with TemporaryDirectory() as directory:
            trial = bimol._trial(
                atoms, .1, [[0, 1]], [[1, 2]], ZeroCalculator(),
                settings, Path(directory))
        self.assertTrue(trial['frames'])
        self.assertTrue(all(not frame.constraints
                            for frame in trial['frames']))

    def test_force_path_starts_at_first_nonzero_force(self):
        species = combined(self.hydroxyl, self.methane)
        encounter = Atoms(species.atom, positions=species.geom)
        settings = bimol.DEFAULTS.copy()
        settings.update({'force_max': .2, 'force_levels': 3})
        forces = []
        directories = []

        def trial(start, force, formed, broken, calculator, settings,
                  directory, **kwargs):
            forces.append(force)
            directories.append(directory.name)
            return {'force': force, 'atoms': start.copy(), 'frames': [],
                    'product': False, 'first_product': None,
                    'record': {'force': force}}

        with TemporaryDirectory() as directory, \
                patch.object(bimol, '_trial', side_effect=trial):
            bimol._force_path(
                encounter, [[0, 3]], [[3, 2]], ZeroCalculator(), settings,
                Path(directory))
        self.assertEqual(forces, [.1, .2])
        self.assertEqual(directories, ['001_coarse', '002_coarse'])

    def test_expected_graphs_are_order_independent(self):
        forward = combined(self.methane, self.hydroxyl)
        reverse = combined(self.hydroxyl, self.methane)
        reactant, product = bimol._expected_graphs(
            forward, [[5, 1]], [[1, 0]])
        self.assertIn((0, 1), reactant)
        self.assertNotIn((0, 1), product)
        self.assertIn((1, 5), product)
        reactant, product = bimol._expected_graphs(
            reverse, [[0, 3]], [[3, 2]])
        self.assertIn((2, 3), reactant)
        self.assertNotIn((2, 3), product)
        self.assertIn((0, 3), product)

    def test_search_retains_every_saddle_without_running_irc(self):
        species = combined(self.hydroxyl, self.methane)
        encounter = Atoms(species.atom, positions=species.geom)
        candidate = {'atoms': encounter, 'mode': np.ones(3 * species.natom)}
        poses = [(encounter, {'pose': index, 'angle': 180., 'r_ah': 2.})
                 for index in range(2)]
        result = {'saddle': True, 'converged': True}
        with TemporaryDirectory() as directory, \
                patch.object(bimol, '_collision_free', return_value=True), \
                patch.object(bimol, '_force_path',
                             return_value=([candidate], {'status': 'ok'})), \
                patch.object(bimol, '_refine_candidate',
                             return_value=(result, encounter)), \
                patch.object(bimol, '_irc_endpoints',
                             side_effect=AssertionError):
            status, geometries, metadata = bimol.find_ts_candidates(
                species, [self.hydroxyl.geom], [self.methane.geom],
                [0, 3, 2], [[0, 3]], [[3, 2]],
                lambda *args: iter(poses), ZeroCalculator(), directory,
                {'sequential': False})
        self.assertEqual(status, 0)
        self.assertEqual(len(geometries), 2)
        self.assertEqual(len(metadata['candidates']), 2)

    def test_one_failed_pose_does_not_discard_other_saddles(self):
        species = combined(self.hydroxyl, self.methane)
        encounter = Atoms(species.atom, positions=species.geom)
        candidate = {'atoms': encounter, 'mode': np.ones(3 * species.natom)}
        poses = [(encounter.copy(), {'pose': index, 'angle': 180.})
                 for index in range(2)]
        with TemporaryDirectory() as directory, \
                patch.object(bimol, '_collision_free', return_value=True), \
                patch.object(bimol, '_force_path', side_effect=[
                    RuntimeError('one bad pose'),
                    ([candidate], {'status': 'ok'}),
                ]), \
                patch.object(bimol, '_refine_candidate', return_value=(
                    {'saddle': True, 'converged': True}, encounter)):
            status, geometries, metadata = bimol.find_ts_candidates(
                species, [self.hydroxyl.geom], [self.methane.geom],
                [0, 3, 2], [[0, 3]], [[3, 2]],
                lambda *args: iter(poses), ZeroCalculator(), directory,
                {'sequential': False})
        self.assertEqual(status, 0)
        self.assertEqual(len(geometries), 1)
        self.assertEqual(metadata['attempts'][0]['status'], 'error')
        self.assertEqual(metadata['attempts'][1]['conformers'], [0, 0])

    @patch('kinbot.qc.connect')
    def test_l0_command_is_independent_from_l1(self, _):
        parameters = default_parameters()
        parameters.update({'bimol': 1, 'qc_command': '/opt/qchem',
                           'l0_qc_command': '/opt/qchem-l0'})
        qc = QuantumChemistry(parameters)
        self.assertEqual(qc.qc_command, '/opt/qchem')
        self.assertEqual(qc.for_level('l0').qc_command, '/opt/qchem-l0')

        parameters['l0_qc_command'] = ''
        Path('different_command').mkdir()
        os.chdir('different_command')
        qc = QuantumChemistry(parameters)
        self.assertEqual(qc.for_level('l0').qc_command, 'g16')

    @patch('kinbot.qc.connect')
    def test_l0_sella_defaults_do_not_mutate_l1_settings(self, _):
        parameters = default_parameters()
        parameters.update({'qc': 'gauss', 'use_sella': 0,
                           'l0_qc': 'orca', 'sella_kwargs': {}})
        qc = QuantumChemistry(parameters)
        level = qc.for_level('l0')
        self.assertEqual(qc.par['sella_kwargs'], {})
        self.assertTrue(level.par['sella_kwargs']['internal'])
        self.assertFalse(qc.use_sella)
        self.assertTrue(level.use_sella)

    @patch('kinbot.qc.connect')
    def test_queue_limit_one_allows_the_first_job(self, _):
        parameters = default_parameters()
        parameters.update({'queuing': 'slurm', 'queue_job_limit': 1,
                           'username': 'guest'})
        qc = QuantumChemistry(parameters)
        with patch('kinbot.qc.subprocess.check_output', return_value=b''):
            self.assertEqual(qc.limit_jobs(), 0)

    def test_failed_l1_refinement_keeps_valid_l0_ts(self):
        with TemporaryDirectory() as directory:
            old = Path.cwd()
            path = Path(directory, 'bimol/search/c0000_0001/p002/candidate_03')
            try:
                os.chdir(directory)
                path.mkdir(parents=True)
                Path(path, 'result.json').write_text(
                    json.dumps({'saddle': True}))
                reaction = SimpleNamespace(
                    search_parent='search',
                    search_candidate={'directory': str(path)})
                bimol.update_bimol_status(reaction, l1_valid=False,
                                          final_status='failed')
            finally:
                os.chdir(old)
            result = json.loads(Path(path, 'result.json').read_text())
            self.assertFalse(result['l1_valid'])
            old = Path.cwd()
            try:
                os.chdir(directory)
                bimol.update_bimol_status(reaction, l1_valid=True,
                                          final_status='final_irc_valid')
            finally:
                os.chdir(old)
            result = json.loads(Path(path, 'result.json').read_text())
            self.assertTrue(result['l1_valid'])

    def test_symmetry_rmsd_handles_equivalent_atom_permutations(self):
        first = stationary(molecule('CH4'), 1)
        order = [0, 2, 1, 3, 4]
        second = stationary(Atoms(
            [first.atom[index] for index in order],
            positions=first.geom[order]), 1)
        self.assertLess(symmetry_rmsd(first, second), 1.e-5)

    def test_symmetry_rmsd_handles_reflections(self):
        species = combined(self.hydroxyl, self.methane)
        geom = species.geom + np.random.default_rng(7).normal(
            0., .13, species.geom.shape)
        reflected = geom * [-1., 1., 1.]
        self.assertLess(symmetry_rmsd(
            species, species, geom, reflected,
            [0, 3, 2], [0, 3, 2]), 1.e-5)
        self.assertGreater(symmetry_rmsd(
            species, species, geom, reflected,
            [0, 3, 2], [0, 3, 2], allow_reflection=False), .05)

    def test_symmetry_rmsd_preserves_bond_order_labels(self):
        first = stationary(molecule('CH4'), 1)
        second = copy.deepcopy(first)
        second.bond[0][1] = second.bond[1][0] = 2
        for matrix in second.bonds:
            matrix[0][1] = matrix[1][0] = 2
        self.assertTrue(np.isinf(symmetry_rmsd(first, second)))

    def test_l0_clustering_collapses_symmetry_equivalent_sites(self):
        species = combined(self.hydroxyl, self.methane)
        first = SimpleNamespace(instance_name='first', instance=[0, 3, 2],
                                family_name='abstraction')
        second = SimpleNamespace(instance_name='second', instance=[0, 4, 2],
                                 family_name='abstraction')
        permuted = species.geom.copy()
        permuted[[3, 4]] = permuted[[4, 3]]
        entries = [
            {'reaction': first, 'candidate': {
                'geometry': species.geom.tolist(),
                'result': {'energy': -10.}}},
            {'reaction': second, 'candidate': {
                'geometry': permuted.tolist(),
                'result': {'energy': -10.}}},
        ]
        groups = bimol.cluster_candidates(
            species, entries, .1, .25)
        self.assertEqual(len(groups), 1)
        self.assertEqual(len(groups[0]), 2)

    def test_l0_clustering_collapses_mirrored_candidates(self):
        species = combined(self.hydroxyl, self.methane)
        reaction = SimpleNamespace(instance_name='first',
                                   instance=[0, 3, 2],
                                   family_name='abstraction')
        geom = species.geom + np.random.default_rng(7).normal(
            0., .13, species.geom.shape)
        entries = [
            {'reaction': reaction, 'candidate': {
                'geometry': geom.tolist(), 'result': {'energy': -10.}}},
            {'reaction': SimpleNamespace(
                instance_name='second', instance=[0, 3, 2],
                family_name='abstraction'), 'candidate': {
                    'geometry': (geom * [-1., 1., 1.]).tolist(),
                    'result': {'energy': -10.}}},
        ]
        groups = bimol.cluster_candidates(species, entries, .1, .25)
        self.assertEqual(len(groups), 1)
