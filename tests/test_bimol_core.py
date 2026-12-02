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
from kinbot import bimol, symmetry
from kinbot.bimol_network import BimolecularNetwork, symmetry_rmsd
from kinbot.optimize import Optimize
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.reactions.reac_abstraction import (
    Abstraction, _roles, generate_encounters)
from kinbot.stationary_pt import StationaryPoint
from kinbot.species_routing import routing_name
from kinbot.stereochemistry import (assign_optical_metadata,
                                     conformer_symmetry, optical_isomers,
                                     refine_equivalence_group,
                                     stereotopic_hydrogen_equivalence)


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

    def test_reaction_finder_is_order_independent(self):
        parameters = {
            'bimol_families': ['abstraction'],
            'skip_families': ['none'],
            'specific_reaction': 0,
            'break_bonds': [],
            'form_bonds': [],
            'ringrange': [3, 9],
            'one_reaction_comb': 0,
            'one_reaction_fam': 0,
            'scan_step': 20,
        }
        forward = combined(self.methane, self.hydroxyl)
        reverse = combined(self.hydroxyl, self.methane)
        ReactionFinderBimol(forward, parameters, None).find_reactions()
        ReactionFinderBimol(reverse, parameters, None).find_reactions()
        self.assertEqual(forward.reac_inst, [[5, 1, 0]])
        self.assertEqual(reverse.reac_inst, [[0, 3, 2]])
        self.assertTrue(all(type(index) is int
                            for index in forward.reac_inst[0]
                            + reverse.reac_inst[0]))
        self.assertEqual(forward.reac_obj[0].stereopath_id,
                         reverse.reac_obj[0].stereopath_id)
        self.assertEqual(forward.reac_obj[0].site_degeneracy, 4)
        order = [0, 3, 1, 4, 2]
        permuted_methane = stationary(Atoms(
            [self.methane.atom[index] for index in order],
            positions=self.methane.geom[order]), 1)
        permuted = combined(permuted_methane, self.hydroxyl)
        ReactionFinderBimol(permuted, parameters, None).find_reactions()
        self.assertEqual(forward.reac_obj[0].stereopath_id,
                         permuted.reac_obj[0].stereopath_id)

    def test_isobutane_site_degeneracies_are_one_and_nine(self):
        parameters = {
            'bimol_families': ['abstraction'],
            'skip_families': ['none'],
            'specific_reaction': 0,
            'break_bonds': [],
            'form_bonds': [],
            'ringrange': [3, 9],
            'one_reaction_comb': 0,
            'one_reaction_fam': 0,
            'scan_step': 20,
        }
        cluster_parameters = {'bimol_energy_tolerance': 0.25,
                              'bimol_basin_rmsd': 0.15,
                              'bimol_ts_rmsd': 0.10}
        isobutane = stationary(molecule('isobutane'), 1)
        for first, second in ((self.hydroxyl, isobutane),
                              (isobutane, self.hydroxyl)):
            species = combined(first, second)
            species.energy = species.zpe = 0.
            ReactionFinderBimol(species, parameters, None).find_reactions()
            network = BimolecularNetwork(species, cluster_parameters)
            degeneracies = sorted(network._site_degeneracy([reaction])
                                  for reaction in species.reac_obj)
            self.assertEqual(degeneracies, [1, 9])

    def test_oxygen_abstraction_keeps_spin_and_groups_equivalent_sites(self):
        parameters = default_parameters()
        parameters['bimol_families'] = ['abstraction']
        ethane = stationary(molecule('C2H6'), 1)
        for mult in (1, 3):
            oxygen = stationary(molecule('O2'), mult)
            self.assertEqual(oxygen.bond[0][1], 2)
            self.assertFalse(np.any(oxygen.rads))
            original_bonds = oxygen.bond.copy()
            original_radicals = copy.deepcopy(oxygen.rads)
            path_ids = []
            for first, second in ((ethane, oxygen), (oxygen, ethane)):
                with self.subTest(mult=mult, oxygen_first=first is oxygen):
                    species = combined(first, second, mult=mult)
                    ReactionFinderBimol(species, parameters, None).find_reactions()
                    self.assertEqual(len(species.reac_obj), 1)
                    reaction = species.reac_obj[0]
                    path_ids.append(reaction.stereopath_id)
                    a, h, d = reaction.instance
                    self.assertEqual([species.atom[i] for i in (a, h, d)],
                                     ['O', 'H', 'C'])
                    self.assertEqual(len(reaction.site_members['abstractor']), 2)
                    self.assertEqual(len(reaction.site_members['transferred_atom']), 6)
                    self.assertEqual(reaction.site_degeneracy, 12)
                    self.assertEqual(_roles(species, reaction.instance)[0][0],
                                     0 if first is oxygen else 1)
                    self.assertEqual(species.mult, mult)
                    self.assertEqual(oxygen.mult, mult)
                    np.testing.assert_array_equal(oxygen.bond, original_bonds)
                    np.testing.assert_array_equal(oxygen.rads, original_radicals)
                    encounter, _ = next(generate_encounters(
                        species, first.geom, second.geom, reaction.instance,
                        bimol.DEFAULTS.copy()))
                    self.assertTrue(np.all(np.isfinite(encounter.positions)))
                    oxygen_atoms = reaction.site_members['abstractor']
                    self.assertAlmostEqual(encounter.get_distance(*oxygen_atoms),
                                           np.linalg.norm(oxygen.geom[0] - oxygen.geom[1]))
                    data = reaction.get_bimol_search_data()
                    self.assertEqual(data['formed_bonds'], [[a, h]])
                    self.assertEqual(data['broken_bonds'], [[h, d]])
            self.assertEqual(path_ids[0], path_ids[1])

    def test_oxygen_exception_does_not_enable_other_closed_shell_abstractors(self):
        parameters = default_parameters()
        parameters['bimol_families'] = ['abstraction']
        for formula in ('N2', 'H2O2'):
            with self.subTest(formula=formula):
                abstractor = stationary(molecule(formula), 1)
                species = combined(self.methane, abstractor, mult=1)
                ReactionFinderBimol(species, parameters, None).find_reactions()
                self.assertEqual(species.reac_inst, [])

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

    def test_l0_backend_default_is_scoped_to_bimolecular_runs(self):
        with TemporaryDirectory() as directory:
            inherited = Path(directory, 'inherited.json')
            inherited.write_text(json.dumps({
                'qc': 'qchem', 'qc_command': 'qchem',
                'barrier_threshold': 50.,
                'semi_emp_conformer_search': 1,
                'semi_emp_method': 'pm7',
            }))
            parameters = Parameters(inherited).par
            self.assertEqual(parameters['l0_qc'], '')
            from kinbot.theory import resolve_profiles
            self.assertEqual(resolve_profiles(parameters), {})
            bimol_profiles = resolve_profiles({**parameters, 'bimol': 1})
            self.assertEqual(bimol_profiles['l0'].calculator, 'gaussian')
            self.assertEqual(parameters['l0_conformer_search'], 1)
            self.assertEqual(parameters['l0_method'], 'pm7')

            explicit = Path(directory, 'explicit.json')
            explicit.write_text(json.dumps({
                'qc': 'qchem', 'qc_command': 'qchem',
                'barrier_threshold': 50.,
                'l0_qc': 'orca', 'l0_qc_command': 'orca',
            }))
            self.assertEqual(Parameters(explicit).par['l0_qc'], 'orca')

    def test_fairchem_l1_rotors_ignore_method_basis_placeholders(self):
        with TemporaryDirectory() as directory:
            path = Path(directory, 'fairchem.json')
            path.write_text(json.dumps({
                'barrier_threshold': 50.,
                'qc': 'fc',
                'qc_command': 'python',
                'fc_model_path': 'uma-m-1p1',
                'rotor_scan': 1,
            }))
            parameters = Parameters(path).par
        self.assertEqual(parameters['qc'], 'fc')
        self.assertNotEqual(parameters['method'].lower(),
                            parameters['high_level_method'].lower())

    def test_l2_without_conformer_search_requires_expert_opt_in(self):
        with TemporaryDirectory() as directory:
            path = Path(directory, 'l2.json')
            path.write_text(json.dumps({
                'barrier_threshold': 50.,
                'high_level': 1,
                'allow_l2_without_conf': 1,
            }))
            parameters = Parameters(path).par
        self.assertEqual(parameters['allow_l2_without_conf'], 1)
        self.assertEqual(parameters['conformer_search'], 0)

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
    def test_l0_conformer_submission_uses_the_l0_backend(self, _):
        parameters = default_parameters()
        parameters.update({'qc': 'qchem', 'qc_command': 'qchem',
                           'l0_qc': 'orca', 'l0_qc_command': 'orca'})
        qc = QuantumChemistry(parameters)
        species = copy.deepcopy(self.methane)
        with TemporaryDirectory() as directory:
            old = Path.cwd()
            try:
                os.chdir(directory)
                Path('conf').mkdir()
                with patch.object(
                        QuantumChemistry, 'submit_qc', autospec=True,
                        return_value=0) as submit:
                    qc = QuantumChemistry(parameters)
                    qc.qc_conf(species, species.geom, 0, semi_emp=1)
                self.assertEqual(submit.call_args.args[0].qc, 'orca')
            finally:
                os.chdir(old)

    @patch('kinbot.qc.connect')
    def test_l0_conformer_state_is_initialized(self, _):
        parameters = default_parameters()
        qc = QuantumChemistry(parameters)
        optimization = Optimize(
            copy.deepcopy(self.methane), parameters, qc)
        self.assertEqual(optimization.ssemi_empconf, -1)

    @patch('kinbot.qc.connect')
    def test_l0_search_job_files_are_nested_under_bimol(self, _):
        parameters = default_parameters()
        qc = QuantumChemistry(parameters)
        species = combined(self.hydroxyl, self.methane)
        reaction = Abstraction(species, qc, parameters, [0, 3, 2], 'search')
        with TemporaryDirectory() as directory:
            old = Path.cwd()
            try:
                os.chdir(directory)
                with patch.object(qc, 'submit_qc', return_value=1):
                    qc.qc_bimol_search(reaction)
                script = Path(bimol.search_job('search', sequential=True) + '.py')
                self.assertTrue(script.is_file())
                self.assertTrue(Path('perm/bimol/search').is_dir())
                compile(script.read_text(), str(script), 'exec')
                self.assertIn("_bimol_guess_sequential.done'", script.read_text())
                self.assertIn('os.replace(pkl_temporary, pkl_file)',
                              script.read_text())
                self.assertIn('os.replace(done_temporary, done_file)',
                              script.read_text())
                candidate = {
                    'validation_directory':
                        'bimol/unique_candidates/candidate_000',
                    'candidate': {'geometry': species.geom.tolist()},
                }
                with patch.object(qc, 'submit_qc', return_value=1):
                    qc.qc_bimol_irc(reaction, candidate)
                irc_script = Path(candidate['validation_directory'],
                                  'candidate_000_bimol_irc.py')
                compile(irc_script.read_text(), str(irc_script), 'exec')
                self.assertIn("_bimol_irc.done'", irc_script.read_text())
                self.assertIn('os.replace(pkl_temporary, pkl_file)',
                              irc_script.read_text())
                self.assertIn('os.replace(done_temporary, done_file)',
                              irc_script.read_text())
            finally:
                os.chdir(old)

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

    def test_stereotopic_hydrogen_classes_are_refined_selectively(self):
        ethanol = StationaryPoint('ethanol', 0, 1, smiles='CCO')
        ethanol.characterize()
        ethanol_ch2 = next(group for group in ethanol.atom_eqv
                           if len(group) == 2
                           and ethanol.atom[group[0]] == 'H')
        classes = refine_equivalence_group(ethanol, ethanol_ch2)
        self.assertEqual(len(classes), 1)
        self.assertEqual(classes[0]['relation'], 'enantiotopic')

        chiral = StationaryPoint('chiral', 0, 1, smiles='CC(O)CC')
        chiral.characterize()
        chiral_ch2 = next(group for group in chiral.atom_eqv
                          if len(group) == 2
                          and chiral.atom[group[0]] == 'H')
        classes = refine_equivalence_group(chiral, chiral_ch2)
        self.assertEqual([len(item['members']) for item in classes], [1, 1])
        self.assertTrue(all(item['relation'] == 'diastereotopic'
                            for item in classes))
        refined = stereotopic_hydrogen_equivalence(chiral)
        self.assertTrue(all(not set(chiral_ch2).issubset(group)
                            for group in refined))

    def test_abstraction_site_degeneracy_uses_stereotopic_class(self):
        hydrogen = stationary(Atoms('H', positions=[[0., 0., 0.]]), 2)
        species = combined(hydrogen, stationary(molecule('CH3OH'), 1))
        par = default_parameters()
        par.update({'bimol_families': ['abstraction'],
                    'skip_families': []})
        ReactionFinderBimol(species, par, None).find_reactions()
        methyl = next(reaction for reaction in species.reac_obj
                      if species.atom[reaction.instance[2]] == 'C')
        hydroxyl = next(reaction for reaction in species.reac_obj
                        if species.atom[reaction.instance[2]] == 'O')
        self.assertEqual(methyl.site_degeneracy, 3)
        self.assertEqual(hydroxyl.site_degeneracy, 1)
        self.assertNotEqual(methyl.stereopath_id, hydroxyl.stereopath_id)

    def test_configured_reactant_pairs_have_distinct_reaction_names(self):
        hydrogen = stationary(Atoms('H', positions=[[0., 0., 0.]]), 2)
        pairs = []
        for smiles in ('C[C@H](O)[C@H](F)C', 'C[C@H](O)[C@@H](F)C'):
            fragment = StationaryPoint('configured', 0, 1, smiles=smiles)
            fragment.characterize()
            species = combined(hydrogen, fragment)
            par = default_parameters()
            par.update({'bimol_families': ['abstraction'], 'skip_families': []})
            ReactionFinderBimol(species, par, None).find_reactions()
            self.assertTrue(species.reac_name)
            self.assertTrue(all(name.startswith(routing_name(species) + '_abstraction_')
                                for name in species.reac_name))
            pairs.append(species)
        self.assertEqual(pairs[0].chemid, pairs[1].chemid)
        self.assertTrue(set(pairs[0].reac_name).isdisjoint(pairs[1].reac_name))

    def test_abstraction_enumerates_diastereotopic_hydrogens_separately(self):
        hydrogen = stationary(Atoms('H', positions=[[0., 0., 0.]]), 2)
        donor = StationaryPoint('chiral', 0, 1, smiles='CC(O)CC')
        donor.characterize()
        ch2_hydrogens = next(group for group in donor.atom_eqv
                             if len(group) == 2
                             and donor.atom[group[0]] == 'H')
        species = combined(hydrogen, donor)
        par = default_parameters()
        par.update({'bimol_families': ['abstraction'],
                    'skip_families': []})
        ReactionFinderBimol(species, par, None).find_reactions()
        reactions = [reaction for reaction in species.reac_obj
                     if reaction.instance[1] - 1 in ch2_hydrogens]
        self.assertEqual(len(reactions), 2)
        self.assertEqual({reaction.site_degeneracy for reaction in reactions},
                         {1})
        self.assertEqual(len({reaction.stereopath_id
                              for reaction in reactions}), 2)
        self.assertTrue(all(
            reaction.site_relations['transferred_atom'] == 'diastereotopic'
            for reaction in reactions))

    def test_chiral_partner_splits_an_enantiotopic_donor_pair(self):
        abstractor = StationaryPoint(
            'chiral_radical', 0, 2, smiles='[CH2]C(O)C')
        abstractor.characterize()
        donor = StationaryPoint('ethanol', 0, 1, smiles='CCO')
        donor.characterize()
        ch2_hydrogens = next(group for group in donor.atom_eqv
                             if len(group) == 2
                             and donor.atom[group[0]] == 'H')
        species = combined(abstractor, donor)
        par = default_parameters()
        par.update({'bimol_families': ['abstraction'],
                    'skip_families': []})
        ReactionFinderBimol(species, par, None).find_reactions()
        reactions = [reaction for reaction in species.reac_obj
                     if reaction.instance[1] - abstractor.natom
                     in ch2_hydrogens]
        self.assertEqual(len(reactions), 2)
        self.assertTrue(all(not reaction.allow_reflection
                            for reaction in reactions))
        self.assertTrue(all(reaction.site_degeneracy == 1
                            for reaction in reactions))

    def test_stereopath_labels_protect_candidate_clustering(self):
        species = combined(self.hydroxyl, self.methane)
        first = SimpleNamespace(
            family_name='abstraction', instance=[0, 3, 2],
            instance_name='first', stereopath_id='path-a')
        second = SimpleNamespace(
            family_name='abstraction', instance=[0, 3, 2],
            instance_name='second', stereopath_id='path-b')
        candidate = {'geometry': species.geom.tolist(),
                     'result': {'energy': -1.}}
        groups = bimol.cluster_candidates(species, [
            {'reaction': first, 'candidate': candidate},
            {'reaction': second, 'candidate': copy.deepcopy(candidate)},
        ], .1, .25)
        self.assertEqual(len(groups), 2)

    def test_meoh_h_optical_pair_is_detected_from_one_ts(self):
        atom = ['H', 'C', 'O', 'H', 'H', 'H', 'H']
        geometries = [
            np.array([
                [1.1835208457, -1.9348098265, 1.2141312249],
                [-.1311901453, -.6527442162, -.1266704555],
                [.0478598973, .6695002198, .2355193476],
                [.5991135594, -1.4151544987, .6269793071],
                [.1867250011, -.9039052140, -1.1396078245],
                [-1.1487191912, -.9610381242, .0923166505],
                [.9109040165, .9707515896, -.0637243247],
            ]),
            np.array([
                [1.4808507459, 1.5145045743, -1.0093746777],
                [-.0208370909, -.6393750782, -.1409279628],
                [-.1506027260, .7441295391, .0534346826],
                [.9039927188, -1.0380903984, .2830089931],
                [-.1093756215, -.9246895406, -1.1919996296],
                [-.8610744344, -1.0810138823, .4022870813],
                [.7693132164, 1.2952935227, -.5305860609],
            ]),
        ]
        expected = [2, 1]
        transfers = [3, 6]
        for geom, count, transferred in zip(
                geometries, expected, transfers):
            species = StationaryPoint(
                'ts', 0, 2, atom=atom, geom=geom, wellorts=1)
            bonds = [(1, 2), (1, 3), (1, 4), (1, 5), (2, 6),
                     (0, transferred)]
            matrix = np.zeros((len(atom), len(atom)), dtype=int)
            for first, second in bonds:
                matrix[first, second] = matrix[second, first] = 1
            species.bond = matrix
            species.bond01 = matrix.copy()
            species.bonds = [matrix.copy()]
            species.characterize(bond_mx=matrix)
            optical, mirror_rmsd = optical_isomers(species)
            self.assertEqual(optical, count)
            self.assertGreater(mirror_rmsd, .4 if count == 2 else 0.)
            if count == 1:
                self.assertLess(mirror_rmsd, .01)
            symmetry.calculate_symmetry(species)
            metadata = assign_optical_metadata(species)
            self.assertEqual(metadata['nopt'], 1)
            self.assertEqual(metadata['optical_isomers'], count)
            if count == 2:
                species.conformer_geom = [geom, geom * [-1., 1., 1.]]
                species.conformer_index = [2, 7]
                conformers = conformer_symmetry(species)
                self.assertEqual([item['index'] for item in conformers],
                                 [2, 7])
                self.assertTrue(all(item['optical_isomers'] == 2
                                    for item in conformers))

    def test_selected_properties_come_from_one_database_row(self):
        species = combined(self.hydroxyl, self.methane)
        selected_geom = species.geom + .25
        row = SimpleNamespace(
            name='selected', id=1,
            positions=selected_geom,
            data={'energy': -27.211386245988,
                  'zpe': .0123,
                  'frequencies': [-321., 45.],
                  'hess': np.eye(3 * species.natom)})
        qc = SimpleNamespace(
            db=SimpleNamespace(select=lambda name: iter([row])))
        bimol.load_calculation_record(species, qc, 'selected')
        np.testing.assert_allclose(species.geom, selected_geom)
        self.assertAlmostEqual(species.energy, -1.)
        self.assertEqual(species.zpe, .0123)
        self.assertEqual(species.freq, [-321., 45.])
        self.assertEqual(species.reduced_freqs, species.freq)
        self.assertTrue(species.hess)
        self.assertEqual(species.source_job, 'selected')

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

    def test_network_ids_ignore_fragment_and_atom_order(self):
        forward = combined(self.hydroxyl, self.methane)
        order = list(range(self.hydroxyl.natom, forward.natom)) \
            + list(range(self.hydroxyl.natom))
        reverse = StationaryPoint(
            'reverse', 0, 2,
            atom=[forward.atom[index] for index in order],
            geom=forward.geom[order], fragA=self.methane,
            fragB=self.hydroxyl)
        reverse.characterize()
        for species in (forward, reverse):
            species.energy = species.zpe = 0.
            species.reac_obj = []
            species.reac_ts_done = []
        parameters = {'bimol_energy_tolerance': 0.25,
                      'bimol_basin_rmsd': 0.15,
                      'bimol_ts_rmsd': 0.10}
        first = BimolecularNetwork(forward, parameters)
        second = BimolecularNetwork(reverse, parameters)
        self.assertEqual(set(first.nodes), set(second.nodes))

        for network, species, name in ((first, forward, 'first'),
                                       (second, reverse, 'second')):
            network._cluster_complexes([{
                'fragments': network._fragment_key(
                    [species.fragA, species.fragB]),
                'species': species,
                'reaction': SimpleNamespace(instance_name=name),
            }], 'rc')
        first_ids = {node_id for node_id in first.nodes
                     if node_id.startswith('rc_')}
        second_ids = {node_id for node_id in second.nodes
                      if node_id.startswith('rc_')}
        self.assertEqual(first_ids, second_ids)

    def test_fragment_identity_includes_charge_and_multiplicity(self):
        neutral = copy.deepcopy(self.hydroxyl)
        ion = copy.deepcopy(self.hydroxyl)
        ion.charge = 1
        self.assertNotEqual(
            BimolecularNetwork._fragment_key([neutral]),
            BimolecularNetwork._fragment_key([ion]))

    def test_fragment_identity_preserves_fixed_enantiomers(self):
        point = StationaryPoint('chiral', 0, 1, smiles='C[C@H](O)CC')
        point.characterize()
        mirror = copy.copy(point)
        mirror.geom = point.geom * [-1., 1., 1.]
        self.assertNotEqual(BimolecularNetwork._fragment_key([point]),
                            BimolecularNetwork._fragment_key([mirror]))

    def test_l0_endpoint_records_its_geometry_and_configured_identity(self):
        atoms = molecule('CH4')
        atoms.info.update(charge=0, spin=1)
        graph = bimol._bond_graph(atoms)
        with TemporaryDirectory() as directory, patch('kinbot.bimol.Sella') as optimizer:
            optimizer.return_value.run.return_value = False
            record, final = bimol._endpoint(atoms, ZeroCalculator(),
                {'endpoint_fmax': .05, 'endpoint_steps': 2},
                (graph, set(), [], []), Path(directory))
        self.assertFalse(record['converged'])  # no stricter convergence gate
        self.assertEqual(record['configured_identity']['status'], 'assigned')
        self.assertEqual(record['configured_identity']['charge'], 0)
        self.assertEqual(record['configured_identity']['multiplicity'], 1)
        np.testing.assert_array_equal(record['geometry_angstrom'], final.positions)
        atoms.info.clear()
        self.assertEqual(bimol._endpoint_configuration(atoms)['status'], 'unavailable')
