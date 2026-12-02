"""Unit tests for bimolecular geometry and force helpers."""

import unittest
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.calculators.calculator import Calculator, all_changes
from kinbot import bimol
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
