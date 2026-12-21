"""Failure-path regressions for ASE vibration calculations."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from kinbot import frequencies


class TestVibrationWorkingDirectory(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(temporary.name)
        self.directory = Path.cwd()
        self.molecule = SimpleNamespace(calc=SimpleNamespace(parameters={}))

    def test_failure_restores_working_directory(self):
        for stage in ('construction', 'run', 'write_jmol'):
            with self.subTest(stage=stage):
                os.chdir(self.directory)
                vibrations = Mock()
                constructor = Mock(return_value=vibrations)
                target = constructor if stage == 'construction' else getattr(vibrations, stage)
                target.side_effect = RuntimeError('deliberate vibration failure')
                with patch.object(frequencies, 'Vibrations', constructor):
                    result = frequencies.calc_vibrations(self.molecule, stage)
                self.assertEqual(result, (None, None, None))
                self.assertEqual(Path.cwd(), self.directory)

    def test_profile_preserves_unrelated_cache_and_ignores_old_modes(self):
        old = Path('conf/oh_vib')
        (old / 'vib').mkdir(parents=True)
        (old / 'vib/previous').touch()
        (old / 'vib.xyz').write_text('previous')
        with patch.object(frequencies, 'Vibrations', side_effect=RuntimeError):
            result = frequencies.profile_vibrations(self.molecule, 'conf/oh')
        self.assertEqual(result, (None, None, None))
        self.assertTrue((old / 'vib/previous').exists())
        self.assertEqual(list(Path('conf').iterdir()), [old])

    def test_success_restores_directory_and_preserves_results(self):
        vibrations = Mock(H=np.eye(9))
        vibrations.get_zero_point_energy.return_value = 0.5
        point = Mock(geom=np.zeros((3, 3)))
        with patch.object(frequencies, 'Vibrations', return_value=vibrations), \
                patch.object(frequencies.StationaryPoint, 'from_ase_atoms', return_value=point), \
                patch.object(frequencies, 'get_frequencies', return_value=([100., 200., 300.], [])):
            freq, zpe, hess = frequencies.calc_vibrations(self.molecule, 'success')
        self.assertEqual(Path.cwd(), self.directory)
        self.assertEqual(freq, [100., 200., 300.])
        # Half the sum of the projected frequencies, not ASE's own value.
        self.assertAlmostEqual(zpe, 300. / 219474.6313632, places=12)
        np.testing.assert_allclose(hess, np.eye(9) / 97.17370087)

    def test_zero_point_energy_ignores_residual_rotations(self):
        # OH with UMA: the stretch is 3711 cm-1; the unprojected Hessian
        # also had two rotations at +20 cm-1, which ASE added to its ZPE.
        vibrations = Mock(H=np.eye(6))
        vibrations.get_zero_point_energy.return_value = 1875.5 * frequencies.units.invcm
        point = Mock(geom=np.zeros((2, 3)))
        with patch.object(frequencies, 'Vibrations', return_value=vibrations), \
                patch.object(frequencies.StationaryPoint, 'from_ase_atoms', return_value=point), \
                patch.object(frequencies, 'get_frequencies', return_value=([3711.], [])):
            _, zpe, _ = frequencies.calc_vibrations(self.molecule, 'oh')
        self.assertAlmostEqual(zpe * 219474.6313632, 1855.5, places=6)

    def test_zero_point_energy_skips_the_imaginary_mode(self):
        vibrations = Mock(H=np.eye(9))
        point = Mock(geom=np.zeros((3, 3)))
        with patch.object(frequencies, 'Vibrations', return_value=vibrations), \
                patch.object(frequencies.StationaryPoint, 'from_ase_atoms', return_value=point), \
                patch.object(frequencies, 'get_frequencies', return_value=([-800., 1000., 3000.], [])):
            _, zpe, _ = frequencies.calc_vibrations(self.molecule, 'saddle')
        self.assertAlmostEqual(zpe * 219474.6313632, 2000., places=6)

    def test_non_finite_frequencies_give_no_zero_point_energy(self):
        # A failed force evaluation must not become a zero-point energy of zero.
        vibrations = Mock(H=np.full((6, 6), np.nan))
        point = Mock(geom=np.zeros((2, 3)))
        with patch.object(frequencies, 'Vibrations', return_value=vibrations), \
                patch.object(frequencies.StationaryPoint, 'from_ase_atoms', return_value=point), \
                patch.object(frequencies, 'get_frequencies', return_value=([np.nan], [])):
            with self.assertRaises(ValueError):
                frequencies.calc_vibrations(self.molecule, 'h2')
        self.assertEqual(Path.cwd(), self.directory)

    def test_gaussian_guess_read_leaves_with_the_checkpoint(self):
        # The Sella templates set guess=Read after the first energy; the
        # displaced points run without a chk file, where Gaussian aborts
        # on Guess=Read ("No data on chk file" in l301).
        from kinbot.ase_modules.calculators.gaussian import Gaussian
        self.molecule.calc = Gaussian(chk='well', guess='Read', method='b3lyp')
        with patch.object(frequencies, 'Vibrations', side_effect=RuntimeError('stop')):
            frequencies.calc_vibrations(self.molecule, 'guess')
        self.assertEqual(self.molecule.calc.parameters, {'method': 'b3lyp'})
        self.assertEqual(self.molecule.calc.label, 'guess_vib')


if __name__ == '__main__':
    unittest.main()
