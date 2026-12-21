"""Generated inputs and backend keyword contracts."""
import ast
import hashlib
import json
import os
import runpy
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from ase.build import molecule

from kinbot.irc import IRC
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.stationary_pt import StationaryPoint


REFERENCE_HASHES = {
    # The Q-Chem worker isolates saved orbitals and checks the optimization
    # before frequencies. Both versions below use that worker.
    'qchem_conformer':
        '5d932066888592f0073c867b30740d30a149f48a04feb87f43bd58d6a80977bd',
    'qchem_conformer_before_hessian_print':
        '7f08d6e61a1778620cea3f0729fa6cbebfd6490863cebcb4ab315b635a2ff25f',
}


class TestUnimolecularGeneratedInputs(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.previous = Path.cwd()
        self.workdir = Path(self.temporary.name).resolve()
        os.chdir(self.workdir)
        Path('conf').mkdir()

    def tearDown(self):
        os.chdir(self.previous)
        self.temporary.cleanup()

    def parameters(self, **updates):
        path = self.workdir / 'parameters.json'
        path.write_text(json.dumps({'barrier_threshold': 50., **updates}))
        return Parameters(path).par

    @staticmethod
    def species(name='reference', wellorts=0):
        atoms = molecule('CH4')
        point = StationaryPoint(
            name, 0, 1, atom=atoms.get_chemical_symbols(),
            geom=atoms.positions, wellorts=wellorts)
        point.characterize()
        return point

    @staticmethod
    def worker_kwargs(filename):
        tree = ast.parse(Path(filename).read_text())
        return next(ast.literal_eval(n.value) for n in tree.body
                    if isinstance(n, ast.Assign) and getattr(n.targets[0], 'id', '') == 'kwargs')

    @staticmethod
    def disable_submission(qc):
        qc.submit_qc = lambda *args, **kwargs: 0
        for backend in getattr(qc, 'backends', {}).values():
            backend.submit_qc = lambda *args, **kwargs: 0
        return qc

    def test_default_gaussian_jobs_keep_the_reviewed_writer_changes(self):
        par = self.parameters()
        qc = self.disable_submission(QuantumChemistry(par))
        well = self.species()
        ts = self.species('reference_ts', wellorts=1)
        qc.qc_opt(well, well.geom)
        qc.qc_opt_ts(ts, ts.geom)
        qc.qc_conf(well, well.geom, 1)
        qc.qc_ring_conf(
            well, well.geom, [[1, 2]], [[1, 2, 3, 4, 60.]], 0, 0)
        qc.get_qc_geom = lambda *args, **kwargs: (0, ts.geom)
        reaction = SimpleNamespace(
            qc=qc, species=ts, instance_name='reference_ts', par=par)
        IRC(reaction, par).do_irc_calculations()

        files = {
            'gaussian_well': f'{well.chemid}_well.py',
            'gaussian_ts': 'reference_ts.py',
            'gaussian_conformer': f'conf/{well.chemid}_0001.py',
            'gaussian_ring': f'conf/{well.chemid}_r0000_0000.py',
            'gaussian_irc': 'reference_ts_IRC_F.py',
        }
        for label, filename in files.items():
            with self.subTest(label=label):
                kwargs = self.worker_kwargs(filename)
                self.assertEqual(kwargs['mult'], 1)
                self.assertEqual(kwargs['charge'], 0)
                self.assertEqual(kwargs['label'], filename[:-3])
                self.assertEqual(kwargs['scf'], 'xqc')
                self.assertEqual(kwargs['mem'], '700MW')
                if label == 'gaussian_ring':
                    self.assertEqual(kwargs['method'], 'am1')
                    continue
                self.assertEqual((kwargs['method'], kwargs['basis']), ('b3lyp', '6-31G'))
                if label == 'gaussian_irc':
                    self.assertIn('CalcFC', kwargs['irc'])
                    self.assertNotIn('RCFC', kwargs['irc'])
                else:
                    self.assertIn('opt', kwargs)
                    if label == 'gaussian_ts':
                        self.assertIn('TS', kwargs['opt'])
                    else:
                        self.assertEqual(kwargs['freq'], 'freq')

    def conformer(self, backend):
        qc = self.disable_submission(QuantumChemistry(self.parameters(qc=backend, qc_command=backend)))
        point = self.species(backend)
        qc.qc_conf(point, point.geom, 2)
        return qc, f'conf/{point.chemid}_0002'

    def test_numpy_constraints_and_unconverged_scan_guess(self):
        import numpy as np
        from ase.calculators.emt import EMT
        from kinbot.reac_family import carry_out_reaction

        qc = self.disable_submission(QuantumChemistry(self.parameters(use_sella=1)))
        well = self.species()
        ids = np.arange(1, 5, dtype=np.int64)
        qc.qc_ring_conf(well, well.geom, [list(ids[:2])], [[*ids, np.float64(60.)]], 0, 0)
        rxn = SimpleNamespace(qc=qc, species=well, instance_name='shift', max_step=3,
                              scan=True, skip=False, reactant_bond=well.bond.copy(),
                              get_constraints=lambda step, geom:
                              (step, [], [[*ids[:2], np.float64(1.1)]], []))
        with patch('kinbot.modify_geom.control_changes', return_value=False) as check, \
                self.assertLogs('KinBot', 'WARNING') as log:
            carry_out_reaction(rxn, 0, '')
        self.assertIs(check.call_args.args[-1], rxn.reactant_bond)
        self.assertIn('shift', ' '.join(log.output))
        with patch('kinbot.optimization.calculator', return_value=EMT()), \
                patch('sella.Sella') as optimizer:
            optimizer.return_value.run.return_value = False
            runpy.run_path('shift.py')
            optimizer.return_value.run.return_value = True
            runpy.run_path(f'conf/{well.chemid}_r0000_0000.py')
        scan = qc.db.get(name='shift').data
        self.assertEqual(scan.status, 'normal')
        self.assertFalse(scan.converged)
        self.assertEqual(qc.db.get(name=f'conf/{well.chemid}_r0000_0000').data.status, 'normal')

    def test_qchem_conformer_keeps_reviewed_writer_changes(self):
        _, label = self.conformer('qchem')
        generated = Path(label + '.py').read_text().replace(str(self.workdir), '{WORKDIR}')
        self.assertEqual(hashlib.sha256(generated.encode()).hexdigest(), REFERENCE_HASHES['qchem_conformer'])
        self.assertIn("'vibman_print': '4'", generated)
        original = generated.replace("'vibman_print': '4', ", '')
        self.assertEqual(hashlib.sha256(original.encode()).hexdigest(),
                         REFERENCE_HASHES['qchem_conformer_before_hessian_print'])

    def test_orca_conformer_reports_startup_failure(self):
        qc, label = self.conformer('orca')
        path = label + '.py'
        kwargs = self.worker_kwargs(path)
        self.assertEqual(kwargs['label'], label)
        self.assertEqual(kwargs['directory'], Path(label).name)
        self.assertIn('EnGrad TightSCF', kwargs['orcasimpleinput'])
        self.assertIn('%pal nprocs', kwargs['orcablocks'])
        self.assertEqual(kwargs['profile'], 'orca')
        with patch('kinbot.optimization.calculator', side_effect=OSError('startup failed')):
            runpy.run_path(path)
        result = qc.db.get(name=label).data
        self.assertEqual((result.status, result.reason), ('error', 'startup failed'))
        self.assertEqual(qc.check_qc(label), 'error')

    def test_legacy_json_names_map_to_l0_names(self):
        par = self.parameters(
            semi_emp_conformer_search=1, semi_emp_method='pm7')
        self.assertEqual(par['l0_conformer_search'], 1)
        self.assertEqual(par['l0_method'], 'pm7')

    def test_calculator_kwargs_remain_level_specific(self):
        par = self.parameters(
            calc_kwargs={'mem': '1GB'}, l0_calc_kwargs={'mem': '2GB'})
        qc = self.disable_submission(QuantumChemistry(par))
        point = self.species()
        qc.qc_conf(point, point.geom, 3)
        qc.qc_conf(point, point.geom, 4, semi_emp=1)
        qc.qc_ring_conf(
            point, point.geom, [[1, 2]], [[1, 2, 3, 4, 60.]], 1, 0)

        l1 = Path(f'conf/{point.chemid}_0003.py').read_text()
        l0 = Path(f'conf/{point.chemid}_semi_emp_0004.py').read_text()
        ring = Path(f'conf/{point.chemid}_r0001_0000.py').read_text()
        self.assertIn("'mem': '1GB'", l1)
        self.assertNotIn("'mem': '2GB'", l1)
        for generated in (l0, ring):
            self.assertIn("'mem': '2GB'", generated)
            self.assertNotIn("'mem': '1GB'", generated)


if __name__ == '__main__':
    unittest.main()
