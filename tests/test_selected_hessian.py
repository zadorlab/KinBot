"""Selected-source Hessians through real QC writers, databases and parsers."""
import ast
import json
import os
import runpy
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.calculators.singlepoint import SinglePointCalculator

from kinbot import constants, frequencies
from kinbot.calculation import load_calculation_record
from kinbot.conformer_records import hessian_record
from kinbot.hindered_rotors import HIR, recover_hir_model
from kinbot.mess import MESS
from kinbot.optimize import Optimize
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.stationary_pt import StationaryPoint
from tests.thermochemistry_helpers import thermochemistry_evidence


class TestSelectedHessian(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(temporary.name)
        Path('conf').mkdir()
        Path('input.json').write_text(json.dumps({'barrier_threshold': 100.,
            'method': 'HF', 'basis': 'sto-3g', 'high_level': 0,
            'high_level_method': 'MP2', 'high_level_basis': '6-31g',
            'rotor_scan': 0, 'conformer_search': 0, 'queuing': 'local'}))
        self.par = Parameters('input.json', show_warnings=False).par
        self.par['rotor_scan'] = 1
        self.qc = QuantumChemistry(self.par)
        self.qc.submit_qc = Mock(return_value=1)
        self.atoms = molecule('CH3OH')
        self.species = StationaryPoint('methanol', 0, 1,
            atom=self.atoms.get_chemical_symbols(), geom=self.atoms.positions)
        self.species.characterize()
        self.job = 'conf/selected_0001'
        self.freq = [100.] * (3 * len(self.atoms) - 6)
        self.hess = np.eye(3 * len(self.atoms)) * .02

    def record(self, job, hess=None):
        data = {'energy': -100. / constants.EVtoHARTREE, 'zpe': .01,
                'frequencies': self.freq, 'status': 'normal'}
        if hess is not None:
            data['hess'] = hess
        return self.qc.db.write(self.atoms, name=job, data=data)

    def write_hessian(self, job):
        if self.qc.qc == 'gauss':
            flat = self.hess[np.tril_indices(len(self.hess))]
            lines = ['Cartesian Force Constants R N= ' + str(len(flat))]
            lines += [' '.join(map(str, flat[i:i+5])) for i in range(0, len(flat), 5)]
            Path(job + '.fchk').write_text('\n'.join(lines) + '\n')
            Path(job + '.log').write_text('done\n')
        else:
            lines = [' Mass-Weighted Hessian Matrix']
            lines += [' '.join(map(str, row)) for row in self.hess]
            lines += [' Translations and Rotations']
            Path(job + '_freq.out').write_text('\n'.join(lines) + '\n')
            Path(job + '.out').write_text('done\n')

    def optimization(self):
        opt = Optimize(self.species, self.par, self.qc)
        opt.selected_job = self.job
        opt.shigh, opt.sconf = 1, 1
        return opt

    def test_initial_l1_products_keep_properties_without_conformer_or_l2_search(self):
        # hom_sci products arrive with geometry/energy but no raw frequencies.
        # Neither a conformer search nor L2 will populate them in this path.
        for rotor_scan in (0, 1):
            with self.subTest(rotor_scan=rotor_scan):
                self.par.update(rotor_scan=rotor_scan, conformer_search=0,
                                high_level=0, multi_conf_tst=0)
                products = []
                for formula in ('CH3', 'H'):
                    atoms = molecule(formula)
                    point = StationaryPoint(formula, 0, 2,
                        atom=atoms.get_chemical_symbols(), geom=atoms.positions)
                    point.characterize()
                    opt = Optimize(point, self.par, self.qc)
                    job = opt.log_name(0)
                    hess = np.eye(3 * point.natom) * .02
                    raw, _ = frequencies.get_frequencies(point, hess, point.geom)
                    row_id = self.qc.db.write(atoms, name=job, data={
                        'energy': -40. / constants.EVtoHARTREE, 'zpe': .01,
                        'frequencies': raw, 'hess': hess, 'status': 'normal'})
                    self.assertEqual(point.freq, [])
                    with patch.object(self.qc, 'read_qc_hess', return_value=hess), \
                            patch.object(self.qc, 'hessian_is_massweighted', return_value=False), \
                            patch('kinbot.optimize.load_calculation_record',
                                  wraps=load_calculation_record) as load:
                        opt.do_optimization()
                        opt.do_optimization()  # polling must not reload raw properties
                    load.assert_called_once_with(point, self.qc, job)
                    self.assertEqual(point.source_job, job)
                    self.assertEqual(point.source_row_id, row_id)
                    self.assertAlmostEqual(point.energy, -40.)
                    self.assertEqual(point.zpe, .01)
                    np.testing.assert_allclose(point.freq, raw)
                    np.testing.assert_allclose(point.reduced_freqs, raw, atol=1.e-7)
                    self.assertEqual(len(raw), 6 if formula == 'CH3' else 0)
                    products.append(point)
                self.qc.submit_qc.assert_not_called()

                # Check the actual fragment and phase-space templates, not only
                # the in-memory frequencies. Atomic H contributes no modes.
                parent_atoms = molecule('CH4')
                parent = StationaryPoint('methane', 0, 1,
                    atom=parent_atoms.get_chemical_symbols(), geom=parent_atoms.positions)
                parent.characterize()
                self.par['pes'] = 1  # names/energies are filled by PES later
                writer = MESS(self.par, parent)
                block = writer.write_bimol(products, 0., 1., 1., 0, bless=1)
                counts = [int(line.split()[1]) for line in block.splitlines()
                          if line.strip().startswith('Frequencies[1/cm]')]
                self.assertEqual(counts, [6, 6])

    def test_rotor_scan_preserves_the_calculated_diatomic_stretches(self):
        self.par.update(pes=1, high_level=0, conformer_search=0, multi_conf_tst=0)
        products = []
        for formula, symbols, mult, stretch, length in [
                ('H2', 'HH', 1, 4453.4816, .74), ('OH', 'OH', 2, 3644.8, .97)]:
            atoms = Atoms(symbols, positions=[[0., 0., 0.], [length, 0., 0.]])
            point = StationaryPoint(formula, 0, mult,
                atom=atoms.get_chemical_symbols(), geom=atoms.positions)
            point.characterize()
            opt = Optimize(point, self.par, self.qc)
            job = opt.log_name(0)
            self.qc.db.write(atoms, name=job, data=dict(
                energy=-30., zpe=.01, frequencies=[stretch], status='normal'))
            with patch.object(self.qc, 'read_qc_hess') as hessian:
                opt.do_optimization()
                hessian.assert_not_called()
            self.assertIsNone(point.hir)
            self.assertEqual(point.reduced_freqs, [stretch])
            # An older optimizer could leave a wrong projected frequency.
            point.hir = HIR(point, self.qc, self.par)
            point.reduced_freqs = [25.8]
            self.assertTrue(recover_hir_model(point, self.qc, self.par))
            self.assertEqual(point.kinbot_freqs, [stretch])
            self.assertEqual(point.reduced_freqs, [stretch])
            products.append(point)
        text = MESS(self.par, self.species).write_bimol(products, 0., 1., 1., 0, bless=1)
        for stretch in (4453.5, 3644.8):
            self.assertGreaterEqual(text.count(str(stretch)), 2)

        # Optional cleanup after an L3 calculation must also handle no scans.
        self.par.update(high_level=1, delete_intermediate_files=1)
        for wellorts in (0, 1):
            point.wellorts = wellorts
            opt.delete_files()

    def test_conformers_drop_gaussian_checkpoints_but_keep_qchem_hessian_printing(self):
        for backend in ('gauss', 'qchem'):
            self.qc.qc = backend
            self.qc.qc_conf(self.species, self.species.geom, 1)
            job = f'conf/{self.species.chemid}_0001'
            tree = ast.parse(Path(job + '.py').read_text())
            kwargs = next(ast.literal_eval(node.value) for node in tree.body
                          if isinstance(node, ast.Assign) and any(
                              isinstance(t, ast.Name) and t.id == 'kwargs' for t in node.targets))
            if backend == 'gauss':
                self.assertNotIn('chk', kwargs)
            else:
                self.assertEqual(kwargs['vibman_print'], '4')
            self.assertEqual(kwargs['method'].lower(), 'hf')

    def test_loading_raw_thermochemistry_does_not_request_native_hessian(self):
        self.record(self.job)
        with patch.object(self.qc, 'read_qc_hess', side_effect=AssertionError('not needed')):
            load_calculation_record(self.species, self.qc, self.job)
        self.assertEqual(self.species.freq, self.freq)
        self.assertEqual(self.species.hess, [])

    def test_saved_native_method_survives_selected_result_copy(self):
        self.par['bimol'] = 1
        for backend, saved_backend in (('gauss', 'gaussian'), ('qchem', 'qchem')):
            with self.subTest(backend=backend):
                self.qc.qc = backend
                self.atoms.calc = SinglePointCalculator(self.atoms, energy=-100. / constants.EVtoHARTREE)
                self.atoms.calc.name = saved_backend
                self.atoms.calc.parameters.update(method='M062X', basis='6-311G(d,p)')
                row_id = self.record(self.job)
                source = self.qc.db.get(id=row_id)
                target = f'conf/{backend}_low'
                self.qc.publish_result(source, target)
                for job in (self.job, target):
                    load_calculation_record(self.species, self.qc, job)
                    description = thermochemistry_evidence(self.species)['calculation_provenance']
                    self.assertEqual(description['backend'], backend)
                    self.assertEqual(description['method'], 'M062X')
                    self.assertEqual(description['basis'], '6-311G(d,p)')
                    self.assertEqual(self.species.freq, self.freq)
                    self.assertAlmostEqual(self.species.energy, -100.)

    def test_fairchem_worker_saves_the_model_it_actually_used(self):
        from kinbot.geometry import perturb_geometry
        self.par['bimol'] = 1
        self.qc.qc = 'fc'
        self.par['sella_kwargs']['internal'] = True
        for formula in ('H', 'H2O'):
            with self.subTest(formula=formula):
                atoms = molecule(formula)
                point = StationaryPoint(formula, 0, 2 if formula == 'H' else 1,
                    atom=atoms.get_chemical_symbols(), geom=atoms.positions)
                point.characterize()
                model = 'uma-s-1p1'
                self.par['fc_model_path'] = model
                self.qc.qc_opt(point, point.geom)
                job = self.qc.submit_qc.call_args.args[0]
                # No model loading, GPU work or optimization is needed to check
                # the worker -> pickle -> database -> selected-result handoff.
                calculator = SinglePointCalculator(Atoms(point.atom,
                    positions=perturb_geometry(point.geom)),
                    energy=-10., forces=np.zeros((len(atoms), 3)))
                raw = [] if len(atoms) == 1 else [500., 1000., 1500.]
                with patch.dict('sys.modules', {'fairchem.core': SimpleNamespace(
                            FAIRChemCalculator=Mock(return_value=calculator))}), \
                        patch('kinbot.fairchem_utils.load_predictor', return_value=object()) as predictor, \
                        patch('sella.Sella') as optimizer, \
                        patch('ase.io.read', return_value=[atoms]), patch('ase.io.write'), \
                        patch('kinbot.frequencies.calc_vibrations',
                              return_value=(raw, .01, np.eye(3 * len(atoms)))):
                    optimizer.return_value.run.return_value = True
                    if len(atoms) == 1:
                        with self.assertRaises(SystemExit) as exit_status:
                            runpy.run_path(job + '.py')
                        self.assertEqual(exit_status.exception.code, 0)
                    else:
                        runpy.run_path(job + '.py')
                    self.assertEqual(predictor.call_args.args[0], model)
                self.par['fc_model_path'] = 'a-different-current-model'
                self.assertEqual(self.qc._check_qc(job), 'normal')
                load_calculation_record(point, self.qc, job)
                description = thermochemistry_evidence(point)['calculation_provenance']
                self.assertEqual(description['backend'], 'fc')
                self.assertEqual(description['method'], model)
                self.assertIsNone(description['basis'])
                self.assertAlmostEqual(point.energy, -10. * constants.EVtoHARTREE)
                self.assertEqual(point.freq, raw)

    def test_harmonic_optimizer_uses_its_stored_hessian_for_midpoint_counting(self):
        from test_optical_evaluator import ethanol_near_planar
        from kinbot.optical_harmonic import mirror_midpoint_diagnostic, selected_midpoint_diagnostic
        from kinbot.counting_contract import optical_counting
        from kinbot.thermochemistry import hir_evidence
        self.par.update(rotor_scan=0, multi_conf_tst=0, conformer_search=0, high_level=0)
        for energy, weight, sella in ((2., 1., True), (8., 2., True), (3.9, 1., False)):
            with self.subTest(midpoint_energy=energy, sella=sella):
                self.qc.qc, self.qc.use_sella = 'qchem', sella
                point = ethanol_near_planar()
                hessian = np.eye(3 * point.natom)
                base = mirror_midpoint_diagnostic(point, hessian,
                    hessian_unit='hartree / bohr^2')['stable_midpoint_energy_kcal_mol']
                hessian *= energy / base  # analytic fixture, not an ethanol inversion barrier
                opt = Optimize(point, self.par, self.qc)
                job = opt.log_name(0)
                row_id = self.qc.db.write(Atoms(point.atom, positions=point.geom), name=job,
                    data=dict(energy=-100./constants.EVtoHARTREE, zpe=.01,
                              frequencies=[500.] * (3 * point.natom - 6),
                              hess=hessian, status='normal'))
                with patch.object(self.qc, 'read_qc_hess', side_effect=AssertionError('stored row only')):
                    opt.do_optimization()
                    writer = MESS(self.par, point)
                    writer.create_short_names()
                    text = writer.write_well(point, 0., 1., 0)
                self.assertFalse(getattr(point, 'rotor_projection', None))
                self.assertEqual(point.optical_hessian_reference['source_row_id'], row_id)
                self.assertIs(point.optical_hessian_reference['hessian_massweighted'], False)
                count = optical_counting(point, hir_evidence(point))
                self.assertEqual(count['remaining_multiplier'], weight)
                self.assertAlmostEqual(count['harmonic_midpoint']['stable_midpoint_energy_kcal_mol'], energy)
                self.assertIn('Harmonic midpoint approximation', text)
                self.assertIn(f'optical factor {weight:g}', text)
                # Stale HIR metadata must not hide the independently associated Hessian.
                point.rotor_projection = {'reference': {'source_job': 'old'}}
                self.assertEqual(selected_midpoint_diagnostic(point, ())['status'], 'complete')
                point.geom = point.geom.copy()
                point.geom[0, 0] += .01
                self.assertEqual(selected_midpoint_diagnostic(point, ())['status'], 'unavailable')
        self.qc.submit_qc.assert_not_called()

    def test_new_harmonic_record_without_hessian_clears_old_optical_reference(self):
        from test_optical_evaluator import ethanol_near_planar
        from kinbot.optical_harmonic import selected_midpoint_diagnostic
        point = ethanol_near_planar()
        self.qc.use_sella = True
        atoms = Atoms(point.atom, positions=point.geom)
        data = dict(energy=-100./constants.EVtoHARTREE, zpe=.01,
                    frequencies=[500.] * (3 * point.natom - 6), status='normal')
        self.qc.db.write(atoms, name=self.job, data=dict(data, hess=np.eye(3 * point.natom)))
        load_calculation_record(point, self.qc, self.job)
        self.assertIsNotNone(point.optical_hessian_reference)
        self.qc.db.write(atoms, name=self.job, data=data)
        with patch.object(self.qc, 'read_qc_hess', side_effect=AssertionError('no extra Hessian request')):
            load_calculation_record(point, self.qc, self.job)
            point.reduced_freqs = list(point.freq)
            writer = MESS(self.par, point)
            writer.create_short_names()
            text = writer.write_well(point, 0., 1., 0)
        self.assertIsNone(point.optical_hessian_reference)
        self.assertEqual(selected_midpoint_diagnostic(point, ())['status'], 'unavailable')
        self.assertIn('WARNING: unresolved symmetry number', text)
        self.assertIn('using optical factor 1', text)

    def test_only_native_gaussian_mc_conformers_retain_checkpoints(self):
        for mc, sella, preliminary in ((0, False, 0), (1, False, 0),
                                      (1, True, 0), (1, False, 1)):
            with self.subTest(mc=mc, sella=sella, preliminary=preliminary):
                self.qc.par['multi_conf_tst'] = mc
                self.qc.use_sella = sella
                self.qc.qc_conf(self.species, self.species.geom, 2, semi_emp=preliminary)
                prefix = 'semi_emp_' if preliminary else ''
                job = f'conf/{self.species.chemid}_{prefix}0002'
                tree = ast.parse(Path(job + '.py').read_text())
                kwargs = next(ast.literal_eval(node.value) for node in tree.body
                    if isinstance(node, ast.Assign) and any(
                        isinstance(t, ast.Name) and t.id == 'kwargs' for t in node.targets))
                self.assertEqual('chk' in kwargs, bool(mc and not sella and not preliminary))
                if 'chk' in kwargs:
                    self.assertEqual(kwargs['chk'], os.path.basename(job))
                    self.assertEqual(Path(job).parent / kwargs['chk'], Path(job))

    def test_accepted_parent_replaces_l1_provenance_and_hessian_together(self):
        for refinement in (False, True):
            with self.subTest(refinement=refinement):
                old_id = self.record(self.job, self.hess)
                load_calculation_record(self.species, self.qc, self.job)
                opt = self.optimization()
                if refinement:
                    opt._hir_refinement_job = 'accepted_hir_refinement'
                selected = opt._hir_refinement_job if refinement else opt.log_name(1)
                hessian = self.hess * 2.
                freq = [200.] * len(self.freq)
                new_id = self.qc.db.write(self.atoms, name=selected, data={
                    'status': 'normal', 'energy': -101. / constants.EVtoHARTREE,
                    'zpe': .02, 'frequencies': freq, 'hess': hessian})
                with patch.object(self.qc, 'check_qc', return_value='normal'):
                    opt.compare_structures(job=selected)
                record = thermochemistry_evidence(self.species)
                self.assertEqual(opt.shigh, 1)
                self.assertEqual(record['source_job'], selected)
                self.assertEqual(record['source_row_id'], new_id)
                self.assertNotEqual(record['source_row_id'], old_id)
                self.assertEqual(record['calculation_provenance']['source_job'], selected)
                self.assertEqual(record['calculation_provenance']['source_row_id'], new_id)
                self.assertEqual(record['raw_harmonic_frequencies_cm-1'], freq)
                self.assertAlmostEqual(record['electronic_energy_hartree'], -101.)
                self.assertEqual(record['zpe_hartree'], .02)
                np.testing.assert_array_equal(self.species.hess, hessian)
                self.assertEqual(self.species.hessian_source_job, selected)

    def test_native_parsers_return_the_selected_hessian(self):
        for backend in ('gauss', 'qchem'):
            with self.subTest(backend=backend):
                self.qc.qc = backend
                self.record(self.job)
                self.write_hessian(self.job)
                np.testing.assert_allclose(self.qc.read_qc_hess(self.job, len(self.atoms)), self.hess)
                self.assertEqual(self.qc.hessian_is_massweighted(), backend == 'qchem')
                own = hessian_record(self.qc, self.job, self.species.geom, self.species.atom)
                np.testing.assert_allclose(own['hessian'], self.hess)
                self.assertEqual(own['hessian_reference']['hessian_massweighted'], backend == 'qchem')
                target = 'conf/published_' + backend + '_low'
                source = list(self.qc.db.select(name=self.job))[-1]
                self.qc.publish_result(source, target)
                np.testing.assert_allclose(self.qc.read_qc_hess(target, len(self.atoms)), self.hess)

    def test_missing_native_hessian_recovers_without_optimizing_or_using_parent(self):
        for backend in ('gauss', 'qchem'):
            with self.subTest(backend=backend):
                self.qc.qc = backend
                self.job = f'conf/{backend}_selected'
                source_id = self.record(self.job)
                Path(self.job + ('.log' if backend == 'gauss' else '.out')).write_text('done\n')
                # An available parent Hessian must not stand in for the selected source.
                self.record('parent', np.eye(len(self.hess)) * 99.)
                load_calculation_record(self.species, self.qc, self.job)
                opt = self.optimization()
                generated = Mock()
                hir = Mock(generate_hir_geoms=generated, check_hir=Mock(return_value=0))
                with patch('kinbot.optimize.HIR', return_value=hir):
                    opt.do_optimization()
                    generated.assert_not_called()
                    self.assertEqual(opt.shir, -1)
                    recovery = f'{self.job}_freq_recovery_{source_id}'
                    script = Path(recovery + '.py').read_text()
                    tree = ast.parse(script)
                    kwargs = (next(ast.literal_eval(node.value) for node in tree.body
                              if isinstance(node, ast.Assign) and any(
                                  isinstance(t, ast.Name) and t.id == 'kwargs' for t in node.targets))
                              if backend == 'gauss' else ast.literal_eval(next(
                                  node for node in ast.walk(tree) if isinstance(node, ast.Call)
                                  and isinstance(node.func, ast.Name) and node.func.id == 'QChem').keywords[0].value))
                    self.assertNotIn('opt', kwargs)
                    self.assertEqual(kwargs['method'].lower(), 'hf')
                    self.assertEqual(kwargs['basis'].lower(), 'sto-3g')
                    if backend == 'qchem':
                        self.assertEqual(kwargs['jobtype'], 'freq')
                    self.record(recovery)
                    self.write_hessian(recovery)
                    opt.do_optimization()
                generated.assert_called_once()
                self.assertEqual(opt.selected_job, recovery)
                self.assertEqual(self.species.source_job, recovery)
                np.testing.assert_allclose(self.species.hess, self.hess)
                np.testing.assert_allclose(self.species.geom, self.atoms.positions)
                self.assertEqual(self.species.freq, self.freq)
                self.assertEqual(self.qc.db.count(name=self.job), 1)
                self.assertEqual(self.qc.hessian_is_massweighted(), backend == 'qchem')

    def test_recovery_preserves_broken_symmetry_guess_options(self):
        self.qc.par['guessmix'] = 1
        for saddle in (0, 1):
            self.species.wellorts = saddle
            for extra, expected in (({}, 'Mix,Always'),
                                    ({'guess': 'Read,Mix,Always'}, 'Mix,Always'),
                                    ({'guess': '(read,Mix,Always)'}, 'Mix,Always'),
                                    ({'guess': 'Read'}, None)):
                with self.subTest(saddle=saddle, extra=extra):
                    self.record(self.job)
                    original = self.qc.get_qc_arguments
                    def arguments(*args, **kwargs):
                        return {**original(*args, **kwargs), **extra}
                    with patch.object(self.qc, 'get_qc_arguments', side_effect=arguments):
                        recovery = self.qc.qc_freq(self.species, self.job)
                    tree = ast.parse(Path(recovery + '.py').read_text())
                    kwargs = next(ast.literal_eval(node.value) for node in tree.body
                        if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name)
                            and target.id == 'kwargs' for target in node.targets))
                    self.assertEqual(kwargs.get('guess'), expected)
                    self.assertNotIn('opt', kwargs)

    def test_native_database_hessian_needs_no_checkpoint(self):
        self.record(self.job, self.hess)
        Path(self.job + '.log').write_text('done\n')
        np.testing.assert_allclose(self.qc.read_qc_hess(self.job, len(self.atoms)), self.hess)

    def test_failed_recovery_finishes_with_harmonic_frequencies_and_no_rotors(self):
        self.record(self.job)
        load_calculation_record(self.species, self.qc, self.job)
        opt = self.optimization()
        old_hir = HIR(self.species, self.qc, self.par)
        old_hir.hir_status = [[0] * old_hir.nrotation]
        self.species.hir = old_hir
        with patch.object(self.qc, 'read_qc_hess', return_value=[]), \
                patch.object(self.qc, 'qc_freq', return_value='failed_recovery') as recover, \
                patch.object(self.qc, 'check_qc', return_value='error'), \
                patch('kinbot.optimize.frequencies.get_frequencies') as project, \
                self.assertLogs('KinBot', level='WARNING') as messages:
            opt.do_optimization()
            opt.do_optimization()
        recover.assert_called_once()
        project.assert_not_called()
        self.assertEqual(opt.shir, 1)
        self.assertEqual(self.species.freq, self.freq)
        self.assertEqual(self.species.reduced_freqs, self.freq)
        self.assertEqual(self.species.source_job, self.job)
        self.assertEqual(old_hir.hir_status, [[0] * old_hir.nrotation])
        self.assertEqual(len(messages.output), 1)
        self.assertIn('retaining harmonic frequencies', messages.output[0])
        writer = MESS(self.par, self.species)
        text = writer.make_rotors(self.species, 1.)
        self.assertNotIn('Rotor Hindered', text)
        self.assertNotIn('Rotor Free', text)
        self.assertIn('kept as a harmonic oscillator', text)

    def test_failed_recovery_without_hir_is_documented_in_mess_output(self):
        self.record(self.job)
        load_calculation_record(self.species, self.qc, self.job)
        opt = self.optimization()
        self.assertIsNone(self.species.hir)
        with patch.object(self.qc, 'read_qc_hess', return_value=[]), \
                patch.object(self.qc, 'qc_freq', return_value='failed_recovery'), \
                patch.object(self.qc, 'check_qc', return_value='error'), \
                self.assertLogs('KinBot', level='WARNING'):
            opt.do_optimization()
        self.assertIsNone(self.species.hir)
        self.assertEqual(self.species.freq, self.freq)
        self.assertEqual(self.species.reduced_freqs, self.freq)
        self.assertEqual(self.species.source_job, self.job)
        self.assertAlmostEqual(self.species.energy, -100.)
        for pes in (0, 1):
            with self.subTest(pes=pes):
                self.par['pes'] = pes
                writer = MESS(self.par, self.species)
                writer.well_names[self.species.chemid] = 'W1'
                text = writer.write_well(self.species, 0., 1., 0)
                self.assertEqual(Path(f'{self.species.chemid}_0000.mess').read_text(), text)
                self.assertNotIn('Rotor Hindered', text)
                self.assertNotIn('Rotor Free', text)
                self.assertRegex(text, r'Frequencies\[1/cm\]\s+12\b')
                self.assertTrue(self.species.dihed)
                for rot in self.species.dihed:
                    self.assertIn(
                        f'! Rotor about atoms {rot[1] + 1}-{rot[2] + 1} '
                        'kept as a harmonic oscillator: no usable selected-geometry '
                        'Hessian; hindered rotors omitted', text)

    def test_invalid_recovery_results_do_not_replace_selected_properties(self):
        self.record(self.job)
        for failure in ('missing_record', 'changed_geometry', 'missing_hessian',
                        'unreadable_hessian', 'unsupported_backend'):
            with self.subTest(failure=failure):
                load_calculation_record(self.species, self.qc, self.job)
                opt = self.optimization()
                recovery = 'recovery_' + failure
                if failure != 'missing_record':
                    atoms = self.atoms.copy()
                    if failure == 'changed_geometry':
                        atoms.positions[0, 0] += .1
                    self.qc.db.write(atoms, name=recovery, data={
                        'status': 'normal', 'energy': -110. / constants.EVtoHARTREE,
                        'zpe': .02, 'frequencies': [200.] * len(self.freq)})
                with patch.object(self.qc, 'read_qc_hess',
                                  side_effect=OSError('unreadable') if failure == 'unreadable_hessian' else None,
                                  return_value=[]), \
                        patch.object(self.qc, 'qc_freq', return_value=recovery,
                                     side_effect=ValueError('unsupported backend') if failure == 'unsupported_backend' else None), \
                        patch.object(self.qc, 'check_qc', return_value='normal'), \
                        self.assertLogs('KinBot', level='WARNING'):
                    opt.do_optimization()
                self.assertEqual(opt.shir, 1)
                self.assertEqual(self.species.source_job, self.job)
                self.assertAlmostEqual(self.species.energy, -100.)
                np.testing.assert_array_equal(self.species.geom, self.atoms.positions)
                self.assertEqual(self.species.reduced_freqs, self.freq)


if __name__ == '__main__':
    unittest.main()
