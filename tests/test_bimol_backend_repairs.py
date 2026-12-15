"""Exercise queued worker paths and completed endpoint records without QC jobs."""
import json
import os
from pathlib import Path
import subprocess
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.db import connect

from kinbot import kb_path, reader_qchem, utils
from kinbot.ase_modules.calculators import qchem
from kinbot.bimol import load_selected_species_properties
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reaction_generator import ReactionGenerator
from kinbot.stationary_pt import StationaryPoint


@pytest.mark.parametrize('calculator', ['gaussian', 'qchem'])
@pytest.mark.parametrize('bimolecular', [False, True])
@pytest.mark.parametrize('level', ['l0', 'l1', 'l2'])
@pytest.mark.parametrize('arguments', [{}, {'ts': 1, 'step': 1, 'max_step': 1},
    {'ts': 1, 'step': 0, 'max_step': 3}, {'irc': 'forward'}, {'scan': 1}])
def test_addition_name_preserves_assigned_theory_for_bimol(
        tmp_path, monkeypatch, calculator, bimolecular, level, arguments):
    monkeypatch.chdir(tmp_path)
    settings = {'l0': ('AM1', ''), 'l1': ('cam-b3lyp', '6-31g*'),
                'l2': ('b3lyp', '6-31g(d)')}
    profiles = {f'{name}_profile': dict(calculator=calculator, method=method, basis=basis)
                for name, (method, basis) in settings.items()}
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50.,
        scan_method='mp2', scan_basis='6-31g(d)',
        guessmix=0, **profiles)))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = int(bimolecular)
    qc = QuantumChemistry(par).for_level(level)
    kwargs = qc.get_qc_arguments('reactants_R_Addition_MultipleBond_0', 1, 0, 24,
                                 **arguments)
    expected = settings[level] if bimolecular and not arguments.get('scan') else ('mp2', '6-31g(d)')
    assert (kwargs['method'].lower(), kwargs['basis'].lower()) == tuple(s.lower() for s in expected)
    if calculator == 'gaussian':
        assert ('Mix' in kwargs.get('guess', '')) == (not bimolecular)


@pytest.mark.parametrize('queue', ['slurm', 'pbs'])
@pytest.mark.parametrize('job', ['bimol/ch4_oh/search', 'product_spin/ch3_state'])
def test_orca_nested_worker_starts_from_calculation_directory(
        tmp_path, monkeypatch, queue, job):
    root = tmp_path / 'calculation directory'
    root.mkdir()
    monkeypatch.chdir(root)
    scratch = tmp_path / 'scratch'
    scratch.mkdir()
    Path('header').write_text(f'#!/bin/sh\ncd {scratch}\n')
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50.,
        qc='orca', qc_command='orca', queuing=queue, queue_template='header',
        queue_job_limit=0)))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    qc = QuantumChemistry(par).l1
    monkeypatch.setattr(qc, 'check_qc', lambda name: 0)
    Path(job).parent.mkdir(parents=True)
    Path(job + '.py').write_text(
        "from pathlib import Path\nPath('worker-cwd').write_text(str(Path.cwd()))\n")
    # Only the scheduler submission is simulated. Execute the generated shell
    # script with a harmless Python worker to check its actual path and cwd.
    with pytest.MonkeyPatch.context() as patch:
        process = Mock()
        process.communicate.return_value = (
            b'Submitted batch job 123\n' if queue == 'slurm' else b'123.server\n', b'')
        patch.setattr('kinbot.qc.subprocess.Popen', Mock(return_value=process))
        qc.submit_qc(job, 1)
    script = Path(job + ('.sbatch' if queue == 'slurm' else '.pbs'))
    source = script.read_text()
    assert f'python {job}.py' in source
    assert 'rm -rf' not in source
    subprocess.run(['sh', str(script.resolve())], cwd=scratch,
                   env=dict(os.environ, PBS_O_WORKDIR=str(root)), check=True)
    assert Path('worker-cwd').read_text() == str(root)


@pytest.mark.parametrize('converged', [None, False, True])
def test_l1_fairchem_complex_classification_checks_saved_convergence(
        tmp_path, monkeypatch, converged):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50.,
        high_level=0, rotor_scan=0, conformer_search=0, L3_calc=0,
        l1_profile=dict(calculator='fairchem', model_path='test-model'))))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    qc = QuantumChemistry(par)
    monkeypatch.setattr(QuantumChemistry, 'submit_qc',
                        Mock(side_effect=AssertionError('No additional jobs expected')))
    endpoints = []
    for direction in ('F', 'R'):
        point = StationaryPoint('ts_IRC_' + direction + '_prod', 0, 1,
            atom=['H', 'H'], geom=np.array([[0., 0., 0.], [.74, 0., 0.]]))
        point.characterize()
        data = dict(status='normal', energy=-28., zpe=.01, frequencies=[4400.])
        if converged is not None:
            data['endpoint_converged'] = converged
        qc.db.write(Atoms(point.atom, positions=point.geom), name=point.name, data=data)
        Path(point.name + '_sella.log').write_text('done\n')
        endpoints.append(point)
    fragment = SimpleNamespace(energy=-.5, zpe=0.)
    reaction = SimpleNamespace(instance_name='abstraction',
        irc_reactant=endpoints[0], irc_prod=endpoints[1],
        prod_opt=[SimpleNamespace(species=fragment)] * 2)
    generator = ReactionGenerator(SimpleNamespace(fragA=fragment, fragB=fragment),
                                  par, qc, 'input.json')
    generator._classify_bimol_complexes(reaction)
    assert reaction.do_vdW is (converged is True)
    assert reaction.do_reac_vdW is (converged is True)
    if converged:
        for opt in (reaction.irc_prod_opt, reaction.irc_reactant_opt):
            load_selected_species_properties(opt, qc)
    generator._finalize_bimol_complexes(reaction)
    assert reaction.do_vdW is (converged is True)
    assert reaction.do_reac_vdW is (converged is True)


@pytest.mark.parametrize('bimol', [False, True])
@pytest.mark.parametrize('failure', [None, 'opt', 'freq', 'missing_zpe', 'missing_freq', 'partial_irc'])
def test_qchem_endpoint_worker_publishes_harmonic_properties(
        tmp_path, monkeypatch, bimol, failure):
    monkeypatch.chdir(tmp_path)
    calls = []
    optimized = np.array([[0., 0., 0.], [.75, 0., 0.]])

    class FakeQChem(Calculator):
        implemented_properties = ['energy']

        def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            stage = self.parameters['jobtype']
            calls.append((stage, self.label, atoms.positions.copy()))
            output = 'Frequency: 4400.0\nZero point vibrational energy: 6.29 kcal/mol\n'
            if failure == 'missing_zpe':
                output = 'Frequency: 4400.0\n'
            if failure == 'missing_freq':
                output = 'Zero point vibrational energy: 6.29 kcal/mol\n'
            Path(self.label + '.out').write_text(output)
            if ((stage == failure and self.label.startswith('irc_F_prod'))
                    or (failure == 'partial_irc' and stage == 'rpath')):
                raise RuntimeError('Simulated stopped calculation')
            self.results['energy'] = -28.

    monkeypatch.setattr(qchem, 'QChem', FakeQChem)
    monkeypatch.setattr(utils, 'iowait', lambda *args: None)
    def last_geometry(name, *args, **kwargs):
        if kwargs.get('irc'):
            assert kwargs['stop_at_irc_limit'] == bimol
        if failure == 'opt' and name == 'irc_F_prod.out':
            return optimized * 1.1
        return optimized.copy()
    monkeypatch.setattr(reader_qchem, 'read_geom', last_geometry)
    script = Path(kb_path, 'tpl/ase_qchem_irc.tpl.py').read_text().format(
        endpoint_symmetry_breaking=('    from kinbot.geometry import perturb_geometry\n'
            '    mol.positions = perturb_geometry(mol.positions)\n' if bimol else ''),
        working_dir=str(tmp_path), label='irc_F', atom=['H', 'H'],
        geom=[[0., 0., 0.], [1., 0., 0.]],
        kwargs=dict(label='irc_F', jobtype='freq'),
        prod_kwargs=dict(label='irc_F_prod', jobtype='opt', method='HF', basis='sto-3g'),
        qc_command='unused', ppn=1, bimol=bimol)
    exec(compile(script, 'irc_F.py', 'exec'), {})
    db = connect('kinbot.db')
    assert ('energy' in db.get(name='irc_F').data) == (not bimol and failure != 'partial_irc')
    rows = list(db.select(name='irc_F_prod'))
    assert len(rows) == 1
    row = rows[0]
    endpoint_frequency_calls = [call for call in calls if call[1] == 'irc_F_prod_freq']
    if bimol and failure in ('opt', 'freq', 'missing_zpe', 'missing_freq'):
        assert row.data.status == 'error'
    elif bimol:
        assert row.data.status == 'normal'
        assert row.data.energy == -28.
        assert list(row.data.frequencies) == [4400.]
        assert row.data.zpe > 0.
        assert len(endpoint_frequency_calls) == 1
        np.testing.assert_allclose(endpoint_frequency_calls[0][2], optimized)
        assert Path('irc_F_prod_freq.out').read_text().endswith('done\n')
    else:
        assert not endpoint_frequency_calls
        assert 'frequencies' not in row.data and 'zpe' not in row.data
    if failure == 'opt':
        assert row.data == {'status': 'error'}
        if not bimol:
            np.testing.assert_allclose(row.positions, optimized * 1.1)
        assert not endpoint_frequency_calls
    assert Path('irc_F_prod.out').read_text().endswith('done\n')


@pytest.mark.parametrize('failed', ['freq', 'rpath', 'rpath_before_first_step'])
def test_qchem_irc_startup_failure_cannot_publish_previous_geometry(tmp_path, monkeypatch, failed):
    monkeypatch.chdir(tmp_path)
    old = ('    I     Atom           X                Y                Z\n -----------\n'
           ' 1 H 0.00 0 0\n 2 H 0.75 0 0\n')
    Path('irc_R.out').write_text(old)
    stages = []

    def energy(calc, atoms):
        stage = calc.parameters['jobtype']
        stages.append(stage)
        if failed == 'rpath_before_first_step' and stage == 'rpath':
            # Same 1 Å H–H saddle, translated and rotated into Q-Chem's axes.
            Path(calc.label + '.out').write_text(old.replace('0.00 0 0', '0 1 0')
                                                 .replace('0.75 0 0', '0 2 0'))
            raise RuntimeError('SCF failed before the first IRC step')
        if stage == failed:
            raise RuntimeError('Q-Chem stopped before writing coordinates')
        Path(calc.label + '.out').write_text(old)
        return -28.

    monkeypatch.setattr(qchem.QChem, 'get_potential_energy', energy)
    script = Path(kb_path, 'tpl/ase_qchem_irc.tpl.py').read_text().format(
        endpoint_symmetry_breaking='', working_dir=tmp_path, label='irc_R',
        atom=['H', 'H'], geom=[[0, 0, 0], [1., 0, 0]], kwargs=dict(label='irc_R', jobtype='freq'),
        prod_kwargs=dict(label='irc_R_prod', jobtype='opt'), qc_command='qchem', ppn=1, bimol=True)
    exec(compile(script, 'irc_R.py', 'exec'), {})
    db = connect('kinbot.db')
    assert db.get(name='irc_R').data.status == 'error'
    assert db.count(name='irc_R_prod') == 0
    assert stages[-1] == ('freq' if failed == 'freq' else 'rpath')
    assert Path('irc_R.out').read_text().endswith('done\n')


@pytest.mark.parametrize('queue', ['slurm', 'pbs'])
@pytest.mark.parametrize('profiled', [True, False])
@pytest.mark.parametrize('bimol', [0, 1])
def test_resubmitted_irc_waits_for_new_minimum_after_restart(tmp_path, monkeypatch, queue, profiled, bimol):
    monkeypatch.chdir(tmp_path)
    settings = dict(barrier_threshold=50., queuing=queue, queue_job_limit=0, qc='gauss')
    if profiled:
        settings['l1_profile'] = dict(calculator='gaussian', method='HF', basis='sto-3g')
    Path('input.json').write_text(json.dumps(settings))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = bimol
    qc = QuantumChemistry(par)
    job = 'pi_scission_example_IRC_R'
    atoms = Atoms('OH', positions=[[0., 0., 0.], [.97, 0., 0.]])
    for name in (job, job + '_prod'):
        qc.db.write(atoms, name=name, data={'status': 'normal'})
        Path(name + '.log').write_text('done\n')
    def process(cmd, *args, **kwargs):
        proc = Mock()
        out = { 'sbatch': b'Submitted batch job 123\n', 'qsub': b'123.server\n' }
        proc.communicate.return_value = (out.get(cmd[0], b''), b'')
        return proc
    monkeypatch.setattr('kinbot.qc.subprocess.Popen', process)
    monkeypatch.setattr('kinbot.qc.subprocess.check_output', lambda *a, **kw: '')
    qc.for_level('l1').submit_qc(job, 1, singlejob=0)
    qc.db.write(atoms, name=job, data={'status': 'normal'})
    resumed = QuantumChemistry(par)
    assert resumed.check_qc(job) == 'running'
    assert resumed.for_level('l1').job_ids[job] == '123'
    resumed.db.write(atoms, name=job + '_prod', data={'status': 'normal'})
    assert resumed.check_qc(job) == 'normal'
