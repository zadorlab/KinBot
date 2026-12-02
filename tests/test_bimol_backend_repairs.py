"""Exercise queued worker paths and completed endpoint records without QC jobs."""

import json
import os
from pathlib import Path
import subprocess
from unittest.mock import Mock
import numpy as np
import pytest
from ase.calculators.calculator import Calculator, all_changes
from ase.db import connect
from kinbot import kb_path, reader_qchem, utils
from kinbot.ase_modules.calculators import qchem
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry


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
        if failure == 'opt' and name == 'irc_F_prod.out':
            return optimized * 1.1
        return optimized.copy()
    monkeypatch.setattr(reader_qchem, 'read_geom', last_geometry)
    script = Path(kb_path, 'tpl/ase_qchem_irc.tpl.py').read_text().format(
        working_dir=str(tmp_path), label='irc_F', atom=['H', 'H'],
        geom=[[0., 0., 0.], [1., 0., 0.]],
        kwargs=dict(label='irc_F', jobtype='freq'),
        prod_kwargs=dict(label='irc_F_prod', jobtype='opt', method='HF', basis='sto-3g'),
        qc_command='unused', ppn=1, bimol=bimol)
    exec(compile(script, 'irc_F.py', 'exec'), {})
    db = connect('kinbot.db')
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
