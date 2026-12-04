"""Q-Chem jobs must use their own scratch, electronic result and convergence."""
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms, units
from ase.db import connect

from kinbot import kb_path, reader_qchem, utils
from kinbot.ase_modules.calculators.qchem import QChem
from kinbot.bimol import create_calculator


def test_force_jobs_isolate_qchem_scratch_but_reuse_it_on_restart(tmp_path):
    def command(root):
        calc = create_calculator('qchem', 'kinbot.ase_modules.calculators.qchem',
                                 'QChem', dict(label=str(root / 'same_job')), 'qchem',
                                 1, '', '', '')
        return calc.command.split()[-1]

    first = command(tmp_path / 'a')
    assert first == command(tmp_path / 'a')
    assert first != command(tmp_path / 'b')


def test_mp2_energy_and_gradient_from_same_calculation(tmp_path):
    # The MP2 table has five atoms per block and wider fields than the SCF one.
    label = tmp_path / 'radical'
    data = ' Total energy = -114.08939759\n        MP2         total energy = -114.16128900 au\n'
    gradient = np.arange(21).reshape(7, 3) / 1000.
    calc = QChem(label=str(label), method='MP2', jobtype='force')
    calc.atoms = Atoms('H7')
    data += ' Full Analytical Gradient of MP2 Energy (in au.)\n'
    for start, stop in ((0, 5), (5, 7)):
        data += ' '.join(str(a + 1) for a in range(start, stop)) + '\n'
        for i in range(3):
            data += f'{i + 1:5}' + ''.join(f'{v:14.8f}' for v in gradient[start:stop, i]) + '\n'
    label.with_suffix('.out').write_text(data + ' Gradient time:  CPU 0.00 s\n')
    calc.read_results()
    assert calc.results['energy'] == pytest.approx(-114.16128900 * units.Hartree)
    np.testing.assert_allclose(calc.results['forces'], -gradient * units.Hartree / units.Bohr)


@pytest.mark.parametrize('method,job,extra', [
    ('mp2', 'sp', ''),
    ('mp2', 'force', ' MP2 total energy = -10.2 au'),
    ('ccsd', 'sp', ' CCSD    total energy = -10.2'),
    ('hf', 'opt', ''),
    ('hf', 'ts', ''),
])
def test_reference_energy_cannot_hide_missing_result(tmp_path, method, job, extra):
    calc = QChem(label=str(tmp_path / 'job'), method=method, jobtype=job)
    (tmp_path / 'job.out').write_text(
        f' Total energy = -10.0\n{extra}\n Thank you very much for using Q-Chem.\n')
    with pytest.raises(RuntimeError):
        calc.read_results()
    assert not calc.results


@pytest.mark.parametrize('template,stage', [('opt_well', 'opt'), ('ts_end', 'ts')])
@pytest.mark.parametrize('failed', ['optimization', 'frequency', 'missing_zpe', 'none'])
def test_stationary_point_requires_optimization_and_frequencies(
        tmp_path, monkeypatch, template, stage, failed):
    monkeypatch.chdir(tmp_path)
    calls = []

    def energy(calc, atoms):
        jobtype = calc.parameters['jobtype']
        calls.append(jobtype)
        out = Path(calc.label + '.out')
        if jobtype == 'freq':
            out.write_text('Frequency: 1500.\n' + ('' if failed == 'missing_zpe'
                           else ' Zero point vibrational energy: 3.0 kcal/mol\n'))
            if failed == 'frequency':
                raise RuntimeError('Frequency calculation failed')
        else:
            out.write_text('')
            if failed == 'optimization':
                raise RuntimeError('Cycle limit')
        return -13. if jobtype == 'freq' else -14.

    monkeypatch.setattr(QChem, 'get_potential_energy', energy)
    monkeypatch.setattr(utils, 'iowait', lambda *args: None)
    monkeypatch.setattr(reader_qchem, 'read_geom', lambda name, atoms: atoms.positions.copy())
    script = Path(kb_path, 'tpl', f'ase_qchem_{template}.tpl.py').read_text().format(
        working_dir=tmp_path, label='job', atom=['H', 'H'], geom=[[0, 0, 0], [0.7, 0, 0]],
        kwargs=dict(label='job', jobtype=stage), qc_command='qchem', ppn=1)
    exec(compile(script, 'job.py', 'exec'), {})
    row, = connect('kinbot.db').select(name='job')
    if failed == 'optimization':
        assert calls == [stage, stage]
    else:
        assert calls[0] == stage and 'freq' in calls
    if failed == 'none':
        assert row.data.status == 'normal'
        assert list(row.data.frequencies) == [1500.]
        assert row.data.energy == -14.
    else:
        assert row.data == {'status': 'error'}
    assert Path('job.out').read_text().endswith('done\n')


def test_mp2_frequencies_keep_the_energy_before_displacements(tmp_path):
    calc = QChem(label=str(tmp_path / 'water'), method='mp2', jobtype='freq')
    (tmp_path / 'water.out').write_text(
        ' Total energy = -75.98429150\n MP2 total energy = -76.11189248 au\n'
        ' # Starting finite difference calculation #\n'
        ' MP2 total energy = -76.11191511 au\n Thank you very much for using Q-Chem.\n')
    calc.read_results()
    assert calc.results['energy'] == pytest.approx(-76.11189248 * units.Hartree, abs=1e-11)


@pytest.mark.parametrize('scan', [False, True])
@pytest.mark.parametrize('explicit', [False, True])
def test_intermediate_qchem_failure_keeps_only_an_evaluated_guess(
        tmp_path, monkeypatch, scan, explicit):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('QCSCRATCH', str(tmp_path / 'scratch'))
    calls = []
    recovered = np.array([[0., 0., 0.], [.72, 0., 0.]])

    def energy(calc, atoms):
        calls.append((calc.parameters.copy(), calc.command, atoms.positions.copy()))
        Path('job.out').write_text('Thank you very much for using Q-Chem.')
        if calc.parameters['jobtype'] == 'opt':
            raise RuntimeError('Cycle limit')
        return -10.

    monkeypatch.setattr(QChem, 'get_potential_energy', energy)
    monkeypatch.setattr(reader_qchem, 'read_geom', lambda *args: recovered.copy())
    monkeypatch.setattr(utils, 'iowait', lambda *args: None)
    source = Path(kb_path, 'tpl/ase_qchem_ts_search.tpl.py').read_text().format(
        working_dir=tmp_path, label='job', atom=['H', 'H'], geom=[[0, 0, 0], [1., 0, 0]],
        kwargs=dict(label='job', jobtype='opt', scf_guess='read'), qc_command='custom-qchem',
        ppn=2, auto_read_guess=not explicit, scan=scan)
    exec(compile(source, 'job.py', 'exec'), {})
    row, = connect('kinbot.db').select(name='job')
    assert ('scf_guess' in calls[0][0]) == explicit
    if scan:
        assert len(calls) == 1
        assert row.data == {'status': 'error'}
    else:
        assert [entry[0]['jobtype'] for entry in calls] == ['opt', 'sp']
        assert calls[1][1] == calls[0][1] and calls[1][1].startswith('custom-qchem -nt 2')
        np.testing.assert_equal(calls[1][2], recovered)
        assert row.data == {'status': 'normal', 'energy': -10.}


def test_qchem_interrupted_orientation_keeps_last_complete_geometry(tmp_path):
    path = tmp_path / 'h2.out'
    header = '    I     Atom           X                Y                Z\n -----------\n'
    path.write_text(header + ' 1 H .08 0 0\n 2 H 1.20 0 0\n' + header + ' 1 H .09 0 0\n')
    np.testing.assert_array_equal(reader_qchem.read_geom(path, Atoms('H2')),
                                  [[.08, 0, 0], [1.20, 0, 0]])
    path.write_text(header + ' 1 H .09 0 0\n')
    with pytest.raises(ValueError, match='No complete coordinates'):
        reader_qchem.read_geom(path, Atoms('H2'))


def test_qchem_short_irc_stops_before_returning_to_the_saddle(tmp_path):
    path = tmp_path / 'ch4_oh.out'

    def orientation(c_h, h_o):
        return ('I     Atom           X                Y                Z\n'
                f'1 C 0 0 0\n2 H {c_h} 0 0\n3 O {c_h + h_o} 0 0\n')
    path.write_text(orientation(1.399, 1.111) +
                    ' IRC -- maximum number of cycles reached.\n' +
                    orientation(1.273, 1.239) + ' Starting direction for rxn path = 1\n' +
                    orientation(1.105, 1.757) + ' IRC -- convergence criterion reached.\n')
    for stop_at_limit, expected in ((True, 1.399), (False, 1.105)):
        coords = reader_qchem.read_geom(path, Atoms('CHO'), irc=True,
                                       stop_at_irc_limit=stop_at_limit)
        assert coords[1, 0] == pytest.approx(expected)


def test_verbose_b3lyp_keeps_total_energy(tmp_path):
    calc = QChem(label=str(tmp_path / 'ethane'), method='B3LYP', jobtype='sp')
    (tmp_path / 'ethane.out').write_text(
        ' Exchange: 0.2000 Hartree-Fock + 0.0800 Slater + 0.7200 B88\n'
        ' DFT Correlation Energy = -0.71824270454714\n'
        ' Total energy = -77.76364527\n Thank you very much for using Q-Chem.\n')
    calc.read_results()
    assert calc.results['energy'] == pytest.approx(-77.76364527 * units.Hartree)


@pytest.mark.parametrize('symbols,geom,frequencies,valid', [
    ('CO2', [[0, 0, 0], [1.16, 0, 0], [-1.16, 0, 0]], [650, 650, 1350], False),
    ('CO2', [[0, 0, 0], [1.16, 0, 0], [-1.16, 0, 0]], [650, 650, 1350, 2350], True),
    ('OH2', [[0, 0, 0], [.95, 0, 0], [-.24, .92, 0]], [1600, 3700, 3800], True),
])
def test_vibrational_count_uses_geometry(tmp_path, symbols, geom, frequencies, valid):
    out = tmp_path / 'freq.out'
    out.write_text('Frequency: ' + ' '.join(map(str, frequencies))
                   + '\nZero point vibrational energy: 3.0 kcal/mol\n')
    atoms = Atoms(symbols, positions=geom)
    if valid:
        np.testing.assert_equal(reader_qchem.read_harmonics(out, atoms)[0], frequencies)
    else:
        with pytest.raises(ValueError, match='Incomplete'):
            reader_qchem.read_harmonics(out, atoms)
