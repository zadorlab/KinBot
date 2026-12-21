from io import StringIO
from pathlib import Path
from types import SimpleNamespace

import pytest
from ase import Atoms

from kinbot.ase_modules.io.gaussian import SCFFailure, read_gaussian_out, write_gaussian_in
from kinbot.qc import QuantumChemistry
from kinbot.ase_modules.calculators.gaussian import Gaussian


def merge(qc='gauss', **overrides):
    backend = SimpleNamespace(qc=qc, par={'calc_kwargs': overrides})
    return QuantumChemistry.merge_kwargs(backend, dict(method='HF', scf='XQC,Conver=8'))


def test_scalar_and_compound_keywords():
    kwargs = merge(method='B2PLYP', SCF='(Conver=10,MaxCycle=300)', mem='4GB')
    assert kwargs == dict(method='B2PLYP', scf='XQC,Conver=10,MaxCycle=300', mem='4GB')
    assert merge('qchem', scf=4)['scf'] == 4
    stream = StringIO()
    write_gaussian_in(stream, Atoms('H2'), **kwargs, pop='(ReadAtoms(C,H),Full)')
    assert '%mem=4GB\n' in stream.getvalue()
    assert 'pop(ReadAtoms(C,H),Full)' in stream.getvalue()
    assert 'scf(XQC,Conver=10,MaxCycle=300)' in stream.getvalue()
    options = merge(SCF=['MaxCycles=15', 'MaxCycle=40'])
    assert options['scf'] == 'XQC,Conver=8,MaxCycle=40'


@pytest.mark.parametrize('options', ['(xqc', 'XQC)', 'XQC,,conver=8', 'XQC,(Tight)'])
def test_malformed_group(options):
    with pytest.raises(ValueError, match='Gaussian option'):
        merge(scf=options)


HEADER = """ Input orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1         16           0        0.000000    0.000000    0.000000
 ---------------------------------------------------------------------
"""
WARNING = ' >>>>>>>>>> Convergence criterion not met.\n'
ENERGY = ' SCF Done:  E(UB3LYP) = -398.125080444 A.U. after 257 cycles\n'
RECOVERED = ' Rotation gradient small -- convergence achieved.\n'
END = ' Normal termination of Gaussian 16\n'


@pytest.mark.parametrize('end', ['', END, HEADER + RECOVERED + ENERGY,
                                 ' E2 = -0.2\n' + RECOVERED, END + RECOVERED])
def test_scf_done_cannot_mask_a_failed_density(end):
    with pytest.raises(RuntimeError, match='SCF'):
        read_gaussian_out(StringIO(HEADER + WARNING + ENERGY + end))


@pytest.mark.parametrize('scf', ['', WARNING + ENERGY + RECOVERED])
def test_accept_conventional_and_recovered_xqc(scf):
    assert read_gaussian_out(StringIO(HEADER + scf + ENERGY + END)).get_potential_energy() < 0


def test_frequency_link_checks_its_own_density():
    first = HEADER + ENERGY + " 1\\1\\GINC-host\\opt\\\n" + END
    second = HEADER + WARNING + ENERGY
    with pytest.raises(SCFFailure, match='SCF'):
        read_gaussian_out(StringIO(first + second + END))
    recovered = read_gaussian_out(StringIO(first + second + RECOVERED + ENERGY + END))
    assert recovered.get_potential_energy() == read_gaussian_out(StringIO(first)).get_potential_energy()


def test_cleanup_retains_scf_evidence_and_unrelated_logs(tmp_path, monkeypatch):
    from kinbot.utils import clean_files
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'atom.com').write_text('# HF\n')
    log = ' Entering Gaussian System\n' + HEADER + WARNING + ENERGY + END
    (tmp_path / 'atom.log').write_text(log)
    (tmp_path / 'controller.log').write_text('active')
    clean_files(qc='gauss')
    assert (tmp_path / 'atom.log').read_text() == log
    assert (tmp_path / 'controller.log').read_text() == 'active'


LINK508 = 'No lower point found\n Error termination via Lnk1e in g16/l508.exe\n'
LINK701 = WARNING + 'SCFChk: convergence required\n Error termination in g16/l701.exe\n'


def run(tmp_path, monkeypatch, outputs, atom='S', label='s', **options):
    monkeypatch.chdir(tmp_path)
    calc = Gaussian(command='test', label=label, charge=0, mult=3, basis='cc-pVDZ',
                    method='B3LYP', Symm='None', scf='XQC,Conver=10,MaxCycle=512', **options)
    mol = Atoms(atom)
    mol.calc = calc
    calls = []

    def execute():
        calls.append(Path(label + '.com').read_text())
        text = outputs[len(calls) - 1]
        if text:
            Path(label + '.log').write_text(HEADER + text)
            Path(label + '.chk').write_bytes(b'checkpoint')
        if not text or 'Error termination' in text:
            raise RuntimeError('native failure')

    monkeypatch.setattr(calc, 'execute', execute)
    return mol, calls


def test_one_retry_keeps_theory_and_archives_native_evidence(tmp_path, monkeypatch):
    mol, calls = run(tmp_path, monkeypatch, [LINK508, ENERGY + END])
    assert mol.get_potential_energy() < 0
    assert len(calls) == 2 and 'CDIIS' in calls[1]
    for text in calls:
        assert all(k in text for k in ('B3LYP/cc-pVDZ', 'Conver=10', 'MaxCycle=512',
                                       'Symm', 'NoIncFock', '\n0 3\n'))
    assert mol.calc.parameters['scf'].startswith('XQC')
    archive, = Path('restart_gaussian_scf').iterdir()
    assert (archive / 's.log').read_text().endswith(LINK508)
    assert (archive / 's.chk').read_bytes() == b'checkpoint'
    assert (archive / 'retry.com').read_text() == calls[1]


@pytest.mark.parametrize('text,options', [
    (LINK508, {'scf_recovery': False}), ('Error termination in g16/l101.exe', {}),
    (None, {}), (LINK701, {'guess': 'Mix,Always'}), (LINK701, {'diatomic_scf_symmetry': False}),
    (LINK701, {'freq': '', 'symmetry': 'PG=C1'}), (LINK508, {'extra': 'Guess=Alter'})])
def test_no_replay_for_stale_custom_or_unrelated_failures(tmp_path, monkeypatch, text, options):
    mol, calls = run(tmp_path, monkeypatch, [text], 'O2', **options)
    Path('s.log').write_text(LINK508)
    with pytest.raises(RuntimeError):
        mol.get_potential_energy()
    assert len(calls) == 1 and 'scf_' not in calls[0] and '_symmetry' not in calls[0]


@pytest.mark.parametrize('failure,enabled,count', [
    (LINK508, True, 2), (LINK508, False, 1),
    ('Convergence failure -- run terminated.\nError termination in g16/l502.exe', True, 1)])
def test_sella_never_changes_coordinates_for_scf_failure(tmp_path, monkeypatch, failure, enabled, count):
    import sella
    from kinbot.optimization import run_sella

    mol, calls = run(tmp_path, monkeypatch, [failure, failure], scf_recovery=enabled)
    attempts = []

    def optimizer(mol, **options):
        attempts.append(options['internal'])
        return SimpleNamespace(run=lambda **kw: mol.get_potential_energy())

    monkeypatch.setattr(sella, 'Sella', optimizer)
    with pytest.raises(SCFFailure):
        run_sella(mol, 's', {}, steps=10, fmax=.01, retry=True)
    assert attempts == [False] and len(calls) == count


def test_identical_inputs_under_distinct_labels_get_independent_retries(tmp_path, monkeypatch):
    mol, calls = run(tmp_path, monkeypatch, [LINK508, ENERGY + END])
    assert mol.get_potential_energy() < 0
    mol, other = run(tmp_path, monkeypatch, [LINK508, ENERGY + END], label='other')
    assert mol.get_potential_energy() < 0
    assert calls == other
    assert len(list(Path('restart_gaussian_scf').iterdir())) == 2


def test_rejected_retry_is_bounded_across_restart(tmp_path, monkeypatch):
    mol, calls = run(tmp_path, monkeypatch, [LINK701, WARNING + ENERGY + END, LINK701], 'O2')
    for reason in ('SCF failed', 'already attempted'):
        with pytest.raises(RuntimeError, match=reason):
            mol.get_potential_energy()
        assert not mol.calc.results
    assert len(calls) == 3
    assert 'guess(Huckel)' in calls[1] and 'Symm(None)' not in calls[1]
    assert next(Path('restart_gaussian_scf').glob('*/failure.log')).read_text().endswith(END)


@pytest.mark.parametrize('length', [1.2, 1.3])
def test_diatomic_retry_validates_geometry_but_keeps_input_forces(tmp_path, monkeypatch, length):
    import numpy as np
    from ase.calculators.singlepoint import SinglePointCalculator
    from kinbot.ase_modules.calculators import gaussian

    mol, calls = run(tmp_path, monkeypatch, [LINK701, ENERGY + END], 'O2')
    mol.positions[1, 0] = 1.2
    output = Atoms('O2', positions=[[0, 0, 0], [0, 0, length]])
    forces = [[.1, 0, 0], [-.1, 0, 0]]
    output.calc = SinglePointCalculator(output, energy=-1., forces=forces)
    monkeypatch.setattr(gaussian, 'read', lambda *a, **kw: output)
    if length == 1.2:
        np.testing.assert_allclose(mol.get_forces(), forces)
    else:
        with pytest.raises(RuntimeError, match='changed geometry'):
            mol.get_forces()
        assert not mol.calc.results
    assert len(calls) == 2


@pytest.mark.parametrize('key', ['guess', 'Guess'])
def test_reuse_geometry_without_inheriting_read_or_dropping_mix(key):
    from kinbot.gaussian_input import fresh_guess
    kwargs = {key: '(Read,Mix,Always)'}
    fresh_guess(kwargs)
    assert kwargs == {'guess': 'Mix,Always'}
