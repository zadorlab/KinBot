from io import StringIO
from types import SimpleNamespace

import pytest
from ase import Atoms

from kinbot.ase_modules.io.gaussian import read_gaussian_out, write_gaussian_in
from kinbot.qc import QuantumChemistry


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
