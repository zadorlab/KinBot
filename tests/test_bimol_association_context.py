"""Association restarts keep theory and supplied atom labels intact."""
import copy
import json
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from kinbot import bimol, bimol_association as association
from kinbot.bimol_scission import _fragment_labels
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import canonical_identity
from tests.test_bimol_addition import pair, point


def parameters(tmp_path, calculator):
    profiles = {level+'_profile': dict(calculator=calculator,
        **(dict(model_path='uma-s-1p1' if level=='l0' else 'uma-m-1p1', device='cpu')
           if calculator=='fairchem' else dict(method='HF', basis='STO-3G', command='g16')))
        for level in ('l0', 'l1')}
    path = tmp_path/'input.json'
    path.write_text(json.dumps(dict(barrier_threshold=50., **profiles)))
    par = Parameters(path, show_warnings=False).par
    par['bimol'] = 1
    return par


@pytest.mark.parametrize('calculator', ['gaussian', 'fairchem'])
def test_execution_changes_reuse_both_association_input_records(tmp_path, monkeypatch, calculator):
    monkeypatch.chdir(tmp_path)
    par = parameters(tmp_path, calculator)
    first = QuantumChemistry(par).for_level('l0')
    first.check_qc = Mock(return_value='normal')
    species = pair('C=C', '[OH]')
    job = first.qc_barrierless_fragments(species)
    records = {path: path.read_bytes() for path in (
        Path('bimol/barrierless/l0/search_input.json'), Path(job+'_input.json'))}
    changed = copy.deepcopy(par)
    changed['ppn'] += 1
    for level in ('l0', 'l1'):
        changed[level+'_profile'].update(device='cuda', command='/different/path/g16')
    restarted = QuantumChemistry(changed).for_level('l0')
    restarted.check_qc = Mock(return_value='normal')
    restarted._write_bimol_job = Mock()
    assert restarted.qc_barrierless_fragments(species) == job
    assert not restarted._write_bimol_job.called
    for path, original in records.items():
        assert path.read_bytes() == original


def test_old_association_records_are_preserved_without_guessing_their_theory(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    qc = QuantumChemistry(parameters(tmp_path, 'fairchem')).for_level('l0')
    qc.check_qc = Mock(return_value='normal')
    species = pair('C=C', '[OH]')
    qc.qc_barrierless_fragments(species)
    path = Path('bimol/barrierless/l0/search_input.json')
    old = json.loads(path.read_text())
    old.pop('theory')
    path.write_text(json.dumps(old))
    original = path.read_bytes()
    with pytest.raises(ValueError, match='scientific theory record'):
        qc.qc_barrierless_fragments(species)
    assert path.read_bytes() == original


def labelled_pair():
    first, second = point('[CH3]', 2), point('[H]', 2)
    first.isotopes = np.array([13, 0, 0, 0])
    first.formal_charges = np.zeros(first.natom, dtype=int)
    first.characterize()
    result = StationaryPoint('labelled methyl and H', 0, 1,
        atom=list(first.atom)+list(second.atom),
        geom=np.vstack((first.geom, second.geom+[0., 0., 5.])), fragA=first, fragB=second)
    _fragment_labels(result, result)
    result.characterize()
    return result


def test_association_pose_and_identity_keep_supplied_labels():
    species = labelled_pair()
    seed = dict(conformers=[0, 0], rotation_a=np.eye(3), rotation_b=np.eye(3))
    atoms = association._pose(species, [species.fragA.geom], [species.fragB.geom], seed, 4.)
    rebuilt = association._point(atoms)
    assert rebuilt.isotopes == [13, 0, 0, 0, 0]
    assert rebuilt.formal_charges == [0]*5
    assert canonical_identity(rebuilt)['id'] == canonical_identity(species)['id']
    assert bimol._endpoint_configuration(atoms)['id'] == canonical_identity(species)['id']


def test_association_worker_and_restart_record_include_labels(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    qc = QuantumChemistry(parameters(tmp_path, 'fairchem')).for_level('l0')
    qc.check_qc = Mock(return_value='normal')
    species = labelled_pair()
    qc.qc_barrierless_fragments(species)
    record = json.loads(Path('bimol/barrierless/l0/search_input.json').read_text())
    assert record['atom_labels']['isotopes'] == [13, 0, 0, 0, 0]
    species.fragA.isotopes[0] = 12
    with pytest.raises(ValueError, match='calculation settings changed'):
        qc.qc_barrierless_fragments(species)


@pytest.mark.parametrize('calculator,key,value', [
    ('gaussian', 'method', 'B3LYP'),
    ('gaussian', 'basis', '6-31G(d)'),
    ('fairchem', 'model_path', 'uma-m-1p1'),
])
def test_changed_calculation_theory_refuses_association_restart(tmp_path, monkeypatch, calculator, key, value):
    monkeypatch.chdir(tmp_path)
    par = parameters(tmp_path, calculator)
    first = QuantumChemistry(par).for_level('l0')
    first.check_qc = Mock(return_value='normal')
    species = pair('C=C', '[OH]')
    job = first.qc_barrierless_fragments(species)
    records = {path: path.read_bytes() for path in (
        Path('bimol/barrierless/l0/search_input.json'), Path(job+'_input.json'))}
    par['l0_profile'][key] = value
    with pytest.raises(ValueError, match='(calculator|calculation) settings changed'):
        changed = QuantumChemistry(par).for_level('l0')
        changed.check_qc = Mock(return_value='normal')
        changed.qc_barrierless_fragments(species)
    for path, original in records.items():
        assert path.read_bytes() == original
