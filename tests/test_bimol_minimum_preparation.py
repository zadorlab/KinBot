"""Symmetric guesses leave the symmetry plane before minimum optimization."""

import ast
import json
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from kinbot import geometry
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.stationary_pt import StationaryPoint


def test_displacement_breaks_planarity_without_mutating_input_or_random_sampling():
    original = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.]])
    saved = original.copy()
    random_state = np.random.get_state()
    shifted = geometry.perturb_geometry(original)
    np.testing.assert_array_equal(original, saved)
    np.testing.assert_array_equal(shifted, geometry.perturb_geometry(original))
    np.testing.assert_array_equal(np.random.get_state()[1], random_state[1])
    np.testing.assert_allclose(shifted.mean(axis=0), original.mean(axis=0), atol=1.e-15)
    assert np.max(np.linalg.norm(shifted-original, axis=1)) <= .010000001
    assert np.linalg.matrix_rank(shifted-shifted.mean(axis=0)) == 3


@pytest.mark.parametrize('calculator', ['gauss', 'qchem', 'orca', 'fc'])
@pytest.mark.parametrize('bimol', [False, True])
@pytest.mark.parametrize('operation', ['well', 'conformer'])
def test_only_bimolecular_well_writers_displace_coordinates(tmp_path, monkeypatch, calculator, bimol, operation):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=100.,
        qc=calculator, method='hf', basis='sto-3g', queuing='local',
        error_missing_local=0, high_level=0, fc_model_path='test-model')))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = bimol
    qc = QuantumChemistry(par, profile_backend=True)
    qc.submit_qc = Mock(return_value=0)
    point = StationaryPoint('water', 0, 1, atom=['O', 'H', 'H'],
        geom=np.array([[0., 0., 0.], [.96, 0., 0.], [-.24, .93, 0.]]))
    point.characterize()
    original = point.geom.copy()
    if operation == 'well':
        qc.qc_opt(point, point.geom, ext='_minimum_test')
    else:
        Path('conf').mkdir()
        qc.qc_conf(point, point.geom, 0)
    job = qc.submit_qc.call_args.args[0]
    tree = ast.parse(Path(job+'.py').read_text())
    constructor = next(node.value for node in ast.walk(tree)
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Call)
        and isinstance(node.value.func, ast.Name) and node.value.func.id == 'Atoms')
    submitted = np.asarray(ast.literal_eval(next(
        kw.value for kw in constructor.keywords if kw.arg == 'positions')))
    np.testing.assert_array_equal(point.geom, original)
    if bimol:
        assert not np.array_equal(submitted, original)
        assert np.max(np.linalg.norm(submitted-original, axis=1)) <= .010000001
    else:
        np.testing.assert_array_equal(submitted, original)
