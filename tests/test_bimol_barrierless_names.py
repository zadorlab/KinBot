import json

import pytest

from kinbot.bimol_association import enabled, read_report
from kinbot.parameters import Parameters


def read_input(tmp_path, **values):
    path = tmp_path / 'input.json'
    path.write_text(json.dumps(dict(bimol=1, barrier_threshold=50.,
                                    structure=[['H', 0., 0., 0.], ['H', 0., 0., 0.]],
                                    **values)))
    return Parameters(path).par


def test_barrierless_family_and_options(tmp_path):
    par = read_input(tmp_path, bimol_families=['barrierless'],
                     bimol_barrierless_kwargs={'max_poses': 6}, bimol_barrierless_branching='equal')
    assert enabled(par)
    assert par['bimol_barrierless_kwargs'] == {'max_poses': 6}
    assert par['bimol_barrierless_branching'] == 'equal'
    assert par['fc_compile'] is False


def test_barrierless_report_requires_current_version(tmp_path):
    path = tmp_path / 'barrierless.json'
    path.write_text(json.dumps({'status': 'finished'}))
    with pytest.raises(ValueError, match='fresh directory'):
        read_report(path)


def test_can_skip_barrierless_even_when_insertion_is_enabled(tmp_path):
    par = read_input(tmp_path, bimol_families=['carbene_insertion'], skip_families=['barrierless'])
    assert not enabled(par)
