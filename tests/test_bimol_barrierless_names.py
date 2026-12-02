import json

import pytest

from kinbot.bimol_association import enabled
from kinbot.parameters import Parameters


def read_input(tmp_path, **values):
    path = tmp_path / 'input.json'
    path.write_text(json.dumps(dict(bimol=1, barrier_threshold=50.,
                                    structure=[['H', 0., 0., 0.], ['H', 0., 0., 0.]],
                                    **values)))
    return Parameters(path).par


@pytest.mark.parametrize('name', ['barrierless', 'association'])
def test_barrierless_family_and_options(tmp_path, name):
    par = read_input(tmp_path, bimol_families=[name], **{
        f'bimol_{name}_kwargs': {'max_poses': 6},
        f'bimol_{name}_branching': 'equal',
    })
    assert enabled(par)
    assert par['bimol_barrierless_kwargs'] == {'max_poses': 6}
    assert par['bimol_barrierless_branching'] == 'equal'
    assert par['fc_compile'] is False


@pytest.mark.parametrize('skip', ['association', 'barrierless'])
def test_can_skip_barrierless_even_when_insertion_is_enabled(tmp_path, skip):
    par = read_input(tmp_path, bimol_families=['carbene_insertion'], skip_families=[skip])
    assert not enabled(par)


def test_conflicting_pose_budgets_are_rejected(tmp_path):
    with pytest.raises(OSError, match='specify different values'):
        read_input(tmp_path, bimol_association_kwargs={'max_poses': 8},
                   bimol_barrierless_kwargs={'max_poses': 16})
