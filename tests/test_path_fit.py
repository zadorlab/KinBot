"""No nonphysical geometries at the path-to-worker boundary."""
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms

from kinbot.irc import IRC
from kinbot.modify_geom import control_changes, modify_coordinates
from kinbot.reac_family import carry_out_reaction


def test_path_rejects_nonfinite_and_wrong_shape():
    owner = SimpleNamespace(rxn=SimpleNamespace(species=SimpleNamespace(natom=2)))
    for geom in (np.zeros((1, 3)), np.full((2, 3), np.nan), [[0., 0., 0.], [0., 0., np.inf]]):
        assert IRC.problem_in_geom(owner, geom)


def test_scheduled_step_zero_never_rewrites_input():
    qc = SimpleNamespace(par={}, qc_command='unused', check_qc=lambda _, *, ts_step: 'running')
    qc.for_level = lambda _: qc
    assert carry_out_reaction(SimpleNamespace(qc=qc, instance_name='path'), 0, '') == 0


@pytest.mark.parametrize('status', ['running', 'normal', 'error', 'missing'])
def test_irc_rechecks_both_directions_before_staging(tmp_path, monkeypatch, status):
    monkeypatch.chdir(tmp_path)
    qc = SimpleNamespace(qc='gauss', check_qc=lambda _: status,
                         get_qc_geom=lambda *_: (0, [[0, 0, 0], [1, 0, 0]]))
    qc.for_level = lambda _: qc
    rxn = SimpleNamespace(species=SimpleNamespace(natom=2), instance_name='ts', qc=qc)
    path = IRC(rxn, {'bimol': False})
    (tmp_path / 'ts.chk').write_bytes(b'parent')
    active = tmp_path / 'ts_IRC_F.chk'
    active.write_bytes(b'continued')
    path.do_irc_calculations()
    assert active.read_bytes() == b'continued'
    path.qc.get_qc_geom = lambda *_: (0, np.full((2, 3), np.nan))
    with pytest.raises(ValueError, match='starting geometry'):
        path.do_irc_calculations()


def test_only_explicit_distances_can_stretch_a_bond():
    water = Atoms('HOH', positions=[[-1, 0, 0], [0, 0, 0], [0, 1, 0]])
    species = SimpleNamespace(natom=3, atom=list(water.symbols))
    bond = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
    assert not control_changes(species, 'bend', water.positions, water.positions * 1.5,
                               [[0, 1, 2, 90.]], bond)
    assert not control_changes(species, 'nan', water.positions, water.positions * np.nan, [], bond)


def test_bond_creation_and_trajectory(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = SimpleNamespace(natom=2, atom=['H', 'H'])
    start = np.array([[0., 0., 0.], [1.2, 0., 0.]])
    ok, result = modify_coordinates(species, 'form', start, [[0, 1, .75]], np.zeros((2, 2)), 1)
    assert ok and np.linalg.norm(result[1] - result[0]) == pytest.approx(.75)
    assert np.allclose(result.mean(axis=0), start.mean(axis=0))
    assert (tmp_path / 'form_0.traj').is_file()


@pytest.mark.parametrize('family,indices', [('elim', [3, 0, 1, 6]), ('insert', [6, 1, 0])])
def test_finite_guess_at_each_step(family, indices):
    from kinbot.reactions.reac_h2_elim import H2Elim
    from kinbot.reactions.reac_r12_insertion_R import R12Insertion
    from kinbot.stationary_pt import StationaryPoint

    species = StationaryPoint('aldehyde', 0, 1, smiles='CC=O')
    species.characterize()
    reaction = (H2Elim if family == 'elim' else R12Insertion)(species, None, {}, indices, family)
    x = species.geom
    with np.errstate(invalid='raise', divide='raise'):
        for step in range(reaction.max_step):
            _, _, change, _ = reaction.get_constraints(step, x)
            targets = [[*(i-1 for i in indices), goal] for *indices, goal in change]
            ok, trial = modify_coordinates(species, family, x, targets, species.bond)
            assert ok and np.isfinite(trial).all() and not np.allclose(x, trial)
            x = trial


def test_rotor_order_keeps_length_of_selected_parent():
    from kinbot.zmatrix import order_rotors

    chain = np.diag(np.ones(12), k=1)
    rotors = [list(range(i, i+4)) for i in (4, 1, 9)]
    ordered, paths, parents, lengths = order_rotors(rotors, chain + chain.T, 13, ['C']*13)
    assert ordered == rotors and parents == [rotors[0], rotors[0]]
    assert lengths == [-1, 1] and paths == [[4], [9, 8, 7]]
