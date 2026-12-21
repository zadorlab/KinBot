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
    assert path.do_irc_calculations() == -1


@pytest.mark.parametrize('bad_start,code', [(True, 'gauss'), (False, 'gauss'), (False, 'orca')])
def test_failed_irc_only_ends_the_affected_search(tmp_path, monkeypatch, caplog, bad_start, code):
    from ase.db import connect
    from kinbot.reaction_generator import ReactionGenerator

    monkeypatch.chdir(tmp_path)
    db = connect('kinbot.db')
    species = SimpleNamespace(natom=2, reac_ts_done=[1, 1])
    qc = SimpleNamespace(qc=code, db=db, check_qc=lambda _: 0)
    qc.for_level = lambda _: qc
    reaction = SimpleNamespace(instance_name='shift', species=species, qc=qc)
    if bad_start:
        qc.get_qc_geom = lambda *_: (0, np.full((2, 3), np.nan))
        reason = 'invalid IRC starting geometry'
    else:
        reason = 'No accepted IRC point'
        db.write(Atoms('OH'), name='shift_IRC_F', data=dict(
            status='error', irc_accepted_points=0, reason=reason))
        qc.check_qc = lambda job: 'error' if job.endswith('_F') else 'normal'
    driver = ReactionGenerator(species, {'bimol': False}, qc, None)
    driver._advance_irc(0, reaction, 12.)
    assert species.reac_ts_done == [-999, 1]
    assert 'shift' in caplog.text and reason in caplog.text


def test_failed_rotation_retries_from_input_with_both_requested_lengths(monkeypatch):
    from kinbot import modify_geom

    x = np.array([[-1., 0., 0.], [0., 0., 0.], [0., 1., 0.]])
    bond = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
    species = SimpleNamespace(natom=3, atom=list('CCC'))
    starts = []
    fit = modify_geom._fit

    def folded(start, *args):
        starts.append(start.copy())
        return .2 * start if len(starts) == 1 else fit(start, *args)

    monkeypatch.setattr(modify_geom, '_fit', folded)
    changes = [[0, 1, 2, 110.], [1, 0, 1.3], [2, 1, 1.6]]
    ok, fitted = modify_coordinates(species, 'bend', x, changes, bond)
    assert ok and len(starts) == 2 and not np.array_equal(starts[0], starts[1])
    np.testing.assert_array_equal(starts[1], x)
    assert Atoms('C3', fitted).get_angle(0, 1, 2) == pytest.approx(110.)


def test_h_shift_bends_the_free_leg_and_preserves_the_ring_bond():
    mol = Atoms('HCC', [[0., 1.09, 0.], [0., 0., 0.], [1.45, 0., 0.]])
    species = SimpleNamespace(natom=3, atom=list(mol.symbols))
    bond = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
    ok, mol.positions = modify_coordinates(species, 'shift', mol.positions, [[1, 0, 2, 70.]], bond)
    assert ok and mol.get_angle(1, 0, 2) == pytest.approx(70.)
    assert mol.get_distance(1, 2) == pytest.approx(1.45)


def test_ring_rotation_preserves_the_opposite_bond():
    from kinbot.stationary_pt import StationaryPoint

    ring = StationaryPoint('ring', 0, 1, smiles='C1=CCCCC1')
    ring.characterize()
    _, fitted = modify_coordinates(ring, 'bend', ring.geom, [[0, 1, 2, 90.]], ring.bond)
    i, j = np.where(np.triu(ring.bond, 1))
    np.testing.assert_allclose(np.linalg.norm(fitted[i] - fitted[j], axis=1),
                               np.linalg.norm(ring.geom[i] - ring.geom[j], axis=1), atol=.01)


def test_torsion_preserves_closing_bond_in_four_membered_ring():
    from kinbot.stationary_pt import StationaryPoint

    ring = StationaryPoint('ring', 0, 1, smiles='C1CCC1')
    ring.characterize()
    _, fitted = modify_coordinates(ring, 'twist', ring.geom, [[0, 1, 2, 3, 35.]], ring.bond)
    assert np.linalg.norm(fitted[0] - fitted[3]) == pytest.approx(
        np.linalg.norm(ring.geom[0] - ring.geom[3]), abs=.01)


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
