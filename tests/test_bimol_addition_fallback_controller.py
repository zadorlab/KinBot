"""Missing entrance additions use stored intended minima and finish searches first."""

import copy
import json
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.db import connect

from kinbot import bimol, bimol_scission, reac_family
from kinbot.stereo_identity import canonical_identity
from test_bimol_addition import pair, enumerate_sites
from test_bimol_scission import setup_search
from test_bimol_sequential_poses import controller


def stored_minimum(species, state, qc, geometry=None):
    geometry = state['point'].geom if geometry is None else geometry
    qc.db.write(Atoms(species.atom, positions=geometry), name=state['job'],
        data=dict(status='normal', energy=-100., zpe=.01,
                  frequencies=[100.] * (3 * species.natom - 6)))
    state['minimum'] = bimol_scission._minimum(state, species, qc)
    return state['minimum']


def ready_product(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['bimol_addition_search'] = 'auto'
    state = species.bimol_product_searches[0]
    point = stored_minimum(species, state, qc)
    return species, par, qc, state, point


def add_connection(species, product, *, status=-1, connected=True, phase=None):
    reaction = SimpleNamespace(instance_name='actual_entrance_saddle',
        final_irc_processed=True, initial_reactant_connected=connected,
        products=[product], prod_opt=[SimpleNamespace(species=product)],
        irc_prod=product)
    if phase is not None:
        reaction.bimol_final_status = phase
    species.reac_obj.append(reaction)
    species.reac_ts_done.append(status)
    return reaction


def test_failed_repeat_can_use_only_the_matching_l1_product(tmp_path, monkeypatch):
    species, par, qc, state, point = ready_product(tmp_path, monkeypatch)
    reaction = add_connection(species, point)
    reaction.family_name = state['reaction'].family_name
    qc.for_job = Mock(return_value=qc)
    publish = Mock(return_value=point)
    monkeypatch.setattr('kinbot.species_routing.register_optimized_product', publish)
    recover = bimol_scission.recover_addition_minimum
    assert recover(species, reaction, point, par, qc) == (point, state['job'])
    publish.assert_called_once()
    qc.for_job.return_value = object()
    assert recover(species, reaction, point, par, qc) is None
    qc.for_job.return_value = qc
    labeled = copy.deepcopy(point)
    labeled.isotopes = [13] + [0] * (point.natom - 1)
    assert recover(species, reaction, labeled, par, qc) is None
    publish.assert_called_once()


def test_pending_reverse_search_does_not_start_force_or_declare_pst(tmp_path, monkeypatch):
    species, par, qc, state, point = ready_product(tmp_path, monkeypatch)
    submit = Mock(side_effect=AssertionError('Reverse search has not finished.'))
    monkeypatch.setattr(bimol, 'add_pose_search', submit)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not submit.called
    assert not getattr(species, 'bimol_associations', [])


def test_promoted_scission_saddle_must_finish_its_final_connection_check(
        tmp_path, monkeypatch):
    species, par, qc, state, point = ready_product(tmp_path, monkeypatch)
    for previous in species.bimol_product_searches:
        previous['done'] = True
    species.reac_obj.append(SimpleNamespace(product_search_result=str(state['result_file'])))
    species.reac_ts_done.append(7)
    start = Mock(side_effect=AssertionError('The promoted saddle still has an IRC running.'))
    monkeypatch.setattr(bimol, 'add_pose_search', start)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not start.called


def test_archived_reverse_candidate_waits_for_its_selected_saddle(tmp_path, monkeypatch):
    species, par, qc, state, point = ready_product(tmp_path, monkeypatch)
    for previous in species.bimol_product_searches:
        previous['done'] = True
    archived = SimpleNamespace(instance_name='archived_reverse',
        product_search_result=str(state['result_file']),
        final_representative='selected_saddle')
    selected = SimpleNamespace(instance_name='selected_saddle')
    species.reac_obj.extend([archived, selected])
    species.reac_name.extend([archived.instance_name, selected.instance_name])
    species.reac_ts_done.extend([-998, 7])
    start = Mock(wraps=bimol.add_pose_search)
    monkeypatch.setattr(bimol, 'add_pose_search', start)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not start.called
    assert not getattr(species, 'bimol_associations', [])
    species.reac_ts_done[-1] = -999
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert start.called


def test_failed_product_guesses_still_allow_a_forward_force_search(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['bimol_addition_search'] = 'auto'
    bimol._initialize_pose_searches(species, par)
    for state in species.bimol_product_searches:
        state['done'] = True
        saved = json.loads(state['result_file'].read_text())
        saved.update(phase='product_failed', error='The bonded seed did not produce a minimum.')
        state['result_file'].write_text(json.dumps(saved))
    start = Mock(wraps=bimol.add_pose_search)
    monkeypatch.setattr(bimol, 'add_pose_search', start)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert start.called
    assert not getattr(species, 'bimol_associations', [])


def test_zero_bonded_product_seeds_still_allow_a_forward_force_search(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['bimol_addition_search'] = 'auto'
    monkeypatch.setattr('kinbot.bimol_adducts.enumerate_adducts', Mock(return_value=[]))
    bimol_scission.initialize_product_searches(species, par, qc)
    assert not species.bimol_product_searches
    bimol._initialize_pose_searches(species, par)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert len(species.bimol_pose_searches) == 2
    assert not getattr(species, 'bimol_associations', [])


@pytest.mark.parametrize('expected', [False, True])
def test_forward_search_without_a_stored_minimum_still_retries_migrations(
        tmp_path, monkeypatch, expected):
    species, par, qc, finish, statuses = controller(tmp_path, monkeypatch, count=1)
    species.reac_obj[0].addition_fallback = True
    finish(0)
    bimol.advance_pose_searches(species, par, qc)
    found = species.reac_obj[1]
    found.final_irc_processed = True
    found.product_matches_expected = expected
    species.reac_ts_done[1] = -1
    assert bimol.advance_pose_searches(species, par, qc) is not expected
    assert species.bimol_pose_searches[0]['done'] is expected
    if not expected:
        assert qc.qc_bimol_search.call_args.kwargs == dict(
            attempt=1, start_after=[0, 0, 0, 0], sequential=True)


@pytest.mark.parametrize('connected', [True, False])
def test_only_a_saddle_connected_to_the_initial_pair_covers_the_target(
        tmp_path, monkeypatch, connected):
    species, _, _, state, point = ready_product(tmp_path, monkeypatch)
    wanted = canonical_identity(point)['id']
    add_connection(species, point, connected=connected)
    missing = bimol_scission.missing_addition_products(species, state['reaction'])
    assert (wanted not in missing) is connected


@pytest.mark.parametrize('phase', ['final_barrier_rejected', 'product_frequency_failed'])
def test_a_known_entrance_saddle_is_not_replaced_when_later_processing_fails(
        tmp_path, monkeypatch, phase):
    species, _, _, state, point = ready_product(tmp_path, monkeypatch)
    wanted = canonical_identity(point)['id']
    add_connection(species, point, status=-999, phase=phase)
    assert wanted not in bimol_scission.missing_addition_products(species, state['reaction'])


def test_invalid_saddle_frequencies_do_not_cover_the_target(tmp_path, monkeypatch):
    species, _, _, state, point = ready_product(tmp_path, monkeypatch)
    wanted = canonical_identity(point)['id']
    add_connection(species, point, status=-999, phase='ts_frequency_failed')
    assert wanted in bimol_scission.missing_addition_products(species, state['reaction'])


def test_independent_association_already_supplies_the_exact_target(tmp_path, monkeypatch):
    species, _, _, state, point = ready_product(tmp_path, monkeypatch)
    species.bimol_associations = [dict(products=[point], validated=True)]
    assert not bimol_scission.missing_addition_products(species, state['reaction'])


def test_same_connectivity_with_wrong_configuration_does_not_justify_declared_pst(
        tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair('C=CC[C@H](O)C', '[OH]')
    finder = enumerate_sites(species)
    par = dict(finder.par, bimol_addition_search='auto')
    qc = SimpleNamespace(db=connect('kinbot.db'), qc_command='')
    bimol_scission.initialize_product_searches(species, par, qc)
    state = species.bimol_product_searches[0]
    with pytest.raises(ValueError, match='specified stereochemical configuration'):
        stored_minimum(species, state, qc, state['point'].geom * [-1., 1., 1.])
    assert 'minimum' not in state
    assert not bimol_scission.intended_addition_products(species, state['reaction'])


def test_another_stored_minimum_is_available_when_the_lowest_refinement_fails(
        tmp_path, monkeypatch):
    species, _, _, state, point = ready_product(tmp_path, monkeypatch)
    alternate = dict(state, minimum=copy.copy(point))
    alternate['minimum'].energy += .01
    species.bimol_product_searches.append(alternate)
    identity = canonical_identity(point)['id']
    assert bimol_scission.intended_addition_products(species, state['reaction'])[identity] is state
    state['fallback_failed'] = True
    assert bimol_scission.intended_addition_products(species, state['reaction'])[identity] is alternate


def test_forward_search_continues_after_finding_the_other_diastereomer(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair('C=CC[C@H](O)C', '[OH]')
    finder = enumerate_sites(species)
    par = dict(finder.par, bimol_addition_search='auto')
    qc = SimpleNamespace(db=connect('kinbot.db'), qc_command='',
        check_qc=Mock(return_value=0), qc_bimol_search=Mock())
    bimol_scission.initialize_product_searches(species, par, qc)
    states = species.bimol_product_searches
    state, other = next((left, right) for left in states for right in states
        if np.array_equal(left['seed']['bond'], right['seed']['bond'])
        and canonical_identity(left['point'])['id'] != canonical_identity(right['point'])['id'])
    wanted = stored_minimum(species, state, qc)
    parent = state['reaction']
    parent.addition_fallback = True
    found = add_connection(species, other['point'])
    found.product_matches_expected = True  # Bond changes match, configuration does not.
    species.bimol_pose_searches = [dict(reaction=parent, active=len(species.reac_obj)-1,
        attempt=0, cursor=[0, 0, 0, 0], done=False)]
    assert canonical_identity(wanted)['id'] in bimol_scission.missing_addition_products(species, parent)
    assert bimol.advance_pose_searches(species, par, qc)
    assert not species.bimol_pose_searches[0]['done']
    assert qc.qc_bimol_search.call_args.kwargs == dict(attempt=1, start_after=[0, 0, 0, 0], sequential=True)


def test_restart_keeps_a_valid_minimum_after_failed_scission(tmp_path, monkeypatch):
    species, par, qc, state, point = ready_product(tmp_path, monkeypatch)
    wanted = canonical_identity(point)['id']
    for previous in species.bimol_product_searches:
        saved = json.loads(previous['result_file'].read_text())
        saved.update(phase='scission_failed', scission_step=-1)
        previous['result_file'].write_text(json.dumps(saved))
    fresh = pair('C=C', '[OH]')
    enumerate_sites(fresh)
    bimol_scission.initialize_product_searches(fresh, par, qc)
    bimol._initialize_pose_searches(fresh, par)
    assert bimol_scission.advance_addition_fallbacks(fresh, par, qc)
    parent = fresh.bimol_product_searches[0]['reaction']
    assert wanted in bimol_scission.intended_addition_products(fresh, parent)


@pytest.mark.parametrize('exhausted', [True, False])
def test_complete_reverse_force_declared_sequence_warns_and_does_not_duplicate(
        tmp_path, monkeypatch, caplog, exhausted):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['bimol_addition_search'] = 'auto'
    species.energy, species.zpe = -3.5, .01
    bimol._initialize_pose_searches(species, par)
    assert not species.bimol_pose_searches
    assert bimol_scission.advance_product_searches(species, par, qc)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not species.bimol_pose_searches
    monkeypatch.setattr(reac_family, 'carry_out_reaction', Mock(return_value=-1))
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert len(species.bimol_pose_searches) == 2

    def status(job):
        row = next(qc.db.select(name=job, sort='-id', limit=1), None)
        return row.data['status'] if row is not None else 0

    def force(reaction, *, attempt, start_after, sequential):
        assert sequential is True
        qc.db.write(Atoms(species.atom, positions=species.geom),
            name=bimol.search_job(reaction.instance_name, attempt, sequential=True),
            data=dict(status='error',
                      search=dict(candidates=[], exhausted=exhausted, calculation_failed=not exhausted)))

    qc.check_qc = status
    qc.qc_bimol_search = Mock(side_effect=force)
    assert bimol.advance_pose_searches(species, par, qc)
    assert not bimol.advance_pose_searches(species, par, qc)
    prepare = Mock(side_effect=lambda state, *args: state['minimum'])
    monkeypatch.setattr(bimol_scission, '_prepare_declared_product', prepare)
    assert not bimol_scission.advance_addition_fallbacks(species, par, qc)
    if not exhausted:
        assert not prepare.called
        assert not species.bimol_associations
        return
    assert prepare.called
    assert len(species.bimol_associations) == 1
    record = species.bimol_associations[0]
    assert record['declared'] and record['validated']
    assert 'assigning assumed PST capture' in record['warning']
    assert 'assumed, not demonstrated' in record['warning']
    assert 'pose budget exhausted' in record['warning']
    assert record['warning'] in caplog.text
    assert not bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert len(species.bimol_associations) == 1


def test_self_mirror_reactants_supply_reflected_entrance(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair('C1=CCCC1', '[OH]')
    finder = enumerate_sites(species)
    qc = SimpleNamespace(db=connect('kinbot.db'), qc_command='')
    bimol_scission.initialize_product_searches(species, finder.par, qc)
    state = species.bimol_product_searches[0]
    identity = canonical_identity(state['point'])
    assert identity['id'] != identity['mirror_id']
    add_connection(species, state['point'])
    assert {identity['id'], identity['mirror_id']} <= bimol_scission.connected_addition_products(species)
