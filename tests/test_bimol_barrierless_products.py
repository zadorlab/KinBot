"""Complete products, state coverage and restart preservation for barrierless search."""
import json
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms

from kinbot import bimol, bimol_association as association
from kinbot.product_states import fragment_state_combinations
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import canonical_identity
from tests.test_bimol_addition import pair, point
from tests.test_bimol_product_spins import endpoint


def h_transfer():
    species = pair('C', '[OH]')
    # Preserve atom order: C,H,H,H,H,O,H. H4 moves to O5.
    geom = np.array([[0., 0., 0.], [1.08, 0., 0.], [-.54, .935, 0.],
                     [-.54, -.935, 0.], [6.96, 0., 0.], [6., 0., 0.],
                     [5.76, .93, 0.]])
    product = association._product_endpoint(species, geom)
    states, _, combinations, _ = fragment_state_combinations(product, preserve_labels=True)
    products = [states[index] for index in combinations[0]]
    assert len(products) == 2
    species.bimol_associations = [dict(products=products, validated=True,
                                      endpoint_geometry=geom.tolist())]
    return species, geom, products


def test_disconnected_h_transfer_is_reactive_not_an_encounter():
    species, geom, _ = h_transfer()
    initial = Atoms(species.atom, positions=species.geom, info=dict(charge=0, spin=2))
    final = Atoms(species.atom, positions=geom, info=dict(charge=0, spin=2))
    reference = bimol._endpoint_configuration(initial)
    assert association._kind(initial, reference) == 'encounter'
    assert association._kind(final, reference) == 'products'


def test_exchange_of_identical_hydrogens_does_not_create_a_new_channel():
    atoms = Atoms('H3', positions=[[0., 0., 0.], [.74, 0., 0.], [6., 0., 0.]],
                  info=dict(charge=0, spin=2))
    reference = bimol._endpoint_configuration(atoms)
    atoms.positions = atoms.positions[[0, 2, 1]]
    assert association._kind(atoms, reference) == 'encounter'


def test_coverage_compares_complete_products_and_retains_duplicate_slots():
    species, geom, products = h_transfer()
    assert association.endpoint_covered(species, geom)
    species.bimol_associations[0]['products'] = products[:1]
    assert not association.endpoint_covered(species, geom)
    h = point('[H]', 2)
    assert association.product_key([h, h]) != association.product_key([h])


def test_one_allowed_fragment_spin_assignment_does_not_cover_another():
    species = pair('[O]', '[O]', radical_mult=3)
    species.fragA.mult = 3
    species.mult = 1
    product = endpoint(point('[O]', 3), point('[O]', 3), mult=1)
    species.bimol_associations = [dict(products=[point('[O]', 1), point('[O]', 1)],
                                      validated=True)]
    assert not association.endpoint_covered(species, product.geom)


def test_fragment_charge_and_isotope_labels_reach_state_names():
    product = endpoint(point('[CH3]', 2), point('[H][H]', 1), mult=2)
    product.isotopes = [13] + [0] * (product.natom - 1)
    product.formal_charges = [0] * product.natom
    states, maps, combinations, _ = fragment_state_combinations(product, preserve_labels=True)
    chosen = [states[index] for index in combinations[0]]
    assert chosen[0].isotopes == [product.isotopes[i] for i in maps[0]]
    assert chosen[0].formal_charges == [0] * chosen[0].natom
    unlabelled, _, old_combinations, _ = fragment_state_combinations(product)
    assert association.product_key(chosen) != association.product_key(
        [unlabelled[index] for index in old_combinations[0]])


def test_atomic_product_requires_no_vibrational_modes():
    product = point('[H]', 2)
    product.energy, product.zpe, product.freq = -.5, 0., []
    association.check_product(product, canonical_identity(product)['id'], 50.)
    product.freq = [100.]
    with pytest.raises(ValueError, match='frequencies'):
        association.check_product(product, canonical_identity(product)['id'], 50.)


def test_methanol_barrierless_well_gets_its_co_rotor_scan():
    from kinbot.hindered_rotors import HIR

    methyl, hydroxyl = point('[CH3]', 2), point('[OH]', 2)
    pair = NS(atom=[*methyl.atom, *hydroxyl.atom], charge=0, mult=1, fragA=methyl, fragB=hydroxyl)
    coordinates = point('CO', 1).geom[[0, 2, 3, 4, 1, 5]]
    methanol = association._product_endpoint(pair, coordinates)
    assert len(methanol.dihed) == 1
    assert set(methanol.dihed[0][1:3]) == {0, 4}
    qc = NS(qc='gauss', qc_hir=Mock(return_value='scan'))
    hir = HIR(methanol, qc, dict(nrotation=12, plot_hir_profiles=0, rotor_0_test=1))
    hir.generate_hir_geoms(coordinates, rigid=False)
    assert qc.qc_hir.call_count == 12
    assert hir.scan_jobs == [['scan'] * 12]


@pytest.mark.parametrize('farther', [(), (False,), (False, True), (True,)])
def test_fragmented_product_preparation_uses_and_reuses_ordinary_optimizations(tmp_path, monkeypatch, farther):
    from kinbot.bimol import _endpoint_configuration
    from tests.test_bimol_product_spins import CompletedQC, CompletedOptimization
    class QC(CompletedQC):
        def write(self, species, job, energy, zpe=0.):
            super().write(species, job, energy, zpe)
            count = 0 if species.natom == 1 else 1 if species.natom == 2 else 3*species.natom-6
            row = list(self.db.select(name=job))[-1]
            self.db.update(row.id, data=dict(row.data, frequencies=[100.] * count))
    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    species, geom, products = h_transfer()
    species.energy, species.zpe = -20., .02
    candidate = dict(geometry=geom.tolist(), pose=0,
        identity=_endpoint_configuration(Atoms(species.atom, positions=geom, info=dict(charge=0, spin=2))))
    qc = QC(tmp_path)
    qc.qc = 'fc'
    pool = []
    checks = [dict(product=candidate['identity']['id'], farther_result=dict(
        association_path_usable=True, identity=candidate['identity'] if hit else canonical_identity(species)))
        for hit in farther]
    record = association.prepare_product(species, candidate, dict(poses=[{}], approach_checks=checks),
        qc.par, qc, association.settings({}), optimizations=pool)
    if record['warning']:
        assert record['warning'].startswith('L1 pose p0000 from 4.00 A')
    if not farther:
        assert 'No farther-start result' in record['warning']
    elif not all(farther):
        assert f'{sum(farther)} of {len(farther)} checks from 4.50 A' in record['warning']
    else:
        assert record['warning'] is None
    assert record['farther_approach_confirmed'] == any(farther)
    assert len(record['products']) == 2 and len(record['source_jobs']) == 2
    assert association.product_key(record['products']) == association.product_key(products)
    assert record['product_spin_selection']['selected_combination'] == [0, 1]
    assert record['reaction_energy_kcal'] == pytest.approx((
        sum(p.energy+p.zpe for p in record['products']) - species.energy-species.zpe)*627.509474)
    old_calls, old_pool = list(qc.opt_calls), list(pool)
    repeated = association.prepare_product(species, candidate, dict(poses=[{}]),
        qc.par, qc, association.settings({}), optimizations=pool)
    assert qc.opt_calls == old_calls and pool == old_pool
    assert repeated['source_jobs'] == record['source_jobs']


def test_new_l1_reactive_seeds_are_appended_after_saved_pose_directories(tmp_path, monkeypatch):
    from scipy.spatial.transform import Rotation
    species, geom, _ = h_transfer()
    rng = np.random.default_rng(77)
    seeds = [dict(conformers=[0, 0], rotation_a=Rotation.random(random_state=rng).as_matrix().tolist(),
                  rotation_b=Rotation.random(random_state=rng).as_matrix().tolist()) for _ in range(2)]
    previous = dict(input_sha256='old_l0', adducts=[{}], poses=[dict(
        seed=seed, kind=kind, result=dict(association_path_usable=True))
        for seed, kind in zip(seeds, ['products', 'adduct'])])
    atoms = Atoms(species.atom, positions=geom, info=dict(charge=0, spin=2))
    monkeypatch.setattr(association, '_optimized_fragments', lambda symbols, conformers, *args: conformers)
    monkeypatch.setattr(association, '_approach_checks', lambda *args: [])
    destinations = []
    def minimum(start, calculator, directory, options):
        destinations.append((str(directory), start.positions.copy()))
        return atoms.copy(), dict(geometry=geom.tolist(), energy_eV=-1., converged=True,
            association_path_usable=True, identity=bimol._endpoint_configuration(atoms))
    monkeypatch.setattr(association, 'minimize', minimum)
    args = (species, [species.fragA.geom.tolist()], [species.fragB.geom.tolist()], None, tmp_path)
    old_previous = dict(previous, poses=previous['poses'][1:])
    report = association.run_search(*args, overrides=dict(max_poses=2), previous=old_previous)
    report.pop('product_policy')
    (tmp_path/'association.json').write_text(json.dumps(report))
    old_start = destinations[0][1]
    destinations.clear()
    upgraded = association.run_search(*args, overrides=dict(max_poses=2), previous=previous)
    assert [pose['seed'] for pose in upgraded['poses']] == [seeds[1], seeds[0]]
    np.testing.assert_array_equal(destinations[0][1], old_start)
    assert [Path(path).name for path, _ in destinations] == ['p0000', 'p0001']


def test_saved_farther_check_reuses_seed_after_an_identity_correction(monkeypatch, tmp_path):
    species, geom, _ = h_transfer()
    seed = dict(conformers=[0, 0], rotation_a=np.eye(3).tolist(), rotation_b=np.eye(3).tolist())
    final = Atoms(species.atom, positions=geom, info=dict(charge=0, spin=2))
    identity = bimol._endpoint_configuration(final)
    report = dict(adducts=[dict(identity=identity, pose=0)], poses=[dict(seed=seed)])
    old = dict(seed=seed, product='outdated identity', farther_result=dict(
        geometry=geom.tolist(), converged=True, energy_eV=-1., maximum_force_eV_A=.0005,
        maximum_atomic_step_A=.03, largest_energy_increase_eV=.1,
        association_path_usable=False, identity=dict(id='outdated identity')))
    minimum = Mock(side_effect=AssertionError('The farther optimization already exists'))
    monkeypatch.setattr(association, 'minimize', minimum)
    checks = association._approach_checks(species, [], [], report, None, tmp_path,
                                         association.settings({}), [old])
    assert checks[0]['product'] == checks[0]['farther_result']['identity']['id'] == identity['id']
    assert checks[0]['farther_result']['association_path_usable']
    assert not minimum.called


def test_covered_reverse_minimum_is_rechecked_if_association_is_disabled(tmp_path, monkeypatch):
    from kinbot import bimol_scission, reac_family
    from tests.test_bimol_scission import setup_search
    species, par, qc = setup_search(tmp_path, monkeypatch)
    bimol_scission.advance_product_searches(species, par, qc)
    species.bimol_associations = [dict(products=[state['point']], validated=True)
                                 for state in species.bimol_product_searches]
    carry = Mock(side_effect=lambda reaction, step, command, bimol: -1)
    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert not carry.called
    assert any(json.loads(state['result_file'].read_text())['phase'] == 'association_covered'
               for state in species.bimol_product_searches)
    species.bimol_associations = []
    bimol_scission.initialize_product_searches(species, par, qc)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert carry.called


def test_old_duplicate_product_still_restores_its_own_reverse_job(tmp_path, monkeypatch):
    from kinbot import bimol_scission
    from tests.test_bimol_scission import setup_search
    species, par, qc = setup_search(tmp_path, monkeypatch)
    state = species.bimol_product_searches[0]
    saved = json.loads(state['result_file'].read_text())
    saved.update(phase='duplicate_minimum')
    state['result_file'].write_text(json.dumps(saved))
    qc.db.write(Atoms(species.atom, positions=state['point'].geom),
        name='pi_scission_'+state['digest'], data=dict(status='normal'))
    bimol_scission.initialize_product_searches(species, par, qc)
    restored = next(item for item in species.bimol_product_searches if item['digest'] == state['digest'])
    assert not restored['done']


def test_barrierless_pair_covers_h_abstraction_before_force_search(tmp_path, monkeypatch):
    from kinbot.reaction_finder_bimol import ReactionFinderBimol
    from kinbot.parameters import Parameters
    monkeypatch.chdir(tmp_path)
    species, _, _ = h_transfer()
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50., high_level=0)))
    par = dict(Parameters('input.json').par, bimol=1, bimol_families=['abstraction'],
               scan_step=20, bimol_search_kwargs={}, conformer_search=0)
    ReactionFinderBimol(species, par, None).find_reactions()
    association.skip_covered_reactions(species)
    covered = [reaction for reaction in species.reac_obj
               if getattr(reaction, 'association_covered', None)]
    assert covered
    qc = NS(check_qc=Mock(return_value=0), qc_bimol_search=Mock())
    bimol.prepare_bimolecular_reactions(species, par, qc)
    assert not qc.qc_bimol_search.called


def test_covered_product_does_not_cover_another_left_irc_endpoint():
    species, geom, _ = h_transfer()
    validation = dict(initial_reactant_connected=True, endpoints=[
        dict(state='reactant', geometry_angstrom=species.geom.tolist()),
        dict(state='product', geometry_angstrom=geom.tolist())])
    assert association.candidate_covered(species, validation)
    validation['initial_reactant_connected'] = False
    assert not association.candidate_covered(species, validation)


def test_nonsequential_covered_candidate_is_checked_before_l1_export(tmp_path, monkeypatch):
    from kinbot.reactions.reac_abstraction import Abstraction
    monkeypatch.chdir(tmp_path)
    species, geom, _ = h_transfer()
    par = dict(bimol=1, scan_step=20, bimol_search_kwargs=dict(sequential=False))
    reaction = Abstraction(species, None, par, [5, 4, 0], 'abstraction')
    candidate = dict(geometry=species.geom.tolist(), directory='saved_candidate',
                     result=dict(energy=-1.))
    validation = dict(valid=True, initial_reactant_connected=True, endpoints=[
        dict(state='reactant', direction='forward', geometry_angstrom=species.geom.tolist()),
        dict(state='product', direction='reverse', geometry_angstrom=geom.tolist())])
    def rows(name):
        data = dict(validation=validation) if name.endswith('_bimol_irc') else dict(
            search=dict(candidates=[candidate]))
        return [NS(data=data)]
    qc = NS(db=NS(select=rows), check_qc=lambda name: 'normal' if (
        name == bimol.search_job('abstraction') or name.endswith('_bimol_irc')) else 0)
    values = dict(reac_type='abstraction', reac_inst=[5, 4, 0], reac_step=0,
        reac_scan_energy=[], reac_ts_done=0, reac_ts_geom=0, reac_ts_freq=0,
        reac_name='abstraction', reac_obj=reaction)
    for field, value in values.items():
        setattr(species, field, [value])
    worker = Path(bimol.search_job('abstraction') + '.py')
    worker.parent.mkdir(parents=True)
    from tests.test_bimol_equivalent_workers import write_force_input
    write_force_input(worker, species)
    bimol.prepare_bimolecular_reactions(species, par, qc)
    assert species.reac_obj == [reaction] and species.reac_ts_done == [-998]
    assert not json.loads(Path('bimol/validated_l0/index.json').read_text())['validated_l0']
    assert reaction.bimol_final_status == 'covered_by_association'
    from kinbot import postprocess
    from kinbot.species_routing import routing_key
    species.bimol_associations[0].update(reaction_energy_kcal=-1., start_distance=4.)
    postprocess.create_summary_file(species, qc, par)
    summary = Path(f'summary_{routing_key(species)}.out').read_text()
    assert '# BARRIERLESS-COVERED abstraction' in summary
    assert 'FAILED' not in summary


def test_old_disconnected_pose_is_promoted_without_repeating_minimization(tmp_path, monkeypatch):
    species, geom, _ = h_transfer()
    atoms = Atoms(species.atom, positions=geom, info=dict(charge=0, spin=2))
    result = dict(geometry=geom.tolist(), energy_eV=-10., converged=True,
                  association_path_usable=True, identity=bimol._endpoint_configuration(atoms))
    calls = []
    monkeypatch.setattr(association, '_optimized_fragments', lambda symbols, conformers, *args: conformers)
    def minimum(start, calculator, directory, options):
        calls.append(str(directory))
        return atoms, result
    monkeypatch.setattr(association, 'minimize', minimum)
    monkeypatch.setattr(association, '_approach_checks', lambda *args: [])
    args = (species, [species.fragA.geom.tolist()], [species.fragB.geom.tolist()], None, tmp_path)
    report = association.run_search(*args, overrides=dict(max_poses=1))
    assert report['poses'][0]['kind'] == 'products'
    report.pop('product_policy')
    report['poses'][0]['kind'] = 'unexpected fragments'
    report['adducts'] = []
    (tmp_path/'association.json').write_text(json.dumps(report))
    # An old minimum is cached by minimize, even though its report rejected
    # the disconnected products. Rebuilding that report adds the candidate.
    recovered = association.run_search(*args, overrides=dict(max_poses=1))
    assert recovered['adducts'][0]['kind'] == 'products'
    assert recovered['adducts'][0]['geometry'] == geom.tolist()


def test_covered_restart_stops_before_submitting_the_first_missing_force_job(tmp_path, monkeypatch):
    from tests.test_bimol_sequential_poses import controller
    species, par, qc, finish, statuses = controller(tmp_path, monkeypatch, count=1)
    qc.qc_bimol_search.reset_mock()
    species.reac_obj[0].association_covered = ('known product pair',)
    # A saved worker found a different connection. Restore that saddle before
    # suppressing new searches for the original covered target.
    finish(0)
    assert not bimol.advance_pose_searches(species, par, qc)
    assert len(species.reac_obj) == 2
    species.reac_ts_done[1] = -999
    assert bimol.advance_pose_searches(species, par, qc) is False
    assert species.bimol_pose_searches[0]['done']
    assert not qc.qc_bimol_search.called
