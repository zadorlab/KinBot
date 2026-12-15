"""Cycloaddition openings use L1 and never enter the assumed-PST fallback."""

import ast
import json
import copy
import hashlib
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import networkx as nx
import pytest
from ase import Atoms
from ase.db import connect

from kinbot import bimol, bimol_scission, reac_family
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.stationary_pt import StationaryPoint
from tests.test_bimol_addition import point


def pair(first='C=CC=C', second='C=C'):
    a, b = point(first, 1), point(second, 1)
    species = StationaryPoint('cycloaddition', 0, 1,
        atom=list(a.atom) + list(b.atom),
        geom=np.vstack((a.geom, b.geom + [12., 0., 0.])), fragA=a, fragB=b)
    species.characterize()
    return species


@pytest.mark.parametrize('filename,family', [
    ('butadiene_ethene.json', 'Diels_alder_addition'),
    ('ozone_ethene.json', 'r32_cycloaddition'),
])
def test_example_prepares_cycloaddition_without_collision_parameters(filename, family):
    path = Path(__file__).resolve().parents[1] / 'examples' / 'bimol_cycloaddition' / filename
    par = Parameters(path).par
    assert par['me'] == par['run_me'] == 0
    species = bimol.prepare_reactants(par)
    ReactionFinderBimol(species, par, None).find_reactions()
    assert set(species.reac_type) == {family}


def setup_search(tmp_path, monkeypatch, first='C=CC=C', second='C=C', family='Diels_alder_addition'):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=100.,
        bimol_families=[family], high_level=0, me=0,
        conformer_search=0, rotor_scan=0)))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    species = pair(first, second)
    qc = SimpleNamespace(db=connect('kinbot.db'), qc_command='')
    qc.for_level = Mock(return_value=qc)
    qc.check_qc = Mock(side_effect=lambda job: 'normal' if list(qc.db.select(name=job)) else 0)

    def optimize(point, geom, ext, initial_product):
        from kinbot.species_routing import routing_name
        assert initial_product
        qc.db.write(Atoms(point.atom, positions=geom), name=routing_name(point) + ext,
            data=dict(status='normal', energy=-100., zpe=.01,
                      frequencies=[100.] * (3 * point.natom - 6)))

    qc.qc_opt = Mock(side_effect=optimize)
    qc.get_qc_freq = lambda job, natom: (0, list(qc.db.get(name=job).data['frequencies']))
    qc.get_qc_geom = lambda job, natom: (0, qc.db.get(name=job).positions)
    ReactionFinderBimol(species, par, qc).find_reactions()
    bimol_scission.initialize_product_searches(species, par, qc)
    return species, par, qc


@pytest.mark.parametrize('first,second,family,reverse_class', [
    ('C=CC=C', 'C=C', 'Diels_alder_addition', 'DielsAlder'),
    ('C=CC=C', 'C#C', 'Diels_alder_addition', 'DielsAlder'),
    ('C=C', 'C=C', 'r22_cycloaddition', 'R22Cycloaddition'),
    ('C=C', '[CH2]', 'r12_cycloaddition', 'R12Cycloaddition'),
    ('[O-][O+]=O', 'C=C', 'r32_cycloaddition', 'R32Cycloaddition'),
    ('C#[N+][O-]', 'C=C', 'r32_cycloaddition', 'R32Cycloaddition'),
    ('C=CC=C', 'O=S=O', 'cheletropic_addition', 'CheletropicAddition'),
])
def test_product_search_uses_mapped_reverse_class_and_l1(tmp_path, monkeypatch,
        first, second, family, reverse_class):
    species, par, qc = setup_search(tmp_path, monkeypatch, first, second, family)
    assert species.bimol_product_searches
    bimol._initialize_pose_searches(species, par)
    assert not species.bimol_pose_searches
    assert bimol_scission.advance_product_searches(species, par, qc)

    def carry(reaction, step, command, bimol):
        assert type(reaction).__name__ == reverse_class
        assert reaction.search_from_product and bimol == 0
        assert len(reaction.instance) in (3, 4, 5, 6)
        state = next(item for item in species.bimol_product_searches
                     if item.get('scission') is reaction)
        np.testing.assert_array_equal(reaction.species.geom, state['minimum'].geom)
        np.testing.assert_array_equal(reaction.species.geom,
                                      qc.db.get(name=state['job']).positions)
        qc.db.write(Atoms(reaction.species.atom, positions=reaction.species.geom),
            name=reaction.instance_name, data=dict(status='normal', energy=-99., zpe=.01,
                frequencies=[-500.] + [100.] * (3 * species.natom - 7)))
        return reaction.max_step + 1

    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    promoted = [reaction for reaction in species.reac_obj if hasattr(reaction, 'product_search_result')]
    assert promoted
    for reaction in promoted:
        assert reaction.family_name == family
        assert reaction.cycloaddition['formed_bonds']
        assert reaction.get_bimol_search_data()['formed_bonds'] == reaction.cycloaddition['formed_bonds']
        ts = bimol.build_bimolecular_ts(reaction, qc)
        assert len(ts.ts_endpoint_graphs) == 2
        assert ts.freq[0] == -500.
    assert all(call.args[0] == 'l1' for call in qc.for_level.call_args_list)
    assert not bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not getattr(species, 'bimol_associations', [])


def test_failed_cycloaddition_never_starts_forces_or_pst(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    qc.check_qc = Mock(return_value='error')
    assert not bimol_scission.advance_product_searches(species, par, qc)
    add_pose = Mock(side_effect=AssertionError('A cycloaddition started a force/PST fallback.'))
    monkeypatch.setattr(bimol, 'add_pose_search', add_pose)
    assert not bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not add_pose.called
    assert not getattr(species, 'bimol_associations', [])


def test_pi_force_switch_does_not_disable_reverse_cycloadditions(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['bimol_addition_search'] = 'force'
    bimol_scission.initialize_product_searches(species, par, qc)
    assert species.bimol_product_searches
    assert all(reaction.product_search_template for reaction in species.reac_obj)


@pytest.mark.parametrize('old_step', [1, 2])
def test_optimized_product_start_does_not_reuse_old_reverse_steps(tmp_path, monkeypatch, old_step):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    states = species.bimol_product_searches
    for state in states:
        old = json.loads(state['result_file'].read_text())
        del old['input']['reverse_start']
        digest = hashlib.sha256(json.dumps(old['input'], sort_keys=True).encode()).hexdigest()[:20]
        directory = Path('bimol/products', digest)
        directory.mkdir(parents=True)
        old.update(phase='scission', scission_step=old_step)
        (directory/'result.json').write_text(json.dumps(old))
    bimol_scission.initialize_product_searches(species, par, qc)
    assert all(state['step'] == 0 for state in species.bimol_product_searches)
    assert all(json.loads(state['result_file'].read_text())['input']['reverse_start']
               == 'optimized_product' for state in species.bimol_product_searches)


def test_changed_cycloadduct_can_supply_guess_without_claiming_a_minimum(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    assert bimol_scission.advance_product_searches(species, par, qc)
    for state in species.bimol_product_searches:
        qc.db.write(Atoms(species.atom, positions=species.geom), name=state['job'],
            data=dict(status='normal', energy=-100., zpe=.01,
                      frequencies=[100.] * (3 * species.natom - 6)))

    def carry(reaction, step, command, bimol):
        assert reaction.search_from_product
        return -1

    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    for state in species.bimol_product_searches:
        record = json.loads(state['result_file'].read_text())
        assert record['using_initial_ring_for_opening']
        assert record['product_minimum_valid'] is False
        assert 'product_energy_hartree' not in record
        assert (state['result_file'].parent / 'ring_guess.xyz').is_file()
    assert not bimol_scission.advance_addition_fallbacks(species, par, qc)


def test_reflected_epoxide_only_opens_from_the_requested_ring(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch, 'CC=O', '[CH2]', 'r12_cycloaddition')
    states = species.bimol_product_searches
    assert states
    assert bimol_scission.advance_product_searches(species, par, qc)
    for state in states:
        mirror = state['point'].geom * [-1., 1., 1.]
        qc.db.write(Atoms(species.atom, positions=mirror), name=state['job'],
            data=dict(status='normal', energy=-100., zpe=.01,
                      frequencies=[100.] * (3 * species.natom - 6)))
    monkeypatch.setattr(reac_family, 'carry_out_reaction', Mock(return_value=-1))
    assert not bimol_scission.advance_product_searches(species, par, qc)
    for state in states:
        record = json.loads(state['result_file'].read_text())
        assert 'specified stereochemical configuration' in record['product_optimization_error']
        assert record['using_initial_ring_for_opening'] and not record['product_minimum_valid']
        assert 'product_energy_hartree' not in record
        np.testing.assert_array_equal(state['scission'].species.geom, state['point'].geom)


@pytest.mark.parametrize('calculator', ['gauss', 'qchem'])
def test_reverse_scan_uses_assigned_l1_without_changing_ordinary_scan(tmp_path, monkeypatch, calculator):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=100.,
        qc=calculator, method='hf', basis='sto-3g',
        scan_method='b3lyp', scan_basis='6-31g(d)', queuing='local',
        error_missing_local=0, high_level=0)))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    qc = QuantumChemistry(par, profile_backend=True)
    arguments = dict(job='cyclo_scission_test', mult=1, charge=0, nel=20,
                     ts=1, step=0, max_step=30, scan=1)
    kwargs = qc.get_qc_arguments(**arguments, search_from_product=True)
    assert kwargs['method'] == 'hf'
    assert kwargs['basis'] == 'sto-3g'
    qc.par['bimol'] = 0
    ordinary = qc.get_qc_arguments(**arguments, search_from_product=True)
    assert ordinary['method'] == 'b3lyp'
    assert ordinary['basis'] == '6-31g(d)'


def test_reverse_scan_waits_and_selects_the_ordinary_maximum(tmp_path):
    path = tmp_path / 'result.json'
    path.write_text('{}')
    reaction = SimpleNamespace(scan=1, max_step=30, instance_name='scan')
    state = dict(scission=reaction, step=1, scan_energies=[],
                 scan_recorded_step=-1, result_file=path)
    qc = SimpleNamespace(check_qc=Mock(return_value='running'),
                         get_qc_energy=Mock(return_value=(0, -100.)))
    assert bimol_scission._reverse_scan_step(state, qc) is None
    assert state['scan_energies'] == []
    qc.check_qc.return_value = 'normal'
    for step, energy in ((1, -100.), (2, -99.), (3, -99.5)):
        state['step'] = step
        qc.get_qc_energy.return_value = (0, energy)
        result = bimol_scission._reverse_scan_step(state, qc)
    assert result == reaction.max_step
    assert state['scan_energies'] == [-100., -99., -99.5]
    # Re-reading the same completed step must not manufacture a flat scan.
    assert bimol_scission._reverse_scan_step(state, qc) == reaction.max_step
    assert len(state['scan_energies']) == 3
    assert json.loads(path.read_text())['scission_scan_recorded_step'] == 3


@pytest.mark.parametrize('status', [0, 'error'])
@pytest.mark.parametrize('step', [1, 3])
def test_missing_ring_opening_cannot_supply_a_scan_energy(status, step):
    state = dict(scission=SimpleNamespace(scan=1, max_step=3, instance_name='ring'),
                 step=step)
    qc = SimpleNamespace(check_qc=Mock(return_value=status))
    assert bimol_scission._reverse_scan_step(state, qc) == -1


def test_reverse_scan_with_no_turning_point_advances_to_saddle_optimization(tmp_path):
    path = tmp_path / 'result.json'
    path.write_text('{}')
    reaction = SimpleNamespace(scan=1, max_step=3, instance_name='scan')
    state = dict(scission=reaction, step=3, scan_energies=[-100., -99.],
                 scan_recorded_step=2, result_file=path)
    qc = SimpleNamespace(check_qc=Mock(return_value='normal'),
                         get_qc_energy=Mock(return_value=(0, -98.)))
    assert bimol_scission._reverse_scan_step(state, qc) == reaction.max_step
    assert state['scan_energies'] == [-100., -99., -98.]


@pytest.mark.parametrize('last_energy,use_last,missing_previous', [
    (-98., True, False), (-99.5, False, False), (-99.5, False, True),
])
def test_scan_limit_submits_one_ts_from_the_selected_geometry(
        tmp_path, monkeypatch, last_energy, use_last, missing_previous):
    from kinbot.run_format import ensure_current_run
    ensure_current_run(tmp_path, create=True)
    species, par, qc = setup_search(tmp_path, monkeypatch, first='C=C',
                                    second='[CH2]', family='r12_cycloaddition')
    bimol_scission.advance_product_searches(species, par, qc)
    with monkeypatch.context() as patch:
        patch.setattr(reac_family, 'carry_out_reaction', lambda *a, **kw: 1)
        bimol_scission.advance_product_searches(species, par, qc)
    state, = species.bimol_product_searches
    reaction = state['scission']
    state.update(step=reaction.max_step, scan_energies=[-100., -99.],
                 scan_recorded_step=reaction.max_step - 1)
    backend = QuantumChemistry(par, profile_backend=True)
    reaction.qc = backend
    backend.check_qc = Mock(return_value='normal')
    backend.submit_qc = Mock(return_value=1)
    qc.get_qc_energy = Mock(return_value=(0, last_energy))
    qc.get_qc_freq = Mock(return_value=(1, []))
    previous = reaction.species.geom.copy()
    latest = previous.copy()
    latest[reaction.instance[2], 0] += .15
    for geom in ([latest] if missing_previous else [previous, latest]):
        qc.db.write(Atoms(reaction.species.atom, positions=geom),
                    name=reaction.instance_name, data=dict(status='normal'))
    if missing_previous:
        assert not bimol_scission.advance_product_searches(species, par, qc)
        backend.submit_qc.assert_not_called()
        assert json.loads(state['result_file'].read_text())['phase'] == 'scission_failed'
        return
    for _ in range(2):
        assert bimol_scission.advance_product_searches(species, par, qc)
    backend.submit_qc.assert_called_once()
    assert state['step'] == reaction.max_step + 1
    worker = ast.parse(Path(reaction.instance_name + '.py').read_text())
    geom = next(node.value for node in worker.body if isinstance(node, ast.Assign)
                and isinstance(node.targets[0], ast.Name) and node.targets[0].id == 'geom')
    np.testing.assert_allclose(ast.literal_eval(geom), latest if use_last else previous)
    kwargs = next(node.value for node in worker.body if isinstance(node, ast.Assign)
                  and isinstance(node.targets[0], ast.Name) and node.targets[0].id == 'kwargs')
    assert ast.literal_eval(kwargs)['addsec'] == ''


def test_equivalent_attachment_is_recognized_in_final_connection(tmp_path, monkeypatch):
    from kinbot.bimol_network import _graph
    from kinbot.reactions.reac_bimol_cycloaddition import product_matches
    species, par, qc = setup_search(tmp_path, monkeypatch)
    reaction = species.reac_obj[0]
    seed = species.bimol_product_searches[0]['seed']
    recipe = reaction.cycloaddition
    alternative = next(item for item in recipe['equivalent_bond_changes']
        if {frozenset(pair) for pair in item['formed_bonds']}
            != {frozenset(pair) for pair in recipe['formed_bonds']})
    graph = _graph(species)
    matcher = nx.algorithms.isomorphism.GraphMatcher(graph, graph,
        node_match=lambda a, b: a == b, edge_match=lambda a, b: a == b)
    mapping = next(mapping for mapping in matcher.isomorphisms_iter()
        if all(mapping[a] == b for a, b in zip(reaction.instance, alternative['instance'])))
    geom = np.empty_like(seed['geom'])
    for first, second in mapping.items():
        geom[second] = seed['geom'][first]
    assert product_matches(species, geom, alternative['formed_bonds'])
    assert bimol.matches_expected_product(species, geom, recipe['formed_bonds'], [],
        product_check=product_matches, alternatives=recipe['equivalent_bond_changes'])
    json.dumps(reaction.get_bimol_search_data())


def test_identical_product_reuses_reverse_search_but_distinct_minimum_does_not(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    state = species.bimol_product_searches[0]
    point = state['point']
    previous = copy.copy(state)
    previous['minimum'] = point
    previous['seed'] = copy.deepcopy(state['seed'])
    assert bimol_scission._duplicate_minimum(state, [previous], point, par) is previous
    # An internal conformational difference cannot be erased by a whole-molecule fit.
    previous['minimum'] = copy.copy(point)
    previous['minimum'].geom = point.geom.copy()
    previous['minimum'].geom[0] += [1., .7, .3]
    assert previous['seed']['metadata']['opening_id'] == state['seed']['metadata']['opening_id']
    assert bimol_scission._duplicate_minimum(state, [previous], point, par) is None


def test_force_converged_cycloadduct_with_imaginary_mode_can_start_reverse_guess(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    assert bimol_scission.advance_product_searches(species, par, qc)
    for state in species.bimol_product_searches:
        qc.db.write(Atoms(species.atom, positions=state['point'].geom), name=state['job'],
            data=dict(status='error', converged=True, frequencies=[-100., 100.]))
    qc.check_qc = Mock(return_value='error')
    carry = Mock(return_value=-1)
    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert carry.called
    assert all(not state['product_minimum_valid'] for state in species.bimol_product_searches)
    assert not getattr(species, 'bimol_associations', [])


def test_bimolecular_ring_opening_summary_uses_the_reactant_pair_energy(tmp_path, monkeypatch):
    from kinbot import postprocess, constants
    from kinbot.species_routing import routing_key
    species, par, qc = setup_search(tmp_path, monkeypatch,
        first='C=C', second='[CH2]', family='r12_cycloaddition')
    reaction = species.reac_obj[0]
    reaction.product_search_template = False
    reaction.pose_search_template = False
    reaction.ts = SimpleNamespace(energy=species.energy + .01, zpe=species.zpe)
    reaction.products = [species.bimol_product_searches[0]['point']]
    reaction.do_vdW = False
    species.reac_ts_done = [-1]
    qc.qc = 'gauss'
    qc.get_qc_energy = Mock(side_effect=AssertionError('Bimolecular output requested a unimolecular MP2 reference.'))
    monkeypatch.setattr(postprocess, 'reject_invalid_pathway', lambda *args: None)
    monkeypatch.setattr(postprocess, 'summary_path_line', lambda *args: None)
    postprocess.create_summary_file(species, qc, par)
    text = Path(f'summary_{routing_key(species)}.out').read_text()
    success = next(line for line in text.splitlines() if line.startswith('SUCCESS'))
    assert float(success.split()[1]) == pytest.approx(.01 * constants.AUtoKCAL, abs=.005)
    assert not qc.get_qc_energy.called


def test_final_irc_keeps_exo_product_reached_from_endo_guess(tmp_path, monkeypatch):
    from kinbot.irc import IRC
    from kinbot.stereo_identity import canonical_identity
    species, par, qc = setup_search(tmp_path, monkeypatch, first='C1=CC=CC1',
        second='O=C1OC(=O)C=C1', family='Diels_alder_addition')
    states = [s for s in species.bimol_product_searches
              if all(species.atom[i] == 'C' for i in s['reaction'].instance)]
    pair = {s['seed']['metadata']['seed']['alignment']: s for s in states}
    rxn = pair['endo']['reaction']
    rxn.expected_cycloadduct = canonical_identity(pair['endo']['point'])
    for name, state in pair.items():
        qc.get_qc_geom = Mock(side_effect=[(0, species.geom), (0, state['point'].geom)])
        result = IRC(rxn, par).irc2stationary_pt()
        assert result.initial_reactant_connected
        assert result.product_matches_expected == (name == 'endo')
        assert canonical_identity(result.product)['id'] == canonical_identity(state['point'])['id']


def test_cycloadduct_uses_complete_lower_minimum_for_its_configuration(tmp_path, monkeypatch):
    from kinbot import constants
    from kinbot.calculation import load_calculation_record
    from kinbot.species_routing import routing_name
    from kinbot.stereo_identity import canonical_identity

    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text('{"barrier_threshold": 100, "high_level": 0}')
    par = Parameters('input.json', show_warnings=False).par
    par.update(bimol=1, conformer_search=0)
    qc = QuantumChemistry(par)
    ring = point('C1=C[C@H](C)[C@H](C)CC1', 1)
    target = routing_name(ring) + '_well'
    size = 3 * ring.natom
    data = dict(status='normal', energy=-10., zpe=.03, charge=0, mult=1,
                frequencies=[120.] * (size - 6), hess=np.eye(size))
    atoms = Atoms(ring.atom, positions=ring.geom)
    qc.db.write(atoms, name=target, data=data)
    load_calculation_record(ring, qc, target)
    reaction = SimpleNamespace(expected_cycloadduct=canonical_identity(ring),
        initial_reactant_connected=True, product_matches_expected=True,
        products=[ring], instance_name='ring_opening')
    searches = SimpleNamespace(bimol_product_searches=[])

    def candidate(job, xyz, **settings):
        qc.db.write(Atoms(ring.atom, positions=xyz), name=job, data=dict(data, **settings))
        searches.bimol_product_searches.append(dict(product_minimum_valid=True,
            job=job, minimum=ring, reaction=SimpleNamespace(cycloaddition={})))

    mirror = atoms.positions * [-1, 1, 1]
    candidate('mirror', mirror, energy=-13.)
    candidate('imaginary', atoms.positions, energy=-12., frequencies=[-450.] + [120.] * (size-7))
    candidate('missing_modes', atoms.positions, energy=-12., frequencies=None)
    candidate('wrong_charge', atoms.positions, energy=-12., charge=1)
    candidate('unconverged', atoms.positions, energy=-12., converged=False)
    candidate('higher_with_zpe', atoms.positions, energy=-10.01, zpe=.2)
    candidate('other_level', atoms.positions, energy=-20.)
    for_job = qc.for_job
    monkeypatch.setattr(qc, 'for_job', lambda name: None if name == 'other_level' else for_job(name))

    def select():
        bimol_scission.select_cycloadduct_well(searches, reaction, ring, qc, par)

    select()
    assert qc.db.count(name=target) == 1

    # Electronic energy alone favors the old pucker. Include ZPE and load all
    # properties of the winning row without modifying either IRC endpoint.
    xyz = atoms.positions.copy()
    xyz[0, 1] += .01
    candidate('lower_ring', xyz, energy=-9.99, zpe=.02, frequencies=[130.] * (size-6),
              hess=2*np.eye(size))
    qc.db.write(atoms, name='ring_opening_IRC_F_prod', data=data)
    reaction.product_matches_expected = False
    select()
    assert qc.db.count(name=target) == 1
    reaction.product_matches_expected = True
    select()
    winner = qc.db.get(name='lower_ring')
    assert qc.db.get(id=ring.source_row_id).data['copied_from_row_id'] == winner.id
    np.testing.assert_array_equal(ring.geom, xyz)
    np.testing.assert_array_equal(ring.hess, winner.data['hess'])
    np.testing.assert_array_equal(ring.freq, winner.data['frequencies'])
    assert (ring.energy, ring.zpe) == (-9.99 * constants.EVtoHARTREE, .02)
    count = qc.db.count(name=target)
    select()
    assert qc.db.count(name=target) == count
    np.testing.assert_array_equal(qc.db.get(name='ring_opening_IRC_F_prod').positions, atoms.positions)


def test_prepared_ring_is_one_l1_conformer_on_restart(tmp_path, monkeypatch):
    from kinbot.conformers import Conformers
    from kinbot.species_routing import routing_name

    monkeypatch.chdir(tmp_path)
    Path('conf').mkdir()
    Path('input.json').write_text('{"barrier_threshold": 100}')
    par = Parameters('input.json', show_warnings=False).par
    par.update(bimol=1, conformer_search=1, multi_conf_tst=1)
    qc = QuantumChemistry(par)
    ring = point('C1=CCCCC1', 1)
    name = routing_name(ring)
    ring.cycloadduct_minimum_job = 'ring_before_opening'
    atoms = Atoms(ring.atom, positions=ring.geom)
    size = ring.natom * 3
    for job, energy in [(name + '_well', -10.), (f'conf/{name}_0000', -11.),
                        (ring.cycloadduct_minimum_job, -12.)]:
        qc.db.write(atoms, name=job, data=dict(status='normal', energy=energy, zpe=.02,
                    frequencies=[150.] * (size - 6), hess=np.eye(size)))
    monkeypatch.setattr(qc.for_level('l1'), 'check_qc', lambda job: 'normal')
    conf = Conformers(ring, par, qc)
    conf.conf = 1
    conf.conf_status = [0]
    for _ in range(2):
        _, _, _, _, geoms, energies, freqs, valid = conf.check_conformers()
        assert conf.selected_job == ring.cycloadduct_minimum_job
        assert len(geoms) == len(energies) == len(freqs) == len(valid) == 2
        assert conf.calculation_records[1]['source_job'] == ring.cycloadduct_minimum_job
        assert conf.conf_status == [0]
        assert qc.db.get(name=name + '_well').data['energy'] == -10.
        assert next(qc.db.select(name=f'conf/{name}_low', sort='-id')).data['nconf'] == 1


def test_changed_ring_pucker_requires_l2_from_the_selected_geometry(tmp_path, monkeypatch):
    from kinbot import geometry
    from kinbot.optimize import Optimize

    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text('{"barrier_threshold": 100}')
    par = Parameters('input.json', show_warnings=False).par
    par.update(bimol=1, high_level=1)
    qc = QuantumChemistry(par)
    ring = point('C1=CCCCC1', 1)
    opt = Optimize(ring, par, qc)
    ring.cycloadduct_minimum_job = 'mapped_ring'
    for index in (-1, 3):
        ordinary = opt.log_name(1, conf=index)
        old = ring.geom.copy()
        qc.db.write(Atoms(ring.atom, positions=geometry.perturb_geometry(old)),
                    name='stereochemistry/' + ordinary)
        assert opt._cycloadduct_l2_job(old, index) == ordinary
        np.testing.assert_equal(opt._cycloadduct_l2_job(old @ np.diag([-1., -1., 1.]) + 3., index), ordinary)
        changed = old.copy()
        changed[4, 2] += .4
        first = opt._cycloadduct_l2_job(changed, index)
        assert first != ordinary and first.endswith('_high')
        assert opt._cycloadduct_l2_job(changed, index) == first
        qc.db.write(Atoms(ring.atom, positions=geometry.perturb_geometry(changed)),
                    name='stereochemistry/' + first)
        source_id = qc.db.write(Atoms(ring.atom, positions=changed), name=first,
                                data=dict(status='normal', energy=-10., zpe=.02))
        qc.publish_result(qc.db.get(id=source_id), ordinary)
        assert opt._cycloadduct_l2_job(changed, index) == ordinary
        assert opt._cycloadduct_l2_job(old, index) not in (ordinary, first)
        reflected = changed * [-1, 1, 1]
        assert opt._cycloadduct_l2_job(reflected, index) not in (ordinary, first)
        opt.restart = 1
        assert opt._cycloadduct_l2_job(changed, index) == ordinary
        opt.restart = 0


def test_incomplete_l2_ring_conformer_uses_its_own_job(tmp_path, monkeypatch):
    from kinbot.conformer_records import ConformerRecord, retain
    from kinbot.optimize import Optimize

    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text('{"barrier_threshold": 100}')
    par = Parameters('input.json', show_warnings=False).par
    par.update(bimol=1, high_level=1, multi_conf_tst=1, conformer_search=0, rotor_scan=0)
    qc = QuantumChemistry(par, profile_backend=True)
    ring = point('C1=CCCCC1', 1)
    opt = Optimize(ring, par, qc)
    ring.conformer_index = [2, 3]
    retain(ring, [ConformerRecord(str(i), i, f'conf/ring_{i:04d}', 'valid',
                                  electronic_energy_hartree=-1., zero_energy_hartree=-.99)
                  for i in (2, 3)], [2, 3])
    # The main L2 well has already passed. A different pucker used a
    # numbered job because the ordinary name belonged to a prior geometry.
    opt.shigh = .5
    extra = opt.log_name(1, conf=3).removesuffix('_high') + '_ring_1_high'
    opt._ring_l2_jobs = {3: extra}
    qc.db.write(Atoms(ring.atom, positions=ring.geom), name=extra,
                data=dict(status='normal', energy=-10., zpe=.1))
    qc.check_qc = Mock(side_effect={opt.log_name(1, conf=2): 'running', extra: 'normal'}.__getitem__)
    opt.do_optimization()
    assert opt.shigh == .5
    assert ring.conformer_index == [2, -999]
    assert ring.conformer_records[2].retained
    assert ring.conformer_records[3].attempted_source_job == extra


def test_legacy_gaussian_ring_opening_failure_is_not_a_zero_energy_point(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    state = dict(scission=SimpleNamespace(scan=1, max_step=3, instance_name='ring'), step=1)
    qc = SimpleNamespace(qc='gauss', use_sella=False, check_qc=lambda name: 'normal',
                         get_qc_energy=lambda name: (0, 0.))
    Path('ring.log').write_text('Error termination\ndone\n')
    assert bimol_scission._reverse_scan_step(state, qc) == -1
