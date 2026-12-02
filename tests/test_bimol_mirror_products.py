"""Mirror-related TSs must agree with the same reflection of both endpoints.

The characterized molecules and reflected coordinates test network assignment.
Their assigned energies and frequencies do not represent computed barriers.
"""
import copy
from types import SimpleNamespace as NS

import pytest

from kinbot import constants
from kinbot.bimol_mess import BimolecularMESS
from kinbot.bimol_network import BimolecularNetwork, symmetry_rmsd
from kinbot.reaction_path import set_endpoint_populations
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import canonical_identity
from tests.test_bimol_addition import pair, point
from tests.test_bimol_addition_mess import analytic_data
from tests.test_bimol_mess import parameters


def reflected(species):
    result = StationaryPoint(species.name + '_mirror', species.charge, species.mult,
        atom=list(species.atom), geom=species.geom * [-1., 1., 1.])
    result.characterize()
    return result


def reaction(entrance, product, name):
    # Product coordinates supply deterministic chiral geometries for network
    # assignment; they have not undergone saddle optimization.
    ts = copy.deepcopy(product)
    ts.name, ts.wellorts = name, 1
    ts.optical_reference = canonical_identity(entrance)
    ts.stereopath_id, ts.stereopath_metadata = 'ordinary', {'id': 'ordinary'}
    set_endpoint_populations(ts, [entrance], [product])
    analytic_data(ts, -1.99, saddle=True)
    return NS(instance_name=name, family_name='R_Addition_MultipleBond',
        instance=[0, 1], stereopath_id='one-attachment', ts=ts,
        site_degeneracy=1, site_members={'radical': [0], 'attacked_atom': [1]},
        site_relations={'radical': 'singleton', 'attacked_atom': 'singleton'},
        site_tuples=[{'radical': 0, 'attacked_atom': 1}], allow_reflection=True,
        product_matches_expected=True, prod_opt=[NS(species=product)],
        do_reac_vdW=False, do_vdW=False)


def completed_network(*, reflected_ts=True):
    entrance = pair('C1=CCC1', '[CH3]')
    analytic_data(entrance.fragA, -1.)
    analytic_data(entrance.fragB, -1.)
    entrance.energy, entrance.zpe = -2., 0.
    product = point('C[C@H]1[CH]CC1', 2)
    mirror = reflected(product)
    analytic_data(product, -2.1)
    analytic_data(mirror, -2.1)
    first = reaction(entrance, product, 'addition_face_0')
    second = reaction(entrance, mirror, 'addition_face_1')
    if not reflected_ts:
        # Identical calculated TS coordinates with opposite product assignments
        # are contradictory evidence, rather than a second mirror channel.
        second.ts = copy.deepcopy(first.ts)
    entrance.reac_obj, entrance.reac_ts_done = [first, second], [-1, -1]
    par = dict(bimol_energy_tolerance=.25, bimol_ts_rmsd=.1,
               bimol_basin_rmsd=.1, multi_conf_tst=0, rotor_scan=0,
               optical_population='specified')
    return BimolecularNetwork(entrance, par)


def test_reflected_ts_and_products_survive_full_network_and_mess(tmp_path):
    network = completed_network()
    first, second = network.transitions
    assert symmetry_rmsd(first['species'], second['species'],
                         allow_reflection=False) > network.par['bimol_ts_rmsd']
    records = network.as_dict()
    assert len(records['transitions']) == 2
    assert all(not transition['endpoint_conflicts'] for transition in records['transitions'])
    assert len(records['rate_models']['pathways']) == 2
    assert not records['rate_models']['warnings']
    paths = records['rate_models']['pathways']
    assert paths[0]['product'] != paths[1]['product']
    assert all(path['site_counting']['unlabelled_model_conversion']
               ['additional_site_multiplier'] == 1. for path in paths)
    writer = BimolecularMESS(parameters(tmp_path), records)
    assert len(writer.models['pathways']) == 2
    assert all(writer.members(path['stationary_point'])[0]
               ['remaining_optical_weight'] == 1. for path in writer.models['pathways'])


def test_proper_match_with_conflicting_products_still_blocks_rates():
    network = completed_network(reflected_ts=False)
    records = network.as_dict()
    assert len(records['transitions']) == 2
    assert all(transition['endpoint_conflicts'] for transition in records['transitions'])
    assert not records['rate_models']['pathways']


def test_reflected_channels_do_not_hide_conflicting_ts_energies():
    network = completed_network()
    network.species.reac_obj[1].ts.energy += .5 / constants.AUtoKCAL
    records = BimolecularNetwork(network.species, network.par).as_dict()
    assert all(transition['energy_conflicts'] for transition in records['transitions'])
    assert not records['rate_models']['pathways']


@pytest.mark.parametrize('reflect_entrance', [False, True])
def test_global_reflection_must_match_both_endpoint_configurations(reflect_entrance):
    # Chiral alkene + CH3 addition preserves an existing configured centre and
    # creates another. Flipping only the product is not their global mirror.
    entrance = pair('C[C@H](O)C=C', '[CH3]')
    mirror_entrance = reflected(entrance)
    product = point('C[C@H](O)[C@H](C)[CH2]', 2)
    mirror_product = reflected(product)
    first = reaction(entrance, product, 'first')
    second = reaction(mirror_entrance, mirror_product, 'second')
    first.rc_basin_id, first.pc_basin_id = 'reactants', 'product'
    second.rc_basin_id, second.pc_basin_id = 'other_reactants', 'mirror_product'
    first.reactant_asymptote_id, first.product_asymptote_id = 'reactants', 'product'
    second.reactant_asymptote_id = 'other_reactants'
    second.product_asymptote_id = 'mirror_product'
    network = object.__new__(BimolecularNetwork)
    network.reference = 0.
    network.transitions = []
    network.par = dict(bimol_energy_tolerance=.25, bimol_ts_rmsd=.1)
    other_fragments = [reflected(entrance.fragA), reflected(entrance.fragB)]
    network.nodes = {
        'reactants': dict(kind='bimolecular', fragment_species=[entrance.fragA, entrance.fragB]),
        'other_reactants': dict(kind='bimolecular', fragment_species=(other_fragments
            if reflect_entrance else [entrance.fragA, entrance.fragB])),
        'product': dict(kind='well', species=product),
        'mirror_product': dict(kind='well', species=mirror_product),
    }
    assert network._reflected_endpoints_match(first, second) == reflect_entrance
    network._cluster_transitions([first, second])
    assert len(network.transitions) == 2
    assert all(bool(transition['endpoint_conflicts']) != reflect_entrance
               for transition in network.transitions)


@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('invalid_lower', [False, True])
def test_mirror_additions_use_lowest_valid_complete_saddle(tmp_path, reverse, invalid_lower):
    saved = completed_network().as_dict()
    paths = saved['rate_models']['pathways']
    assert len(paths) == 2
    lower, higher = [p['stationary_point'] for p in paths]
    lower['zpe'] -= .002
    if invalid_lower:
        lower['thermochemistry']['thermochemical_frequencies_cm-1'] = []
    if reverse:
        paths.reverse()
    writer = BimolecularMESS(parameters(tmp_path), saved)
    selected = [p['stationary_point'] for p in writer.models['pathways']]
    expected = higher if invalid_lower else lower
    assert all(p['zpe'] == expected['zpe'] and p['thermochemistry'] == expected['thermochemistry']
               for p in selected)
    assert sum(bool(p.get('reflected_model')) for p in selected) == 1
    assert lower['zpe'] != higher['zpe']
