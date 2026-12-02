"""Product geometry construction before any reverse-addition QC work."""

import numpy as np
import pytest

from kinbot import bimol_adducts
from kinbot.bimol_adducts import enumerate_adducts
from kinbot.geometry import calc_angle, calc_dihedral
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import _molecules
from tests.test_bimol_addition import enumerate_sites, pair


@pytest.mark.parametrize('substrate,radical', [
    ('C=C', '[H]'), ('C=CC', '[OH]'), ('C#C', '[CH3]'),
    ('C#CC', '[OH]'), ('C=C=C', '[OH]'), ('C=C=CC', '[OH]'),
    ('C=C=C=C', '[OH]'), ('C=CC=C', '[OH]'),
    ('C1=CCC1', '[OH]'), ('C1=CCCC1', '[OH]'),
    ('C=O', '[CH3]'), ('C=N', '[OH]'), ('C#N', '[OH]'),
])
def test_products_have_addition_connectivity_and_reverse_scission_order(substrate, radical):
    species = pair(substrate, radical)
    enumerate_sites(species)
    original = species.geom.copy()
    for reaction in species.reac_obj:
        diagnostics = {}
        records = enumerate_adducts(reaction, [species.fragA.geom],
            [species.fragB.geom], diagnostics=diagnostics)
        assert records
        assert diagnostics['retained'] == len(records)
        for record in records:
            partner, attacked, incoming = record['instance']
            assert [incoming, attacked] == reaction.instance
            expected = record['bond']
            assert expected[incoming, attacked] == 1
            assert expected[partner, attacked] >= 1
            # The beta-scission instance starts at the remaining radical,
            # crosses the former pi bond, and ends at the leaving radical.
            before_order = max(matrix[partner, attacked] for matrix in species.bonds)
            assert expected[partner, attacked] == before_order - 1
            product = StationaryPoint('check', species.charge, species.mult,
                atom=species.atom, geom=record['geom'])
            product.characterize()
            assert np.array_equal(product.bond01, expected > 0)
            assert product.mult == species.mult and product.charge == species.charge
            assert list(product.atom) == list(species.atom)
            assert record['metadata']['face'] == reaction.addition_face
    assert np.array_equal(species.geom, original)


def test_chiral_butenol_faces_create_two_diastereomers_and_keep_existing_centre():
    species = pair('C=C[C@H](O)C', '[OH]')
    enumerate_sites(species)
    internal = [reaction for reaction in species.reac_obj if reaction.instance[1] == 1]
    assert len(internal) == 2
    original_tag = _molecules(species.fragA, species.fragA.geom)[0].GetAtomWithIdx(2).GetChiralTag()
    new_tags = []
    for reaction in internal:
        records = enumerate_adducts(reaction, [species.fragA.geom], [species.fragB.geom])
        assert records
        tags = set()
        for record in records:
            product = StationaryPoint('product', species.charge, species.mult,
                atom=species.atom, geom=record['geom'])
            product.characterize()
            molecule = _molecules(product, product.geom)[0]
            assert molecule.GetAtomWithIdx(2).GetChiralTag() == original_tag
            tags.add(molecule.GetAtomWithIdx(1).GetChiralTag())
        assert len(tags) == 1
        new_tags.append(tags)
    assert new_tags[0].isdisjoint(new_tags[1])


def test_propyne_terminal_addition_retains_both_vinyl_radical_arrangements():
    species = pair('C#CC', '[OH]')
    enumerate_sites(species)
    for reaction in species.reac_obj:
        if reaction.instance[1] != 0:
            continue
        records = enumerate_adducts(reaction, [species.fragA.geom], [species.fragB.geom])
        # RDKit does not give the two-coordinate radical an E/Z tag. Its
        # opposite arrangements must therefore survive geometric comparison.
        cosines = [np.cos(np.deg2rad(calc_dihedral(record['geom'][species.fragA.natom],
            record['geom'][0], record['geom'][1], record['geom'][2])[0])) for record in records]
        assert min(cosines) < -.95 and max(cosines) > .95


def test_allene_central_adduct_keeps_both_reverse_scission_motifs():
    species = pair('C=C=C', '[OH]')
    enumerate_sites(species)
    for reaction in species.reac_obj:
        if reaction.instance[1] != 1:
            continue
        records = enumerate_adducts(reaction, [species.fragA.geom], [species.fragB.geom])
        assert {record['instance'][0] for record in records} == {0, 2}


def test_reversed_fragment_order_preserves_atom_indices():
    original = pair('C=C', '[OH]')
    a, b = original.fragB, original.fragA
    species = StationaryPoint('reversed', 0, 2,
        atom=list(a.atom) + list(b.atom),
        geom=np.vstack((a.geom, b.geom + [10., 0., 0.])), fragA=a, fragB=b)
    species.characterize()
    enumerate_sites(species)
    for reaction in species.reac_obj:
        records = enumerate_adducts(reaction, [a.geom], [b.geom])
        assert records
        for record in records:
            assert record['instance'][2] < a.natom
            assert record['instance'][1] >= a.natom


def test_h_atom_orientations_do_not_create_duplicate_ethyl_products():
    species = pair('C=C', '[H]')
    enumerate_sites(species)
    for reaction in species.reac_obj:
        diagnostics = {}
        records = enumerate_adducts(reaction, [species.fragA.geom], [species.fragB.geom],
                                    diagnostics=diagnostics)
        assert len(records) == 1
        assert diagnostics['duplicate_seeds'] > 0
        assert diagnostics['complete']


def test_duplicate_reactant_conformers_do_not_add_product_conformers():
    species = pair('C=CC', '[OH]')
    enumerate_sites(species)
    reaction = species.reac_obj[0]
    geometries = [species.fragA.geom, species.fragA.geom.copy() + [2., 0., 0.]]
    diagnostics = {}
    first = enumerate_adducts(reaction, geometries, [species.fragB.geom], diagnostics=diagnostics)
    second = enumerate_adducts(reaction, geometries, [species.fragB.geom])
    assert len(first) == len(second) == 1
    assert diagnostics['complete']
    for left, right in zip(first, second):
        assert left['metadata'] == right['metadata']
        assert np.allclose(left['geom'], right['geom'])
    # Translation of one isolated conformer must not consume a second QC
    # product slot; its duplicate is removed before the next orientation.
    assert diagnostics['duplicate_seeds'] >= 1


def test_charged_reactants_without_atom_charge_locations_are_not_forbidden():
    species = pair('C=C', '[OH]')
    species.charge = 1
    species.mult = 1
    enumerate_sites(species)
    records = enumerate_adducts(species.reac_obj[0], [species.fragA.geom],
                                [species.fragB.geom])
    assert records and records[0]['metadata']['force_field'] == 'UFF (bond-graph geometry only)'
    assert np.isfinite(records[0]['geom']).all()


def test_one_failed_seed_does_not_discard_the_other_orientations(monkeypatch):
    species = pair('C=C', '[OH]')
    enumerate_sites(species)
    ordinary = bimol_adducts._relax_seed
    attempts = []

    def relax(*args):
        attempts.append(1)
        if len(attempts) == 1:
            raise ValueError('Unusable first seed')
        return ordinary(*args)

    monkeypatch.setattr(bimol_adducts, '_relax_seed', relax)
    diagnostics = {}
    records = enumerate_adducts(species.reac_obj[0], [species.fragA.geom],
        [species.fragB.geom], diagnostics=diagnostics)
    assert records
    assert diagnostics['rejected_seeds'][0]['reason'] == 'Unusable first seed'
    assert diagnostics['attempted_seeds'] > 1
    assert diagnostics['complete']


@pytest.mark.parametrize('radical', ['[CH3]', '[OH]'])
def test_internal_propyne_products_have_a_bent_vinyl_centre(radical):
    species = pair('C#CC', radical)
    enumerate_sites(species)
    internal = [reaction for reaction in species.reac_obj if reaction.instance[1] == 1]
    assert len(internal) == 2
    parent = species.geom.copy()
    for reaction in internal:
        seeds = enumerate_adducts(reaction, [species.fragA.geom],
                                 [species.fragB.geom])
        assert seeds
        assert len({tuple(seed['metadata']['product_smiles']) for seed in seeds}) == len(seeds)
        first = seeds[0]
        centre = first['instance'][0]
        neighbors = np.flatnonzero(first['bond'][centre])
        assert len(neighbors) == 2
        angle = np.degrees(calc_angle(first['geom'][neighbors[0]],
                                    first['geom'][centre], first['geom'][neighbors[1]]))
        assert 140. < angle < 175., angle
        point = StationaryPoint('addition seed', species.charge, species.mult,
                                atom=species.atom, geom=first['geom'])
        point.characterize()
        assert np.array_equal(point.bond01, first['bond'] > 0)
        repeated = enumerate_adducts(reaction, [species.fragA.geom],
                                    [species.fragB.geom])
        np.testing.assert_allclose(repeated[0]['geom'], first['geom'], atol=1.e-10)
    np.testing.assert_array_equal(species.geom, parent)


def test_bending_a_new_vinyl_centre_preserves_a_remote_fixed_stereocentre():
    species = pair('C#CC[C@H](O)C', '[OH]')
    enumerate_sites(species)
    original = _molecules(species.fragA, species.fragA.geom)[0].GetAtomWithIdx(3).GetChiralTag()
    assert int(original) != 0
    for reaction in species.reac_obj:
        if reaction.instance[1] != 1:
            continue
        seeds = enumerate_adducts(reaction, [species.fragA.geom],
                                 [species.fragB.geom])
        assert seeds
        point = StationaryPoint('chiral addition seed', species.charge, species.mult,
                                atom=species.atom, geom=seeds[0]['geom'])
        point.characterize()
        assert _molecules(point, point.geom)[0].GetAtomWithIdx(3).GetChiralTag() == original
