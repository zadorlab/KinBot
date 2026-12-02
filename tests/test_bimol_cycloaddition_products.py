"""Cyclic bond edits, gas-phase dipoles and stereochemical starting structures."""

import copy
from types import SimpleNamespace

import numpy as np
import pytest
from rdkit import Chem

from kinbot.bimol_cycloaddition import (FAMILIES, _forms, _molecule,
    enumerate_adducts, find_cycloadditions, product_geometry_rmsd)
from kinbot.bimol_network import symmetry_rmsd
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import _strings
from tests.test_bimol_addition import pair


def records(first, second, family):
    species = pair(first, second, radical_mult=1)
    par = dict(bimol=1, bimol_families=[family], skip_families=[])
    return species, find_cycloadditions(species, par)


def seeds(species, record):
    diagnostics = {}
    result = enumerate_adducts(SimpleNamespace(species=species, cycloaddition=record),
        [species.fragA.geom], [species.fragB.geom],
        diagnostics=diagnostics)
    return result, diagnostics


@pytest.mark.parametrize('first,second,family,expected_ring', [
    ('C=CC=C', 'C=C', 'Diels_alder_addition', 6),
    ('C=CC=C', 'C#C', 'Diels_alder_addition', 6),
    ('C=CC=C', 'C=O', 'Diels_alder_addition', 6),
    ('C=C', 'C=C', 'r22_cycloaddition', 4),
    ('C=C', 'C=C=O', 'r22_cycloaddition', 4),
    ('C=C', '[CH2]', 'r12_cycloaddition', 3),
    ('C=C', '[O]', 'r12_cycloaddition', 3),
    ('C=C', 'O=[O+][O-]', 'r32_cycloaddition', 5),
    ('C=C', 'C#[N+][O-]', 'r32_cycloaddition', 5),
    ('C=C', 'C=[N+]=[N-]', 'r32_cycloaddition', 5),
    ('C=C', '[CH2-][NH+]=C', 'r32_cycloaddition', 5),
    ('C=C', 'C=[N+]([O-])C', 'r32_cycloaddition', 5),
    ('C=CC=C', 'O=S=O', 'cheletropic_addition', 5),
])
def test_each_recipe_forms_the_requested_ring(first, second, family, expected_ring):
    species, candidates = records(first, second, family)
    assert candidates
    assert len({(item['family'], tuple(item['instance'])) for item in candidates}) == len(candidates)
    for item in candidates:
        assert len(item['instance']) == expected_ring
        assert sum(item['formal_charges']) == species.charge
        molecule = _molecule(species.atom, item['bond'], item['formal_charges'])
        assert any(len(ring) == expected_ring for ring in molecule.GetRingInfo().AtomRings())
        formed = (item['bond'] > 0) & ~(item['reactant_bond'] > 0)
        assert np.count_nonzero(formed) == 4
        assert item['site_degeneracy'] == len(item['site_tuples'])


def test_alkyne_dienophile_retains_second_ring_double_bond():
    species, candidates = records('C=CC=C', 'C#C', 'Diels_alder_addition')
    assert len(candidates) == 1
    item = candidates[0]
    ring = item['instance']
    assert sum(item['bond'][ring[i], ring[(i + 1) % 6]] for i in range(6)) == 8
    assert item['bond'][ring[0], ring[1]] == 2
    assert item['bond'][ring[3], ring[4]] == 2


def test_whole_motif_symmetry_removes_equivalent_regio_attachments():
    _, symmetric = records('C=CC=C', 'C=C', 'Diels_alder_addition')
    _, unsymmetric = records('C=CC=CC', 'C=CC=O', 'Diels_alder_addition')
    assert len(symmetric) == 1
    assert len(unsymmetric) > 1
    assert len(symmetric[0]['site_tuples']) > 1


@pytest.mark.parametrize('first,second,family', [
    ('C=CC=C', 'C=C', 'Diels_alder_addition'),
    ('C=C', 'C=C', 'r22_cycloaddition'),
    ('C=C', '[CH2]', 'r12_cycloaddition'),
    ('C=C', 'O=[O+][O-]', 'r32_cycloaddition'),
    ('C=C', 'C#[N+][O-]', 'r32_cycloaddition'),
    ('C=CC=C', 'O=S=O', 'cheletropic_addition'),
])
def test_product_seeds_have_finite_geometries_and_expected_connectivity(first, second, family):
    species, candidates = records(first, second, family)
    result, diagnostics = seeds(species, candidates[0])
    assert result, diagnostics
    assert len({tuple(item['metadata']['product_smiles']) for item in result}) == len(result)
    for item in result:
        assert np.isfinite(item['geom']).all()
        assert item['reverse_family'] == family
        assert item['metadata']['opening_id']
    assert diagnostics['complete']


def test_linear_ketene_preparation_produces_both_four_membered_products():
    species = pair('C=C=O', 'C=C', radical_mult=1)
    species.fragA.geom = np.array([[-1.3, 0., 0.], [0., 0., 0.], [1.16, 0., 0.],
                                  [-1.85, .93, 0.], [-1.85, -.93, 0.]])
    species.geom = np.vstack((species.fragA.geom, species.fragB.geom+[12., 0., 0.]))
    species.characterize()
    recipes = find_cycloadditions(species,
        dict(bimol=1, bimol_families=['r22_cycloaddition'], skip_families=[]))
    assert len(recipes) == 2
    for recipe in recipes:
        result, diagnostics = seeds(species, recipe)
        assert result, diagnostics
        product = _molecule(species.atom, result[0]['bond'], result[0]['formal_charges'])
        assert any(len(ring) == 4 for ring in product.GetRingInfo().AtomRings())


def test_conformations_of_one_product_do_not_create_multiple_initial_searches():
    species, candidates = records('C=CC=C', 'C=CC=O', 'Diels_alder_addition')
    result, diagnostics = seeds(species, candidates[0])
    assert result, diagnostics
    identities = [tuple(item['metadata']['product_smiles']) for item in result]
    assert len(identities) == len(set(identities))


def test_cis_and_trans_dienophiles_produce_different_relative_stereochemistry():
    products = []
    for alkene in ('C/C=C\\C', 'C/C=C/C'):
        species, candidates = records('C=CC=C', alkene, 'Diels_alder_addition')
        result, diagnostics = seeds(species, candidates[0])
        assert result, diagnostics
        products.append({tuple(item['metadata']['product_smiles']) for item in result})
    assert products[0].isdisjoint(products[1])


def test_existing_chiral_centre_preserves_two_diastereomeric_approaches():
    species, candidates = records('C=CC=C', 'C=C[C@H](O)C', 'Diels_alder_addition')
    result, diagnostics = seeds(species, candidates[0])
    assert result, diagnostics
    assert len({tuple(item['metadata']['product_smiles']) for item in result}) > 1
    assert not any('spectator' in item['reason'] for item in diagnostics['rejected_seeds'])


def test_ozone_and_nitrile_oxide_lewis_normalization_does_not_modify_reactants():
    for dipole in ('O=[O+][O-]', 'C#[N+][O-]', 'C=[N+]=[N-]'):
        species = pair('C=C', dipole, radical_mult=1)
        original = [matrix.copy() for matrix in species.fragB.bonds]
        result = find_cycloadditions(species, dict(bimol=1, bimol_families=['r32_cycloaddition']))
        assert result
        assert all(np.array_equal(before, after) for before, after in zip(original, species.fragB.bonds))
        assert all(sum(item['formal_charges']) == 0 for item in result)


def test_family_settings_and_unimolecular_scope():
    species = pair('C=CC=C', 'C=C', radical_mult=1)
    assert not find_cycloadditions(species, dict(bimol=0, bimol_families=['all']))
    assert not find_cycloadditions(species, dict(bimol=1, bimol_families=['abstraction']))
    assert not find_cycloadditions(species, dict(bimol=1, bimol_families=['all'], skip_families=list(FAMILIES)))


def test_equivalent_cyclohexene_conformations_supply_one_initial_product():
    species, candidates = records('C=CC=C', 'C=C', 'Diels_alder_addition')
    result, diagnostics = seeds(species, candidates[0])
    assert len(result) == 1
    assert diagnostics['duplicate_seeds'] == 3
    assert diagnostics['complete']


def test_product_comparison_does_not_exchange_deuterium_and_hydrogen():
    species, candidates = records('C=C', 'C=C', 'r22_cycloaddition')
    result, diagnostics = seeds(species, candidates[0])
    assert result, diagnostics
    first = StationaryPoint('product', 0, 1, atom=species.atom, geom=result[0]['geom'])
    first.characterize()
    hydrogens = next([j for j in np.flatnonzero(first.bond01[i]) if first.atom[j] == 'H']
                     for i in range(first.natom) if first.atom[i] == 'C')
    assert len(hydrogens) == 2
    first.isotopes = [0] * first.natom
    first.isotopes[hydrogens[0]] = 2
    second = copy.copy(first)
    second.geom = first.geom.copy()
    second.geom[hydrogens] = second.geom[hydrogens[::-1]]
    assert _strings(first, first.geom) == _strings(second, second.geom)
    assert symmetry_rmsd(first, second, allow_reflection=False) > .1
    unlabelled = [copy.copy(point) for point in (first, second)]
    for point in unlabelled:
        point.isotopes = [0] * point.natom
    assert symmetry_rmsd(*unlabelled, allow_reflection=False) < .01
    assert product_geometry_rmsd(first, second, candidates[0]['formed_bonds']) > .1
    assert product_geometry_rmsd(first, second) > .1


def test_joint_site_counting_uses_distinct_bond_pairs():
    from kinbot.counting_contract import site_counting
    species, candidates = records('C=CC=C', 'C=C', 'Diels_alder_addition')
    record = candidates[0]
    assert record['site_degeneracy'] == 2
    counted = site_counting(record['site_degeneracy'], record['site_members'],
        record['site_relations'], record['stereopath_id'], site_tuples=record['site_tuples'])
    assert counted['unlabelled_model_conversion']['additional_site_multiplier'] == 1.
    assert record['metadata']['site_tuples'] == record['site_tuples']


def test_triplet_carbene_is_not_a_singlet_lone_pair_recipe():
    species = pair('C=C', '[CH2]', radical_mult=3)
    assert not find_cycloadditions(species, dict(bimol=1, bimol_families=['r12_cycloaddition']))


def test_isotope_labels_survive_product_and_symmetry_comparisons():
    species = pair('C=CC=C', 'C=C', radical_mult=1)
    species.fragB.isotopes = [13] + [0] * (species.fragB.natom - 1)
    candidates = find_cycloadditions(species, dict(bimol=1, bimol_families=['Diels_alder_addition']))
    assert candidates
    result, diagnostics = seeds(species, candidates[0])
    assert result, diagnostics
    assert all(any('13C' in text for text in item['metadata']['product_smiles']) for item in result)


def test_cyclopentadiene_maleic_anhydride_retains_endo_and_exo_products():
    species, candidates = records('C1=CC=CC1', 'O=C1OC(=O)C=C1', 'Diels_alder_addition')
    candidate = next(item for item in candidates if all(species.atom[atom] == 'C'
                    for path in item['paths'] for atom in path))
    result, diagnostics = seeds(species, candidate)
    assert len(result) == 2, diagnostics
    assert len({tuple(item['metadata']['product_smiles']) for item in result}) == 2
    assert {item['metadata']['seed']['alignment'] for item in result} == {'endo', 'exo'}


def test_explicit_aromatic_heterodiene_can_use_its_valid_lewis_structure():
    species = pair('c1nncnn1', 'C=C', radical_mult=1)
    species.fragA.smiles = 'c1nncnn1'
    result = find_cycloadditions(species, dict(bimol=1, bimol_families=['Diels_alder_addition']))
    assert result


def test_approach_branches_receive_turns_before_extra_conformers():
    species, candidates = records('C=CC=C', 'C=CC=O', 'Diels_alder_addition')
    diagnostics = {}
    result = enumerate_adducts(SimpleNamespace(species=species, cycloaddition=candidates[0]),
        [species.fragA.geom] * 8, [species.fragB.geom],
        diagnostics=diagnostics)
    assert result
    assert len(diagnostics['approaches_tried']) == diagnostics['approach_branches'] == 4


@pytest.mark.parametrize('partner', ['C=C', 'C=O'])
def test_singlet_carbonyl_oxide_forms_five_membered_products(partner):
    species, candidates = records(partner, 'C=[O+][O-]', 'r32_cycloaddition')
    assert candidates
    assert all(len(item['instance']) == 5 for item in candidates)
    for item in candidates:
        molecule = _molecule(species.atom, item['bond'], item['formal_charges'])
        assert sum(item['formal_charges']) == 0
        assert any(len(ring) == 5 for ring in molecule.GetRingInfo().AtomRings())
    if partner == 'C=O':
        ring = candidates[0]['instance']
        assert sum(species.atom[atom] == 'O' for atom in ring) == 3


@pytest.mark.parametrize('peroxide,multiplicity', [('CO[O]', 2), ('COO', 1)])
def test_carbonyl_oxide_normalization_excludes_peroxyl_and_hydroperoxide(peroxide, multiplicity):
    species = pair('C=C', peroxide, radical_mult=multiplicity)
    before = [matrix.copy() for matrix in species.fragB.bonds]
    assert not find_cycloadditions(species, dict(bimol=1, bimol_families=['r32_cycloaddition']))
    assert all(np.array_equal(first, second) for first, second in zip(before, species.fragB.bonds))


def test_carbonyl_oxide_normalization_preserves_original_graph():
    species = pair('C=C', 'C=[O+][O-]', radical_mult=1)
    original = [matrix.copy() for matrix in species.fragB.bonds]
    charge_forms = list(_forms(species.fragB))
    assert any(1 in charges and -1 in charges for _, charges in charge_forms)
    assert all(np.array_equal(before, after) for before, after in zip(original, species.fragB.bonds))
