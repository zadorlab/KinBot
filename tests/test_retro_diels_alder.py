"""The opening guess must fold the selected cyclic product without changing its identity."""
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot.molecular_symmetry import proper_rmsd
from kinbot.reactions import reac_Diels_alder_addition as da
from kinbot.stereo_identity import _molecules, _strings


def reaction(smiles, ring):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(molecule, randomSeed=49871) == 0
    assert AllChem.MMFFOptimizeMolecule(molecule, maxIters=1000) == 0
    species = SimpleNamespace(atom=np.array([a.GetSymbol() for a in molecule.GetAtoms()]),
                              bonds=[Chem.GetAdjacencyMatrix(molecule, useBO=True).astype(int)],
                              charge=0, mult=1, linear=[], geom=molecule.GetConformer().GetPositions())
    return da.DielsAlder(species, None, {}, ring, 'ring_opening')


@pytest.mark.parametrize('smiles,ring', [
    ('C1=CCCCC1', range(6)),
    ('C1=CC[C@H](C)[C@@H](C)C1', [0, 1, 2, 3, 5, 7]),
    ('C1=CC[C@H](C)[C@H](C)C1', [0, 1, 2, 3, 5, 7]),
])
def test_opening_folds_same_product_once(smiles, ring):
    rxn = reaction(smiles, ring)
    original = rxn.species.geom.copy()
    folded = rxn.prepare_opening(original)
    assert proper_rmsd(original, folded) > .1
    before, after = [_molecules(rxn.species, geom)[0] for geom in (original, folded)]
    assert da._is_boat(after, tuple(ring))
    assert da._configuration(before) == da._configuration(after)
    np.testing.assert_array_equal(rxn.species.geom, original)
    with patch.object(da, '_fold', side_effect=AssertionError('already a boat')):
        assert rxn.prepare_opening(folded) is folded


@pytest.mark.parametrize('smiles,ring', [
    ('C1=CCC=CC1', range(6)),       # acetylene adduct
    ('C1=CC2CCC1C2', range(6)),     # norbornene
    ('C1=CCCCC12CCC2', range(6)),   # spiro ring
    ('C1=CC2CCCC2CC1', [0, 1, 2, 6, 7, 8]),  # fused ring
    ('C1=CCCOC1', range(6)),
    ('C1=CCCC1', range(5)),
])
def test_other_rings_keep_original_opening(smiles, ring):
    rxn = reaction(smiles, ring)
    with patch.object(da, '_fold', side_effect=AssertionError('ineligible ring')):
        assert rxn.prepare_opening(rxn.species.geom) is rxn.species.geom


def test_preserves_mapped_centres_even_for_meso_ring():
    rxn = reaction('C1=CC[C@H](C)[C@H](C)C1', [0, 1, 2, 3, 5, 7])
    folded = rxn.prepare_opening(rxn.species.geom)
    inverted = folded * [-1, 1, 1]
    assert _strings(rxn.species, inverted) == _strings(rxn.species, folded)
    with patch.object(da, '_fold', return_value=inverted):
        assert rxn.prepare_opening(rxn.species.geom) is rxn.species.geom


def test_lost_h_bond_or_unavailable_force_field_uses_original_geometry():
    rxn = reaction('C1=CCCCC1', range(6))
    folded = rxn.prepare_opening(rxn.species.geom)
    folded[-1] += 10.
    with patch.object(da, '_fold', return_value=folded):
        assert rxn.prepare_opening(rxn.species.geom) is rxn.species.geom
    with patch.object(AllChem, 'MMFFGetMoleculeProperties', return_value=None):
        assert rxn.prepare_opening(rxn.species.geom) is rxn.species.geom


def test_only_initial_opening_of_a_validated_ring_receives_the_fold():
    from kinbot.reac_family import prepare_constraints
    from kinbot.stationary_pt import StationaryPoint

    example = reaction('C1=CCCCC1', range(6)).species
    point = StationaryPoint('cyclohexene', 0, 1, atom=example.atom, geom=example.geom.copy())
    point.characterize()
    rxn = da.DielsAlder(point, None, {}, range(6), 'ring_opening')
    original = point.geom.copy()
    _, opened, fixed, _, _ = prepare_constraints(rxn, 0, original)
    for i, j in [(2, 3), (4, 5)]:
        assert np.linalg.norm(opened[i] - opened[j]) == pytest.approx(2., abs=.02)
        assert [i + 1, j + 1] in fixed
    plane = opened[[0, 1, 3, 4]]
    heights = (opened[[2, 5]] - plane.mean(0)) @ np.linalg.svd(plane - plane.mean(0))[2][-1]
    assert heights.prod() > 0.
    np.testing.assert_array_equal(original, point.geom)
    with patch.object(rxn, 'prepare_opening', side_effect=AssertionError('unexpected preparation')):
        assert prepare_constraints(rxn, 1, opened)[1] is opened
        rxn.product_minimum_valid = False
        prepare_constraints(rxn, 0, original)
