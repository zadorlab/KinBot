import json
from types import SimpleNamespace

import pytest
from ase.data import atomic_numbers, covalent_radii

from kinbot.product_states import InvalidDissociation
from kinbot.parameters import Parameters
from kinbot.reaction_finder import ReactionFinder
from kinbot.stereo_identity import UnsupportedStereochemistry
from tests.test_bimol_addition import point


FAMILY = 'r32_cycloaddition'


def finder(species, tmp_path, **options):
    path = tmp_path / 'input.json'
    path.write_text(json.dumps(dict({'families': [FAMILY], 'barrier_threshold': 100}, **options)))
    return ReactionFinder(species, Parameters(path, show_warnings=False).par, None)


def cuts(reaction):
    a, b, c, e, d = reaction.instance
    return sorted(tuple(sorted(pair)) for pair in ((a, d), (c, e)))


@pytest.mark.parametrize(('smiles', 'expected'), [
    ('C1COOO1', [[(0, 1), (3, 4)], [(0, 4), (1, 2)]]),
    ('C1OOCO1', [[(0, 4), (2, 3)]]),
    ('C1COCN1', [[(0, 1), (3, 4)], [(0, 1), (2, 3)]]),
    ('C1CON=C1', [[(0, 4), (1, 2)]]),
    ('c1nn[nH]c1', [[(0, 1), (3, 4)]]),
    ('O=C1SN=CO1', [[(1, 2), (4, 5)]]),
    ('C1CCCC1', []),
    ('C1CCCCO1', []),
])
def test_ring_openings_use_the_two_scissile_bonds(tmp_path, smiles, expected):
    species = point(smiles, 1)
    search = finder(species, tmp_path)
    search.find_reactions()
    # The symmetry-equivalent opposite cut of the primary ozonide is also valid.
    observed = [cuts(r) for r in species.reac_obj]
    if smiles == 'C1COOO1' and [(0, 1), (2, 3)] in observed:
        observed[observed.index([(0, 1), (2, 3)])] = [(0, 1), (3, 4)]
    assert sorted(observed) == sorted(expected)
    for rxn in species.reac_obj:
        _, _, changes, _ = rxn.get_constraints(0, species.geom)
        distances = {tuple(sorted((i-1, j-1))): r for i, j, r in changes}
        assert sorted(distances) == cuts(rxn)
        for (i, j), r in distances.items():
            assert r == pytest.approx(sum(covalent_radii[atomic_numbers[species.atom[k]]]
                                          for k in (i, j)) + .5)
        assert rxn.get_constraints(1, species.geom)[1:] == ([], [], [])


def test_ordinary_family_selection_and_singlet_scope(tmp_path):
    for charge, mult, options in [(0, 1, {'families': ['all'], 'skip_families': [FAMILY]}),
                                  (1, 2, {}), (0, 3, {})]:
        species = point('C1OOCO1', 1)
        species.charge, species.mult = charge, mult
        finder(species, tmp_path, **options).find_reactions()
        assert FAMILY not in species.reac_type


def test_unsupported_motif_does_not_hide_other_ozonide_opening(tmp_path, monkeypatch):
    species = point('C1COOO1', 1)
    search = finder(species, tmp_path)
    original = search._motif_key

    def supported(motif):
        if motif[1] == 3:
            raise UnsupportedStereochemistry('test unsupported assignment')
        return original(motif)

    monkeypatch.setattr(search, '_motif_key', supported)
    search.find_reactions()
    assert len(species.reac_obj) == 1
    assert species.stereochemical_discovery_rejections


@pytest.mark.parametrize('from_smiles', [False, True])
def test_labelled_ring_does_not_publish_unlabelled_products(tmp_path, from_smiles):
    species = point('C1OOCO1', 1)
    if not from_smiles:
        species.isotopes = [13] + [0] * (species.natom - 1)
    finder(species, tmp_path, smiles='[13CH2]1OOCO1' if from_smiles else '').find_reactions()
    assert not species.reac_obj
    assert any('isotope' in r['reason'] for r in species.stereochemical_discovery_rejections)


@pytest.mark.parametrize(('atoms', 'mult', 'other_mult', 'message'), [
    (['O', 'S'], 1, 1, 'triplet'), (['S', 'S'], 1, 1, 'triplet'),
    (['O', 'O'], 3, 1, 'cannot couple'), (['O', 'O'], 3, 3, None),
    (['C', 'O'], 1, 1, None),
])
def test_actual_fragment_spins(tmp_path, atoms, mult, other_mult, message):
    ring = point('C1OOCO1', 1)
    finder(ring, tmp_path).find_reactions()
    products = [SimpleNamespace(atom=atoms, natom=2, mult=mult),
                SimpleNamespace(atom=['C', 'H', 'H'], natom=3, mult=other_mult)]
    if message:
        with pytest.raises(InvalidDissociation, match=message):
            ring.reac_obj[0].check_fragment_spins(products)
    else:
        ring.reac_obj[0].check_fragment_spins(products)
