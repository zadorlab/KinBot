"""Build disconnected reactants before sampling site-specific encounter poses."""

import copy
import numpy as np
import pytest
from ase import Atoms
from ase.build import molecule
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint


def fragment(atoms, mult):
    point = StationaryPoint('fragment', 0, mult,
        atom=atoms.get_chemical_symbols(), geom=atoms.positions.copy())
    point.characterize()
    return point


def structure(point):
    return [value for atom, xyz in zip(point.atom, point.geom)
            for value in (str(atom), *xyz.tolist())]


def assemble(first, second, mult, **kwargs):
    inputs = [structure(first), structure(second)]
    saved = copy.deepcopy(inputs)
    point = StationaryPoint('reactants', [0, 0], mult, structure=inputs,
                            fragA=first, fragB=second, **kwargs)
    point.characterize()
    assert inputs == saved
    return point


@pytest.mark.parametrize('gap', [.01, 2.5, 4.])
def test_two_atoms_remain_disconnected_even_with_short_search_gap(gap):
    first = fragment(Atoms('H', positions=[[10., 2., -5.]]), 2)
    second = fragment(Atoms('H', positions=[[-4., 7., 1.]]), 2)
    point = assemble(first, second, 1, bimol_extra_distance=gap)
    assert point.natom == 2
    assert not np.any(point.bond01)
    assert routing_name(point)


def test_ordinary_input_geometry_is_unchanged():
    atoms = molecule('CH4')
    atoms.positions += [2.1, -4.7, 3.3]
    original = fragment(atoms, 1)
    point = StationaryPoint('ordinary', 0, 1, structure=structure(original))
    point.characterize()
    np.testing.assert_array_equal(point.geom, atoms.positions)
    np.testing.assert_array_equal(point.bond01, original.bond01)
    assert routing_name(point) == routing_name(original)
