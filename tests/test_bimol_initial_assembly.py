"""Build disconnected reactants before sampling site-specific encounter poses."""
import copy
from collections import Counter
import json

import numpy as np
import pytest
from ase import Atoms
from ase.build import molecule
from ase.data import atomic_numbers, covalent_radii

from kinbot import bimol, geometry, kb
from kinbot.parameters import Parameters
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.reactions.reac_abstraction import generate_encounters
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


@pytest.mark.parametrize('symbol,mult', [('O', 1), ('O', 3), ('Cl', 2), ('H', 2)])
@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('gap', [1., bimol.DEFAULTS['encounter_extra_distance'], 4.])
def test_methane_atom_startup_preserves_fragments_and_search_poses(
        tmp_path, symbol, mult, reverse, gap):
    methane = fragment(molecule('CH4'), 1)
    atom = fragment(Atoms(symbol, positions=[[0., 0., 0.]]), mult)
    first, second = (atom, methane) if reverse else (methane, atom)
    point = assemble(first, second, mult, bimol_extra_distance=gap)
    size = first.natom
    np.testing.assert_array_equal(point.atom, list(first.atom)+list(second.atom))
    np.testing.assert_array_equal(point.bond01[:size, :size], first.bond01)
    np.testing.assert_array_equal(point.bond01[size:, size:], second.bond01)
    assert not np.any(point.bond01[:size, size:])
    assert routing_name(point)
    radii = covalent_radii[[atomic_numbers[atom] for atom in point.atom]]
    clearance = point.dist[:size, size:] - radii[:size, None] - radii[None, size:]
    assert np.min(clearance) >= gap-1.e-10
    np.testing.assert_allclose(point.dist[:size, :size], first.dist, atol=1.e-14)
    np.testing.assert_allclose(point.dist[size:, size:], second.dist, atol=1.e-14)

    # Reaching reaction-site enumeration after normal input construction is
    # the missing link in the methane O/Cl startup regression.
    input_file = tmp_path/'input.json'
    input_file.write_text(json.dumps(dict(barrier_threshold=100., bimol=1,
        structure=[structure(first), structure(second)],
        bimol_families=['abstraction'], mult=[first.mult, second.mult, mult],
        charge=[0, 0], bimol_search_kwargs={'encounter_extra_distance': gap})))
    par = Parameters(input_file, show_warnings=False).par
    ReactionFinderBimol(point, par, None).find_reactions()
    assert len(point.reac_obj) == 1
    settings = bimol.validate_search_kwargs(par['bimol_search_kwargs'])
    reaction = point.reac_obj[0]
    abstractor, hydrogen, donor = reaction.instance
    encounters = list(generate_encounters(point, first.geom, second.geom,
                                          reaction.instance, settings))
    assert len(encounters) == 13
    tilts = []
    for atoms, data in encounters:
        assert atoms.get_distance(abstractor, hydrogen) == pytest.approx(
            covalent_radii[1]+covalent_radii[atomic_numbers[symbol]]+gap)
        theta = 180.-np.degrees(geometry.calc_angle(
            atoms.positions[donor], atoms.positions[hydrogen], atoms.positions[abstractor]))
        tilts.append(round(theta))
        methane_slice = slice(size, None) if reverse else slice(None, size)
        np.testing.assert_allclose(atoms.positions[methane_slice], methane.geom)
    assert Counter(tilts) == {0: 1, 20: 4, 40: 4, 60: 4}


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


@pytest.mark.parametrize('gap', [1., 4.])
def test_controller_passes_configured_clearance_before_starting_qc(tmp_path, monkeypatch, gap):
    monkeypatch.chdir(tmp_path)
    methane = fragment(molecule('CH4'), 1)
    chlorine = fragment(Atoms('Cl', positions=[[0., 0., 0.]]), 2)
    input_file = tmp_path/'input.json'
    input_file.write_text(json.dumps(dict(barrier_threshold=100., bimol=1,
        structure=[structure(methane), structure(chlorine)],
        mult=[1, 2, 2], charge=[0, 0], me=0,
        bimol_search_kwargs={'encounter_extra_distance': gap})))
    assembled = []

    def capture(*args, **kwargs):
        point = StationaryPoint(*args, **kwargs)
        if 'fragA' in kwargs:
            assert kwargs['bimol_extra_distance'] == gap
            assembled.append(point)
        return point

    class BeforeQC(Exception):
        pass

    def stop_before_qc(par):
        raise BeforeQC

    monkeypatch.setattr(bimol, 'StationaryPoint', capture)
    monkeypatch.setattr(kb, 'QuantumChemistry', stop_before_qc)
    monkeypatch.setattr('sys.argv', ['kinbot', str(input_file)])
    with pytest.raises(BeforeQC):
        kb._main()
    assert len(assembled) == 1
    assert not np.any(assembled[0].bond01[:5, 5:])
