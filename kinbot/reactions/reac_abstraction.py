"""Bimolecular radical abstraction reaction family."""

import math

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii

from kinbot import geometry
from kinbot.bimol import (GOLDEN_ANGLE, approach_directions, open_directions,
                          rotate_between, unit_vector)
from kinbot.reactions.reac_bimol import BimolecularReaction


def _roles(species, instance):
    """Map combined abstraction indices onto donor and abstractor fragments."""
    size_a = species.fragA.natom

    def locate(index):
        return (0, index) if index < size_a else (1, index - size_a)

    abstractor = locate(instance[0])
    hydrogen = locate(instance[1])
    donor = locate(instance[2])
    if hydrogen[0] != donor[0] or abstractor[0] == donor[0]:
        raise ValueError('Invalid bimolecular abstraction atom assignment.')
    return abstractor, hydrogen, donor


def generate_encounters(species, geom_a, geom_b, instance, settings):
    """Place the abstractor around the donor-H approach axis."""
    fragments = [species.fragA, species.fragB]
    geometries = [np.asarray(geom_a), np.asarray(geom_b)]
    abstractor, hydrogen, donor = _roles(species, instance)
    donor_geom = geometries[donor[0]]
    abstractor_geom = geometries[abstractor[0]]
    dh_axis = unit_vector(
        donor_geom[hydrogen[1]] - donor_geom[donor[1]])
    element = fragments[abstractor[0]].atom[abstractor[1]]
    distance = (covalent_radii[atomic_numbers[element]]
                + covalent_radii[atomic_numbers['H']]
                + settings['encounter_extra_distance'])
    pose = 0
    openings = open_directions(fragments[abstractor[0]], abstractor_geom, abstractor[1])
    approaches = list(approach_directions(dh_axis, settings))
    count = math.ceil(settings['max_poses'] / len(openings))
    if count < len(approaches):
        # Spread the budget over the whole cone, including its widest tilt.
        indices = np.linspace(0, len(approaches) - 1, count).round().astype(int)
        approaches = [approaches[index] for index in indices]
    for approach in approaches:
        for open_direction in openings:
            # Interleave the faces of planar radicals within the pose budget.
            if pose >= settings['max_poses']:
                return
            radical_position = donor_geom[hydrogen[1]] + distance * approach
            incoming = -approach
            centered = abstractor_geom - abstractor_geom[abstractor[1]]
            centered = centered @ rotate_between(open_direction, incoming).T
            centered = centered @ geometry.rotation_matrix(
                incoming, pose * GOLDEN_ANGLE).T
            combined = [None, None]
            combined[donor[0]] = donor_geom
            combined[abstractor[0]] = centered + radical_position
            yield Atoms(species.atom, positions=np.vstack(combined)), {
                'pose': pose,
                'angle': math.degrees(math.acos(np.clip(
                    np.dot(-dh_axis, approach), -1., 1.))),
                'distance': float(distance),
            }
            pose += 1


class Abstraction(BimolecularReaction):
    """A-H + B(radical) -> A(radical) + B-H.

    ``instance`` is ``[abstractor, H, donor]`` in the combined KinBot atom
    order. The generic bimolecular engine clusters L0 saddles, validates each
    unique representative by L0 IRC, then hands it to L1 refinement.
    """

    family_name = 'abstraction'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.do_reac_vdW = False

    def get_bimol_search_data(self):
        """Return abstraction-specific placement and connectivity data."""
        members = getattr(self, 'site_members', {})
        equivalent = []
        for abstractor in members.get('abstractor', []):
            for hydrogen in members.get('transferred_atom', []):
                donors = np.flatnonzero(self.species.bond01[hydrogen])
                if len(donors) == 1:
                    donor = int(donors[0])
                    equivalent.append(dict(instance=[int(abstractor), int(hydrogen), donor],
                        formed_bonds=[[int(abstractor), int(hydrogen)]],
                        broken_bonds=[[int(hydrogen), donor]]))
        return {
            'family_module': __name__,
            'encounter_function': 'generate_encounters',
            'formed_bonds': [self.instance[:2]],
            'broken_bonds': [self.instance[1:3]],
            'equivalent_bond_changes': equivalent,
        }

    def get_bimol_site(self, instance):
        """Use abstractor and transferred-H classes for degeneracy."""
        return tuple(instance[:2])
