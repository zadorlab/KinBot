import sys
import numpy as np
import copy
from kinbot import geometry
from kinbot.reac_General import GeneralReac
from kinbot import geometry
from kinbot import modify_geom


class Abstraction(GeneralReac):
    max_step = 2
    scan = 0
    skip = 0
    family_name = 'abstraction'

    def get_constraints(self, step, geom):
        fix = []
        change = []
        release = []
        
        if step == 0:
            self.fix_bonds(fix)
            self.fix_bond_single(0, 2, fix)
            self.fix_angles(fix)
        # in step 1 the QST3 method is used

        self.clean_constraints(change, fix)
        return step, fix, change, release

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

def abstraction_align(startgeom, instance, atom, fragnatom):
    """
    Special function to align fragments. It gives a guess for the
    reactant and product geometries that are used in QST2.
    startgeom: starting geometry to be aligned, contains the two fragments, the first abstracts.
    instance: atoms in the instance
    atom: list of atoms
    fragnatom: the number of atoms in the first fragment as defined in the original stationary point(!)
    """

    # align O----H, O is at origin, H is on +Z axis
    g0 = copy.deepcopy(geometry.translate_and_rotate(startgeom, instance[0], instance[1]))
    # align H-C, H is at origin, C is on +Z axis at an angle
    g1 = copy.deepcopy(geometry.translate_and_rotate(startgeom, instance[1], instance[2]))
    for i in range(len(g1)):
        g1[i] = modify_geom.perform_rotation(g1[i], g1[instance[1]], np.array([0, 1, 0]), 10. / 180. * np.pi)
        #g1[i] = geometry.rotate_atom(g1[i], [0, 1, 0], 20. / 180. * np.pi)
    # C-H distance
    val0 = np.linalg.norm(startgeom[instance[1]] - startgeom[instance[2]])
    val = distance(atom, 0, 2) - val0
    g1[:, 2] += val  # shift the whole thing in z direction
    geom_reac = np.concatenate((g0[:fragnatom], g1[fragnatom:]))  # does not work for reverse
    geom_prod = copy.deepcopy(geom_reac)
    geom_prod[instance[1]] = [0, 0, 1.]
    geom_ts = copy.deepcopy(geom_reac)
    geom_ts[instance[1]] = [0, 0, 1.5]
    return geom_reac, geom_prod, geom_ts

def distance(atom, aa, cc):
    """
    Given atom types a and c, return distance.
    Thes are in an a--b--c abstraction, a is the abstractor
    Not used, can be deleted.
    """
    
    a = atom[aa]
    c = atom[cc]

    if a == 'O':
        if c == 'O': return 2.5
        elif c == 'C': return 3.0
        else: return 3.
    elif a == 'Cl':
        if c == 'O': return 3.0
        elif c == 'C': return 2.8
        else: return 3.
    elif a == 'H':
        if c == 'O': return 2.3
        elif c == 'C': return 2.3
        else: return 3.
    else: 
        return 3.


import math

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii

from kinbot import geometry
from kinbot.bimol import (GOLDEN_ANGLE, approach_directions, open_directions,
                          rotate_between, unit_vector)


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
    for open_direction in open_directions(
            fragments[abstractor[0]], abstractor_geom, abstractor[1]):
        for approach in approach_directions(dh_axis, settings):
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
