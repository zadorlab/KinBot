"""One-bond radical addition to a double or triple bond."""

import math

import networkx as nx
import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation

from kinbot import geometry
from kinbot.bimol import (_collision_free, _perpendiculars, approach_directions,
                          open_directions, rotate_between, unit_vector)
from kinbot.molecular_symmetry import chemical_graph, _preserves_resonance
from kinbot.reactions.reac_bimol import BimolecularReaction
from kinbot.stationary_pt import StationaryPoint


def _roles(species, instance):
    size = species.fragA.natom
    roles = [(0, int(i)) if i < size else (1, int(i) - size) for i in instance]
    radical, attacked = roles
    if radical[0] == attacked[0]:
        raise ValueError('Addition requires a radical and a multiple bond on different fragments.')
    return radical, attacked


def _normals(fragment, geom, attacked, partner, count):
    """Use the local pi plane, or sample around a linear multiple bond."""
    axis = unit_vector(geom[partner] - geom[attacked])
    triple = any(matrix[attacked, partner] == 3 for matrix in fragment.bonds)
    if not triple:
        for center, other in ((attacked, partner), (partner, attacked)):
            for neighbor in np.flatnonzero(fragment.bond01[center]):
                if neighbor == other:
                    continue
                normal = np.cross(axis, unit_vector(geom[neighbor] - geom[center]))
                # Small deviations from linearity do not define a pi plane.
                if np.linalg.norm(normal) > .1:
                    return axis, [unit_vector(normal)]
    # Acetylene and the internal bonds of longer cumulenes have no local
    # substituent plane. Both half-circles together cover their pi orbitals.
    first, second = _perpendiculars(axis)
    return axis, [math.cos(math.pi * i / count) * first
                  + math.sin(math.pi * i / count) * second for i in range(count)]


def _orientation_distance(left, right, labels):
    """Estimate movement while allowing equally labelled atoms to exchange."""
    # This estimate orders trials; only _same_orientation checks a complete
    # chemical mapping and can discard a duplicate. Never fit the radical
    # alone, which would erase the orientations being compared.
    squared = 0.
    for label in dict.fromkeys(labels):
        indices = [i for i, value in enumerate(labels) if value == label]
        delta = left[indices, None] - right[None, indices]
        cost = np.sum(delta ** 2, axis=-1)
        rows, columns = linear_sum_assignment(cost)
        squared += cost[rows, columns].sum()
    return float(np.sqrt(squared / len(left)))


def _same_orientation(fragment, graph, left, right, tolerance=.08):
    """Remove only chemistry-preserving permutations in the substrate frame."""
    first, second = graph.copy(), graph.copy()
    for i in graph:
        first.nodes[i]['position'] = left[i]
        second.nodes[i]['position'] = right[i]
    bound = tolerance * np.sqrt(len(left))
    matcher = nx.algorithms.isomorphism.GraphMatcher(first, second,
        node_match=lambda a, b: (a['label'] == b['label']
            and a['reacting'] == b['reacting']
            and np.linalg.norm(a['position'] - b['position']) <= bound),
        edge_match=lambda a, b: a['label'] == b['label'])
    for mapping in matcher.isomorphisms_iter():
        order = [mapping[i] for i in range(len(left))]
        if (_preserves_resonance(fragment, order)
                and np.sqrt(np.mean(np.sum((left - right[order]) ** 2, axis=1))) <= tolerance):
            return True
    return False


def _radical_orientations(fragment, geom, center, approach, frame):
    """Retain an open-valence seed and independently turn the whole radical."""
    centered = geom - geom[center]
    if len(geom) == 1:
        return [centered]
    # Molecular frames keep a rotated nonlinear input from changing the pool.
    axis = unit_vector(next(vector for vector in centered if np.linalg.norm(vector) > 1.e-6))
    lateral = next((vector - np.dot(vector, axis) * axis for vector in centered
                    if np.linalg.norm(np.cross(vector, axis)) > 1.e-6), _perpendiculars(axis)[0])
    lateral = unit_vector(lateral)
    local = centered @ np.column_stack((axis, lateral, np.cross(axis, lateral)))
    orientations = []
    local_approach = approach @ frame
    for direction in open_directions(fragment, local, center):
        aligned = local @ rotate_between(direction, -local_approach).T
        for angle in (0., math.pi):
            orientations.append(aligned @ geometry.rotation_matrix(local_approach, angle).T @ frame.T)
    for rotation in Rotation.random(64, random_state=0).as_matrix():
        orientations.append(local @ rotation.T @ frame.T)
    return orientations


def generate_encounters(species, geom_a, geom_b, instance, settings, face=0):
    """Sample a bounded set of distinct positions and rigid radical rotations."""
    fragments = [species.fragA, species.fragB]
    geometries = [np.asarray(geom_a), np.asarray(geom_b)]
    radical, attacked = _roles(species, instance)
    target = fragments[attacked[0]]
    incoming = fragments[radical[0]]
    target_geom = geometries[attacked[0]]
    incoming_geom = geometries[radical[0]]
    a = attacked[1]
    # Central attack on allene is one attachment with two resonance drawings.
    # Its adjacent pi bonds still supply different initial approach planes.
    partners = sorted({int(b) for matrix in target.bonds
                       for b in np.flatnonzero(np.asarray(matrix)[a] > 1)})
    radical_radius = covalent_radii[atomic_numbers[incoming.atom[radical[1]]]]
    gaps = {atom: (covalent_radii[atomic_numbers[target.atom[atom]]]
                   + radical_radius + settings['encounter_extra_distance'])
            for atom in {a, *partners}}
    distance = gaps[a]
    positions = {kind: [] for kind in ('atom', 'midpoint', 'lateral', 'inward')}
    for partner in partners:
        axis, normals = _normals(target, target_geom, a, partner,
                                 settings['pose_azimuths'])
        for normal in normals:
            normal = normal * (1 if face == 0 else -1)
            frame = np.column_stack((axis, np.cross(normal, axis), normal))
            approaches = [frame @ direction for direction in approach_directions(
                np.array([0., 0., 1.]), settings) if direction[2] > 1.e-8]
            if not approaches:
                continue
            midpoint = .5 * (target_geom[a] + target_geom[partner])
            placements = [('midpoint', midpoint + distance * approaches[0])]
            for approach in approaches:
                kind = ('atom' if np.dot(approach, normal) > 1. - 1.e-8 else
                        'inward' if np.dot(approach, axis) > 1.e-8 else 'lateral')
                placements.append((kind, target_geom[a] + distance * approach))
            for kind, position in placements:
                # Tilting toward the other pi atom must not start closer to it.
                shift = 0.
                for atom in {a, *partners}:
                    delta = position - target_geom[atom]
                    height = np.dot(delta, normal)
                    limit = gaps[atom]
                    required = np.sqrt(max(0., limit ** 2 - np.dot(delta, delta) + height ** 2))
                    shift = max(shift, required - height)
                position = position + shift * normal
                positions[kind].append((position, frame, partner))

    graph = chemical_graph(incoming)
    nx.set_node_attributes(graph, False, 'reacting')
    graph.nodes[radical[1]]['reacting'] = True
    labels = [(graph.nodes[i]['label'], i == radical[1]) for i in range(incoming.natom)]
    # A few usable positions share one budget, including all pi-bond planes.
    # If a position is blocked, try another before spending its search slot.
    budget = settings.get('max_poses', 16)
    pools = []
    for kind, choices in positions.items():
        choices = [item for item in choices if all(
            np.linalg.norm(item[0] - old[0]) > .08 for old in pools)]
        while choices and len(pools) < min(4, budget):
            choice = max(range(len(choices)), key=lambda i: round(min(
                (np.linalg.norm(choices[i][0] - old[0]) for old in pools), default=0.), 12))
            position, frame, partner = choices.pop(choice)
            approach = unit_vector(position - target_geom[a])
            pool = []
            for index, oriented in enumerate(_radical_orientations(
                    incoming, incoming_geom, radical[1], approach, frame)):
                combined = [None, None]
                combined[attacked[0]] = target_geom
                combined[radical[0]] = oriented + position
                atoms = Atoms(species.atom, positions=np.vstack(combined))
                if _collision_free(atoms, species.fragA.natom, [list(instance)], settings['collision_scale']):
                    pool.append((atoms, oriented, index))
            if pool:
                pools.append((position, partner, pool, [], kind))
                break

    pose = 0
    while pose < budget and any(pool for _, _, pool, _, _ in pools):
        for position, partner, pool, kept, kind in pools:
            if not pool or pose >= budget:
                continue
            # The first pass keeps a useful valence-oriented seed. Later
            # passes spread orientations without ranking their energies.
            if kept:
                index = max(range(len(pool)), key=lambda i: round(min(
                    _orientation_distance(pool[i][1], old, labels) for old in kept), 12))
            else:
                index = 0
            atoms, oriented, orientation = pool.pop(index)
            if any(_same_orientation(incoming, graph, oriented, old) for old in kept):
                continue
            kept.append(oriented)
            approach = unit_vector(position - target_geom[a])
            yield atoms, {'pose': pose, 'face': face, 'pi_partner': partner,
                'angle': math.degrees(math.acos(np.clip(np.dot(approach,
                    unit_vector(target_geom[partner] - target_geom[a])), -1., 1.))),
                'orientation': orientation, 'placement': kind,
                'distance': float(np.linalg.norm(position - target_geom[a]))}
            pose += 1


def generate_encounters_opposite(species, geom_a, geom_b, instance, settings):
    return generate_encounters(species, geom_a, geom_b, instance, settings, face=1)


def product_matches(species, geom, formed_bonds):
    """Require addition bond orders, allowing every reactant resonance form."""
    radical, attacked = formed_bonds[0]
    size = species.fragA.natom
    product = StationaryPoint('addition_product', species.charge, species.mult,
                              atom=species.atom, geom=np.asarray(geom))
    product.characterize()
    for bond_a, rad_a in zip(species.fragA.bonds, species.fragA.rads):
        for bond_b, rad_b in zip(species.fragB.bonds, species.fragB.rads):
            if np.concatenate((rad_a, rad_b))[radical] != 1:
                continue
            bond = np.zeros((species.natom, species.natom), dtype=int)
            bond[:size, :size], bond[size:, size:] = bond_a, bond_b
            for partner in np.flatnonzero(bond[attacked] > 1):
                expected = bond.copy()
                expected[radical, attacked] = expected[attacked, radical] = 1
                expected[attacked, partner] -= 1
                expected[partner, attacked] -= 1
                if any(np.array_equal(expected, matrix) for matrix in product.bonds):
                    return True
    return False


class BimolecularAddition(BimolecularReaction):
    """R radical + A=B -> R-A-B radical; instance is [R, A].

    The force acts only between R and A. A-B remains connected and relaxes
    from a double to a single bond, or from a triple to a double bond.
    """

    family_name = 'R_Addition_MultipleBond'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.addition_face = 0
        self.do_reac_vdW = False

    def get_bimol_search_data(self):
        return {'family_module': __name__,
                'encounter_function': ('generate_encounters' if self.addition_face == 0
                                       else 'generate_encounters_opposite'),
                'formed_bonds': [self.instance[:2]], 'broken_bonds': [],
                'equivalent_bond_changes': [dict(
                    instance=[int(site['radical']), int(site['attacked_atom'])],
                    formed_bonds=[[int(site['radical']), int(site['attacked_atom'])]],
                    broken_bonds=[]) for site in getattr(self, 'site_tuples', [])]}

    def get_bimol_site(self, instance):
        return tuple(instance[:2])

    def product_matches(self, endpoint):
        return product_matches(self.species, endpoint.geom, [self.instance[:2]])
