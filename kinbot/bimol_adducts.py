"""Build covalently bonded starting structures for reverse pi additions.

These structures are only starting guesses. The assigned L1 calculator must
optimize each structure before KinBot searches its beta scission.
"""

import copy
import itertools
import logging
from types import SimpleNamespace

import numpy as np
import networkx as nx
from ase.data import atomic_numbers, covalent_radii
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot import geometry
from kinbot.bimol import open_directions, rotate_between, unit_vector
from kinbot.reactions.reac_bimol_addition import _normals, _roles
from kinbot.reactions.reac_carbene_insertion import addition_sites
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import (_molecules, _strings, canonical_identity,
                                   endpoint_configuration_allowed)

logger = logging.getLogger('KinBot')


def _product_bonds(species, instance):
    """Move one radical electron to the other end of an attacked pi bond."""
    radical, attacked = map(int, instance[:2])
    size = species.fragA.natom
    seen = set()
    for bond_a, rad_a in zip(species.fragA.bonds, species.fragA.rads):
        for bond_b, rad_b in zip(species.fragB.bonds, species.fragB.rads):
            if radical < size:
                eligible = radical in addition_sites(species.fragA, bond_a, rad_a)
            else:
                eligible = radical - size in addition_sites(species.fragB, bond_b, rad_b)
            if not eligible:
                continue
            bond = np.zeros((species.natom, species.natom), dtype=int)
            bond[:size, :size], bond[size:, size:] = bond_a, bond_b
            for partner in np.flatnonzero(bond[attacked] > 1):
                product = bond.copy()
                product[radical, attacked] = product[attacked, radical] = 1
                product[attacked, partner] -= 1
                product[partner, attacked] -= 1
                key = product.tobytes()
                if key not in seen:
                    seen.add(key)
                    yield product, int(partner)


def _product_view(species, bond, geom):
    view = SimpleNamespace(atom=species.atom, bonds=[bond], bond=bond,
                           geom=geom, charge=species.charge, mult=species.mult)
    for attribute in ('formal_charges', 'isotopes'):
        values = []
        for fragment in (species.fragA, species.fragB):
            values.extend(getattr(fragment, attribute, [0] * fragment.natom))
        setattr(view, attribute, values)
    return view


def _starting_geometries(reaction, geom_a, geom_b, partner):
    species = reaction.species
    fragments = [species.fragA, species.fragB]
    geometries = [np.asarray(geom_a, float), np.asarray(geom_b, float)]
    incoming, target = _roles(species, reaction.instance)
    radical, attacked = map(int, reaction.instance[:2])
    offset = 0 if target[0] == 0 else species.fragA.natom
    _, normals = _normals(fragments[target[0]], geometries[target[0]],
                           target[1], partner - offset, 4)
    distance = (covalent_radii[atomic_numbers[str(species.atom[radical])]]
                + covalent_radii[atomic_numbers[str(species.atom[attacked])]])
    centered = geometries[incoming[0]] - geometries[incoming[0]][incoming[1]]
    for normal_index, normal in enumerate(normals):
        normal = normal * (1 if reaction.addition_face == 0 else -1)
        directions = open_directions(fragments[incoming[0]],
                                     geometries[incoming[0]], incoming[1])
        for direction_index, direction in enumerate(directions):
            aligned = centered @ rotate_between(direction, -normal).T
            for angle in (0., 120., 240.):
                rotated = aligned @ geometry.rotation_matrix(normal, np.deg2rad(angle)).T
                combined = [None, None]
                combined[target[0]] = geometries[target[0]].copy()
                combined[incoming[0]] = (rotated + geometries[target[0]][target[1]]
                                        + normal * distance)
                yield np.vstack(combined), dict(normal=normal_index,
                    open_direction=direction_index, rotation=angle,
                    linear_bend=1 if angle != 120. else -1)


def _bend_linear_radicals(molecule, source_bond, bond, sign):
    """Start newly created vinyl radicals away from an exactly linear geometry.

    Force fields can leave a C-C-H vinyl-radical angle at 180 degrees. That
    symmetry can prevent the electronic-structure optimizer from finding the
    bent minimum. Turn one attached group slightly; subsequent L1 optimization
    determines the actual minimum.
    """
    conformer = molecule.GetConformer()
    positions = np.asarray(conformer.GetPositions(), float)
    graph = nx.from_numpy_array(bond > 0)
    changed = np.flatnonzero(np.any(source_bond != bond, axis=1))
    for center in changed:
        neighbors = list(graph[center])
        if (len(neighbors) != 2 or max(bond[center]) < 2
                or molecule.GetAtomWithIdx(int(center)).GetNumRadicalElectrons() != 1):
            continue
        moving = min(neighbors, key=lambda i: (molecule.GetAtomWithIdx(i).GetAtomicNum() != 1, i))
        fixed = next(i for i in neighbors if i != moving)
        first = unit_vector(positions[fixed] - positions[center])
        second = unit_vector(positions[moving] - positions[center])
        if np.dot(first, second) > np.cos(np.deg2rad(175.)):
            continue
        cut = graph.copy()
        cut.remove_edge(int(center), moving)
        if nx.has_path(cut, int(center), moving):
            continue
        group = sorted(nx.node_connected_component(cut, moving))
        # A substituent on either outer atom defines the vinyl plane.
        # Taking an unrelated methyl H can bend a planar vinyl seed out of
        # that plane and lose one of its two substituent arrangements.
        references = [positions[i] - positions[outer]
            for outer in (moving, fixed) for i in sorted(graph.neighbors(outer))
            if i != center]
        references.extend(positions - positions[center])
        perpendicular = next((vector - np.dot(vector, first) * first
            for vector in references if np.linalg.norm(np.cross(vector, first)) > .1), None)
        if perpendicular is None:
            axis = np.eye(3)[np.argmin(np.abs(first))]
            perpendicular = axis - np.dot(axis, first) * first
        angle = np.deg2rad(170.)
        direction = np.cos(angle) * first + sign * np.sin(angle) * unit_vector(perpendicular)
        positions[group] = ((positions[group] - positions[center])
                            @ rotate_between(second, direction).T + positions[center])
    for index, position in enumerate(positions):
        conformer.SetAtomPosition(index, position)


def _relax_seed(species, bond, geom, linear_bend=1):
    view = _product_view(species, bond, geom)
    molecule = _molecules(view, geometry.perturb_geometry(geom))[0]
    # Total charge does not locate atom charges. In that case use only UFF
    # to relax the supplied bond graph; this geometry is an initial guess,
    # and no force-field energy enters the electronic-structure calculation.
    local_charges_known = sum(view.formal_charges) == species.charge
    Chem.SanitizeMol(molecule)
    if local_charges_known and AllChem.MMFFHasAllMoleculeParams(molecule):
        force_field = 'MMFF94'
        AllChem.MMFFOptimizeMolecule(molecule, maxIters=500)
    elif AllChem.UFFHasAllMoleculeParams(molecule):
        force_field = 'UFF' if local_charges_known else 'UFF (bond-graph geometry only)'
        AllChem.UFFOptimizeMolecule(molecule, maxIters=500)
    else:
        # An embedded molecule can still be optimized by the requested QC
        # program; missing force-field parameters do not forbid its chemistry.
        force_field = 'none'
    _bend_linear_radicals(molecule, species.bond, bond, linear_bend)
    relaxed = np.asarray(molecule.GetConformer().GetPositions(), float)
    if not np.isfinite(relaxed).all():
        raise ValueError('Adduct force-field optimization returned nonfinite coordinates.')
    if not endpoint_configuration_allowed(view, geom, relaxed, definite_only=True):
        raise ValueError('Adduct force-field optimization changed a specified configuration.')
    product = StationaryPoint('addition_adduct', species.charge, species.mult,
                              atom=species.atom, geom=relaxed)
    product.formal_charges = view.formal_charges
    product.isotopes = view.isotopes
    product.characterize()
    if not np.array_equal(product.bond01, bond > 0):
        raise ValueError('Adduct starting geometry does not have the requested connectivity.')
    return product, _strings(product, relaxed), force_field


def _spectators_preserved(species, geom_a, geom_b, geom, instance):
    offset = 0
    for fragment, initial in zip((species.fragA, species.fragB), (geom_a, geom_b)):
        view = copy.copy(fragment)
        view.geom = initial
        view.stereo_ignored_atoms = {int(atom) - offset for atom in instance
                                    if offset <= atom < offset + fragment.natom}
        observed = geom[offset:offset + fragment.natom]
        if not endpoint_configuration_allowed(view, initial, observed, definite_only=True):
            return False
        offset += fragment.natom
    return True


def enumerate_adducts(reaction, conformers_a, conformers_b, diagnostics=None):
    """Return one geometry per product configuration and reverse bond cut.

    Each reaction object represents one attack face. Input conformer pairs
    receive one turn each before a second orientation is tried.
    Different configurations and mapped cuts remain separate. Ring and
    torsional conformers are searched after L1 product optimization, using
    the ordinary conformer-search option rather than an assembly limit.
    """
    species = reaction.species
    diagnostics = {} if diagnostics is None else diagnostics
    diagnostics.update(attempted_seeds=0, duplicate_seeds=0, rejected_seeds=[],
        retained=0, complete=True)
    conformers_a = list(conformers_a)
    conformers_b = list(conformers_b)
    if not conformers_a or not conformers_b:
        return []
    streams = []
    for a, b in itertools.product(range(len(conformers_a)), range(len(conformers_b))):
        for bond, partner in _product_bonds(species, reaction.instance):
            stream = _starting_geometries(reaction, conformers_a[a], conformers_b[b], partner)
            streams.append((a, b, bond, partner, iter(stream)))
    results = []
    prepared = set()
    while streams:
        remaining = []
        for a, b, bond, partner, stream in streams:
            try:
                geom, seed = next(stream)
            except StopIteration:
                continue
            remaining.append((a, b, bond, partner, stream))
            diagnostics['attempted_seeds'] += 1
            try:
                product, identity, force_field = _relax_seed(species, bond, geom, seed['linear_bend'])
                if not _spectators_preserved(species, conformers_a[a], conformers_b[b],
                        product.geom, [*reaction.instance, partner]):
                    raise ValueError('Adduct construction changed reactant spectator stereochemistry.')
            except (ValueError, RuntimeError) as error:
                logger.debug('%s: unusable product seed: %s', reaction.instance_name, error)
                diagnostics['rejected_seeds'].append(dict(reactant_conformers=[a, b],
                    pi_partner=partner, seed=seed, reason=str(error)))
            else:
                instance = [partner, int(reaction.instance[1]), int(reaction.instance[0])]
                key = (canonical_identity(product)['id'], tuple(instance))
                if key in prepared:
                    diagnostics['duplicate_seeds'] += 1
                else:
                    prepared.add(key)
                    results.append(dict(geom=product.geom.copy(), bond=bond.copy(),
                        instance=instance,
                        metadata=dict(reactant_conformers=[a, b], face=reaction.addition_face,
                            pi_partner=partner, seed=seed, product_smiles=list(identity),
                            force_field=force_field)))
        streams = remaining
    diagnostics['retained'] = len(results)
    diagnostics['complete'] = not streams
    return results
