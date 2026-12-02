"""Prepare the inserted product in its reactant atom order for the reverse search."""

import copy
import itertools
import math

import numpy as np
from ase.data import atomic_numbers, covalent_radii

from kinbot import geometry
from kinbot.bimol import rotate_between, unit_vector
from kinbot.bimol_adducts import _relax_seed, _spectators_preserved
from kinbot.stereo_identity import canonical_identity
from kinbot.stereochemistry import motif_identity, stereotopic_classes
from kinbot.reactions.reac_carbene_insertion import carbene_centers


def find_insertions(species, par):
    family = 'carbene_insertion'
    families = par.get('bimol_families', ())
    if (not par.get('bimol') or family in par.get('skip_families', ())
            or family not in families and 'all' not in families):
        return []
    sites = {}
    view = copy.copy(species)
    fragments = (species.fragA, species.fragB)
    from kinbot.bimol_scission import _fragment_labels
    _fragment_labels(species, view)
    masses = getattr(view, 'isotopes', [0] * species.natom)
    for left, carbene in enumerate(fragments):
        donor = fragments[1 - left]
        if carbene.charge or carbene.mult != 1 or species.mult != donor.mult:
            continue
        shift_c, shift_x = (0, carbene.natom) if left == 0 else (donor.natom, 0)
        for (bond, rad), other in itertools.product(zip(carbene.bonds, carbene.rads), donor.bonds):
            centers = carbene_centers(carbene, bond, rad)
            if not centers:
                continue
            source = np.zeros((species.natom, species.natom), dtype=int)
            c_atoms = slice(shift_c, shift_c + carbene.natom)
            x_atoms = slice(shift_x, shift_x + donor.natom)
            source[c_atoms, c_atoms], source[x_atoms, x_atoms] = bond, other
            for c in centers:
                carbon = int(c + shift_c)
                for h, symbol in enumerate(donor.atom):
                    if symbol != 'H' or sum(other[h]) != 1:
                        continue
                    x = int(np.flatnonzero(other[h])[0])
                    if donor.atom[x] == 'H':
                        if (masses[shift_x + x], x) > (masses[shift_x + h], h):
                            continue  # Give H-D the same roles in either input order.
                    site = (carbon, x + shift_x, h + shift_x)
                    tag = motif_identity(view, site)
                    # Virtual labels replace real isotopes at the three selected
                    # atoms. Keep their original masses in the comparison.
                    key = tag['mirror_family_id'], tuple(masses[i] for i in site)
                    record = sites.setdefault(key, dict(instance=list(site), members=[],
                        configurations={}, bonds=[], stereopath_id=f'{family}:{key}'))
                    if site not in record['members']:
                        record['members'].append(site)
                    record['configurations'].setdefault(tag['id'], list(site))
                    if not any(np.array_equal(source, m) for m in record['bonds']):
                        record['bonds'].append(source)
    if not sites:
        return []
    allow_reflection = not canonical_identity(view)['is_chiral_configuration']
    roles = ('carbene', 'donor', 'hydrogen')
    relations = {}
    for i, role in enumerate(roles):
        atoms = {site[i] for r in sites.values() for site in r['members']}
        relations[role] = {atom: group['relation'] for group in stereotopic_classes(view, atoms)
                           for atom in group['members']}
    for record in sites.values():
        members = {role: sorted({site[i] for site in record['members']}) for i, role in enumerate(roles)}
        record['metadata'] = dict(allow_reflection=allow_reflection, stereopath_id=record['stereopath_id'],
            site_degeneracy=len(record['members']), site_members=members,
            site_relations={role: relations[role][group[0]] for role, group in members.items()},
            site_tuples=[dict(zip(roles, site)) for site in record['members']],
            insertion_sites=list(record['configurations'].values()), insertion_bonds=record['bonds'])
    return list(sites.values())


def _placements(species, initial, bond, carbon, donor, hydrogen):
    # Replacing H along the original X-H direction preserves the donor centre.
    # The two vacant tetrahedral directions can produce different configurations
    # when the carbene substituents differ, e.g. C(F)Cl inserting into O-H.
    neighbors = np.flatnonzero(bond[carbon])
    u, v = (unit_vector(initial[i] - initial[carbon]) for i in neighbors)
    bisector = u + v
    if np.linalg.norm(bisector) < 1.e-7:
        bisector = np.cross(u, np.eye(3)[np.argmin(abs(u))])
    bisector = unit_vector(bisector)
    normal = unit_vector(np.cross(u, bisector))
    axis = unit_vector(initial[hydrogen] - initial[donor])
    distance = covalent_radii[atomic_numbers[species.atom[donor]]] + covalent_radii[6]
    center = initial[donor] + distance * axis
    cut = species.fragA.natom
    incoming = slice(0, cut) if carbon < cut else slice(cut, None)
    for face in (1, -1):
        to_x = (-bisector + face * math.sqrt(2.) * normal) / math.sqrt(3.)
        to_h = (-bisector - face * math.sqrt(2.) * normal) / math.sqrt(3.)
        align = rotate_between(to_x, -axis)
        for angle in (0, 120, 240):
            turn = geometry.rotation_matrix(axis, np.deg2rad(angle)) @ align
            geom = initial.copy()
            geom[incoming] = (initial[incoming] - initial[carbon]) @ turn.T + center
            geom[hydrogen] = center + 1.09 * (turn @ to_h)
            yield geom, face, angle


def enumerate_adducts(reaction, conformers_a, conformers_b, diagnostics):
    """Retain one optimized starting guess per configured insertion product."""
    species = reaction.species
    first, second = conformers_a[0], conformers_b[0]
    initial = np.vstack((first, second))
    diagnostics.update(attempted_seeds=0, duplicate_seeds=0, rejected_seeds=[], complete=True)
    seeds, seen = [], set()
    # One member per configured site suffices. Include both enantiotopic H
    # positions: an unsymmetrical carbene can make another stereocentre.
    for site in reaction.insertion_sites:
        carbon, donor, hydrogen = site
        for source in reaction.insertion_bonds:
            product = source.copy()
            product[donor, hydrogen] = product[hydrogen, donor] = 0
            product[carbon, donor] = product[donor, carbon] = 1
            product[carbon, hydrogen] = product[hydrogen, carbon] = 1
            accepted_faces = set()
            for geom, face, angle in _placements(species, initial, source, *site):
                if face in accepted_faces:
                    continue
                diagnostics['attempted_seeds'] += 1
                try:
                    point, smiles, force_field = _relax_seed(species, product, geom)
                    # Compare the donor with the new C in the position formerly
                    # occupied by H. This also checks chiral spectator groups.
                    mapped = point.geom.copy()
                    mapped[hydrogen] = mapped[carbon]
                    if not _spectators_preserved(species, first, second, mapped, [carbon]):
                        raise ValueError('Insertion changed a reactant configuration.')
                except (ValueError, RuntimeError) as exc:
                    diagnostics['rejected_seeds'].append(dict(instance=site, face=face,
                        angle=angle, reason=str(exc)))
                    continue
                accepted_faces.add(face)
                key = canonical_identity(point)['id']
                if key in seen:
                    diagnostics['duplicate_seeds'] += 1
                    continue
                seen.add(key)
                seeds.append(dict(geom=point.geom.copy(), bond=product, instance=list(site),
                    reverse_family=reaction.family_name,
                    metadata=dict(reactant_conformers=[0, 0], product_smiles=list(smiles),
                                  force_field=force_field, face=face, angle=angle)))
    diagnostics['retained'] = len(seeds)
    return seeds


def reverse_reaction(point, qc, par, seed, name, reactants):
    carbon, donor, hydrogen = seed['instance']
    if point.atom[donor] == 'H':
        from kinbot.reactions.reac_h2_elim import H2Elim
        return H2Elim(point, qc, par, [donor, carbon, hydrogen], name)

    from kinbot.reactions.reac_r12_insertion_R import R12Insertion
    # With H last the template shortens its second pair. That pair must be
    # X-H, so the argument order differs from the product chain X-C-H.
    reaction = R12Insertion(point, qc, par, [carbon, donor, hydrogen], name)
    if point.atom[donor] != 'C':
        offset = 0 if donor < reactants.fragA.natom else reactants.fragA.natom
        substrate = reactants.fragA if offset == 0 else reactants.fragB
        original_xh = np.linalg.norm(substrate.geom[donor-offset] - substrate.geom[hydrogen-offset])
        radius = covalent_radii[atomic_numbers[point.atom[donor]]]
        reaction.insertion_distances = [2.2 + radius - covalent_radii[6], original_xh, 1.7]
    return reaction
