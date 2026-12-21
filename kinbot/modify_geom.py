"""Fit reaction-path distances and verify the requested internal coordinates."""
import logging
import os

import numpy as np
from scipy.spatial.distance import pdist
from ase import Atoms
from ase.io import write
from ase.geometry import get_dihedrals, get_dihedrals_derivatives
from ase.data import atomic_numbers, covalent_radii
from ase.calculators.singlepoint import SinglePointCalculator

from kinbot import constants, find_motif, geometry, zmatrix
from kinbot.molecular_symmetry import proper_fit

logger = logging.getLogger('KinBot')


def _fit(positions, targets, record, torsions=()):
    """Damped least squares with a 0.20 Å per-atom step limit."""
    if not targets:
        return positions
    i, j, target, weight = np.array([row[:4] for row in targets]).T
    i, j = i.astype(int), j.astype(int)
    one_sided = np.array([len(row) == 5 for row in targets])
    rows = np.arange(len(i))

    if torsions:
        ids = np.array([row[:-1] for row in torsions])
        angles = np.array([row[-1] for row in torsions])

    def residual(x):
        delta = x[i] - x[j]
        diff = np.einsum('ij,ij->i', delta, delta) - target
        active = np.where(one_sided & (diff >= 0), 0., weight)
        jac = np.zeros((len(i), *x.shape))
        jac[rows, i] = 2 * active[:, None] * delta
        jac[rows, j] = -jac[rows, i]
        r = diff * active
        if torsions:
            # Interatomic distances alone cannot distinguish signed puckers.
            vectors = np.diff(x[ids], axis=1).transpose(1, 0, 2)
            error = (get_dihedrals(*vectors) - angles + 180.) % 360. - 180.
            extra = np.zeros((len(ids), *x.shape))
            extra[np.arange(len(ids))[:, None], ids] = get_dihedrals_derivatives(*vectors)
            r = np.r_[r, 10 * np.radians(error)]
            jac = np.concatenate((jac, 10 * np.radians(extra)))
        return r, jac.reshape(len(r), -1)

    damping = 1.e-4
    r, jac = residual(positions)
    for _ in range(250):
        gradient = jac.T @ r
        if np.max(np.abs(gradient)) < 1.e-10 or damping > 1.e12:
            break
        normal = jac.T @ jac
        normal.flat[::len(normal)+1] += damping * np.maximum(normal.diagonal(), 1.)
        step = np.linalg.solve(normal, -gradient).reshape(-1, 3)
        step -= step.mean(axis=0)
        step /= max(1., np.linalg.norm(step, axis=1).max() / .20)
        trial = positions + step
        new_r, new_jac = residual(trial)
        if new_r @ new_r < r @ r:
            positions, r, jac = trial, new_r, new_jac
            record(positions, 2., 2 * jac.T @ r)
            damping = max(damping / 3, 1.e-12)
            if np.linalg.norm(step) < 1.e-10:
                break
        else:
            damping *= 10
    return positions


def modify_coordinates(species, name, geom, changes, bond, write_files=0, err=False):
    """Fit zero-based distance (Å), angle and torsion (degree) targets."""
    if not valid_geometry(geom, species.natom):
        return 0, geom
    geom = np.asarray(geom, dtype=float)
    x = geom.copy()
    frames = []

    def record(point, energy=0., gradient=None):
        if write_files:
            frame = Atoms(species.atom, positions=point)
            forces = np.zeros_like(point) if gradient is None else 10 * gradient.reshape(-1, 3)
            frame.calc = SinglePointCalculator(frame, energy=energy, forces=forces)
            frames.append(frame)

    record(x)
    torsions = [change for change in changes if len(change) == 5]
    for *atoms, target in changes:
        if len(atoms) == 4:
            symbols, refs, zmat, order = zmatrix.make_zmat_from_cart(species, atoms, x, 2)
            delta = target - zmat[3][2]
            zmat[3][2] = target
            for i in range(4, species.natom):
                if refs[i][2] in (1, 4):
                    zmat[i][2] += delta
            trial = zmatrix.make_cart_from_zmat(zmat, symbols, refs, species.natom,
                                                species.atom, order, err=err)
            if not valid_geometry(trial, species.natom):
                x = geom
                break
            x = proper_fit(trial, x)
            record(x)
        elif len(atoms) == 3:
            i, j, k = atoms
            v, w = x[i] - x[j], x[k] - x[j]
            axis = np.cross(v, w)
            if np.linalg.norm(axis) < 1.e-12:
                axis = np.cross(v, np.eye(3)[np.argmin(np.abs(v))])
            angle = np.radians(target) - geometry.calc_angle(x[i], x[j], x[k])
            ok, moving, _ = divide_atoms(k, j, bond, species.natom, species.atom)
            if ok:
                axis /= np.linalg.norm(axis)
                for at in moving:
                    x[at] = perform_rotation(x[at], x[j], axis, angle)
                record(x, 1.)
        if not valid_geometry(x, species.natom):
            x = geom
            break

    # A preliminary rotation can fold a ring onto itself. Rebuild the
    # distance targets from the unrotated geometry if validation fails.
    fitted, success = geom, 0
    for start in ([x] if np.array_equal(x, geom) else [x, geom]):
        try:
            targets = get_coords(species, bond, start, changes, geom)
            trial = _fit(start, targets, record, torsions)
        except (ZeroDivisionError, np.linalg.LinAlgError):
            continue
        if valid_geometry(trial, species.natom):
            fitted = trial
            success = control_changes(species, name, geom, fitted, changes, bond)
            if success:
                break

    if write_files:
        count = 0
        while any(os.path.exists(f'{name}_{count}.{ext}') for ext in ('xyz', 'traj')):
            count += 1
        write(f'{name}_{count}.xyz', frames)
        write(f'{name}_{count}.traj', frames)
    return success, fitted


def valid_geometry(geom, natom, minimum=1.e-12):
    """Require finite Cartesian triples and distinct atomic centers."""
    try:
        geom = np.asarray(geom, dtype=float)
    except (ValueError, TypeError):
        return False
    return bool(geom.shape == (natom, 3) and np.isfinite(geom).all()
                and np.all(pdist(geom) >= minimum))


def control_changes(species, name, geom, new_geom, changes, bond):
    """Check targets as well as bonds and contacts outside the constraints."""
    if not valid_geometry(new_geom, species.natom):
        return 0
    x = np.asarray(new_geom)
    distances, targets = set(), set()
    for *atoms, target in changes:
        i, j = sorted((atoms[0], atoms[-1]))
        targets.add((i, j))
        if len(atoms) == 2:
            distances.add((i, j))
            error = np.linalg.norm(x[i] - x[j]) - target
        elif len(atoms) == 3:
            error = geometry.calc_angle(*x[atoms]) - np.radians(target)
        else:
            angle = geometry.calc_dihedral(*x[atoms])[0]
            error = np.radians((angle - target + 180.) % 360. - 180.)
        if not np.isfinite(error) or abs(error) > .05:
            logger.debug('%s: target %s for %s missed by %s', name, target, atoms, error)
            return 0

    for i in range(species.natom):
        for j in range(i+1, species.natom):
            d = np.linalg.norm(x[i] - x[j])
            if bond[i][j] > 0:
                if (i, j) not in distances and abs(d - np.linalg.norm(geom[i] - geom[j])) > .1:
                    return 0
            elif (i, j) not in targets:
                if d < _contact(species.atom[i], species.atom[j]):
                    return 0
    return 1


def write_zmat(zmat_atom, zmat_ref, zmat, geom, atom):
    i = 0
    zmat_file = 'zmatrix_' + str(i) + '.zmat'
    while os.path.exists(zmat_file):
        i += 1
        zmat_file = 'zmatrix_' + str(i) + '.zmat'

    with open(zmat_file, 'w') as ff:
        zmatrix.write_zmat_molden(ff, zmat_atom, zmat_ref, zmat)

    cart_file = zmat_file.replace('.zmat', '.xyz')
    with open(cart_file, 'w') as ff:
        ff.write(str(len(atom)) + '\n\n')
        for i, at in enumerate(atom):
            x, y, z = geom[i]
            ff.write('{} {:.8f} {:.8f} {:.8f}\n'.format(at, x, y, z))
        ff.write('\n')


def get_coords(species, bond, geom, changes, original):
    """Distance targets, weighted local geometry and one-sided repulsion."""
    connected = np.asarray(bond) > 0
    # Keep original bonds through preliminary rotations. Requested lengths
    # take precedence, regardless of the order of the constraints.
    lengths = {(i, j): np.linalg.norm(original[i] - original[j])
               for i, j in zip(*np.where(np.triu(connected, 1)))}
    lengths.update({tuple(sorted(c[:2])): c[2] for c in changes if len(c) == 3})
    targets = {pair: d*d for pair, d in lengths.items()}
    for change in changes:
        if len(change) != 4:
            continue
        i, k, j, degrees = change
        ik, jk, ij = (tuple(sorted(pair)) for pair in ((i, k), (j, k), (i, j)))
        a, b, c = lengths.get(ik), lengths.get(jk), lengths.get(ij)
        cosine = np.cos(np.radians(degrees))
        if c is None:
            if a is None:
                a = np.linalg.norm(geom[i] - geom[k])
            if b is None:
                b = np.linalg.norm(geom[j] - geom[k])
            targets[ij] = a*a + b*b - 2*a*b*cosine
        elif (a is None) != (b is None):
            # A ring fixes the opposite side. Solve for the free leg if unique.
            leg, fixed = (ik, b) if a is None else (jk, a)
            if c > fixed:
                distance = fixed*cosine + np.sqrt(c*c - fixed*fixed*(1 - cosine*cosine))
                targets[leg] = distance**2

    torsions = {tuple(sorted((c[0], c[3]))) for c in changes if len(c) == 5}
    radii = [covalent_radii[atomic_numbers[a]] for a in species.atom]
    coords = []
    for i, j in zip(*np.triu_indices(species.natom, 1)):
        if (i, j) in targets:
            coords.append([i, j, targets[i, j], 10.])
            continue
        d2 = np.sum((geom[i] - geom[j])**2)
        if d2 >= 16.:
            continue
        # Even two atoms with a common neighbor can collide during a ring fold.
        coords.append([i, j, (radii[i] + radii[j])**2, 10., 1])
        if (i, j) in torsions:
            continue
        if (connected[i] & connected[j]).any():
            coords.append([i, j, d2, .5 / d2])
        else:
            limit = (1.2 * _contact(species.atom[i], species.atom[j]))**2
            coords.append([i, j, limit, 1. / limit, 1])
    return coords


def _contact(a, b):
    limit = constants.st_bond.get(''.join(sorted([a, b])))
    if limit is None:
        return 1.2 * (covalent_radii[atomic_numbers[a]] + covalent_radii[atomic_numbers[b]])
    return limit


def divide_atoms(ati, atj, bond, natom, atom):
    """
    This method divides the atoms in a molecule in two sets,
    which are separated by a bond
    In the case of rings, the atoms are equally divided in the two sets,
    which will change the bond length of the bond furthest away from
    the given bond.
    Be careful when using this method for cyclic structures!
    """
    status = 1
    if bond[ati, atj] == 0:
        return 0, [ati], []

    # Get all the atoms on the side of ati
    visited = [ati]
    forbidden = [atj]
    division1 = [ati]

    # check for cycles and cut them in half
    for ring_size in range(3, natom + 1):
        motif = ['X' for at in range(ring_size)]
        inst = find_motif.start_motif(motif, natom, bond, atom, -1, [])
        for ins in inst:
            if bond[ins[0]][ins[-1]] > 0:
                # cycle found
                if ins[0] == ati and ins[-1] == atj:
                    forbidden.append(ins[ring_size // 2])
                if ins[0] == atj and ins[-1] == ati:
                    forbidden.append(ins[- ring_size // 2 - 1])
        if len(inst) == 0:
            break

    get_neighbors(ati, visited, forbidden, division1, bond, natom)
    division2 = [x for x in range(natom) if x not in division1]

    return status, division1, division2


def get_neighbors(ati, visited, forbidden, division1, bond, natom):
    for atj in range(natom):
        if atj not in visited and atj not in forbidden:
            if bond[atj, ati] > 0:
                division1.append(atj)
                visited.append(atj)
                get_neighbors(atj, visited, forbidden, division1, bond, natom)


def perform_rotation(at, center, axis, angle):
    # move center to origin:
    at -= center

    # create rotation matrix:
    a = np.cos(angle / 2)
    b, c, d = -axis * np.sin(angle / 2)
    aa, bb, cc, dd = a * a, b * b, c * c, d * d
    bc, ad, ac, ab, bd, cd = b * c, a * d, a * c, a * b, b * d, c * d
    rot_matrix = ([[aa + bb - cc - dd, 2 * (bc + ad), 2 * (bd - ac)],
                   [2 * (bc - ad), aa + cc - bb - dd, 2 * (cd + ab)],
                   [2 * (bd + ac), 2 * (cd - ab), aa + dd - bb - cc]])

    # perform the rotation:
    at = np.dot(rot_matrix, at)

    # put the center back to its original coordinates:
    at += center

    return at
