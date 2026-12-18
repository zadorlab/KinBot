import os
import re
import logging
import numpy as np
import copy
from kinbot import constants
from kinbot.gaussian_input import keyword, route_options, fresh_guess

"""
Functions to read Gaussian output files.
"""


def read_energy(outfile, from_line=0):
    """
    Read the last SCF Done line.
    """

    with open(outfile) as f:
        lines = f.readlines()

    if from_line:
        lines = lines[:-from_line]

    energy = np.nan
    for line in reversed(lines):
        if 'SCF Done' in line:
            energy = float(line.split()[4]) / constants.EVtoHARTREE
            break

    return energy

def read_all_energies(outfile, from_line=0):
    """
    Read all SCF Done lines.
    """

    with open(outfile) as f:
        lines = f.readlines()

    if from_line:
        lines = lines[:-from_line]

    energy = []
    for line in reversed(lines): 
        if 'SCF Done' in line:
            energy.append(float(line.split()[4]) / constants.EVtoHARTREE)

    return energy

def read_geom(outfile, mol, max2frag=False, charge=None, mult=None, from_line=0,
              keep_input=False):
    """
    Read the final geometry from a Gaussian file.
    max2frag: if set to true, the last geometry is taken where
              the structure has max 2 fragments
              This is to avoid "exploding" IRC_prod trajectories.
    keep_input: retain input coordinates if Gaussian stopped before printing
                a complete geometry table.
    """

    with open(outfile) as f:
        lines = f.readlines()

    start = from_line  # start reading here
    while 1:
        geom = (np.array(mol.positions, copy=True) if keep_input
                else np.zeros((len(mol), 3)))
        if start == 0:
            data = lines
        else:
            data = lines[:-start]
        found = False
        for index, line in enumerate(reversed(data)):
            if 'Input orientation:' in line:
                first_atom = len(data) - index + 4
                try:
                    table = [line.split() for line in data[first_atom:first_atom + len(mol)]]
                    if any(len(row) < 6 or int(row[0]) != i or int(row[1]) != mol.numbers[i - 1]
                           for i, row in enumerate(table, 1)):
                        raise ValueError('Wrong atom order in Gaussian orientation table.')
                    coords = np.array([row[3:6] for row in table], dtype=float)
                    if coords.shape != geom.shape or not np.isfinite(coords).all():
                        raise ValueError('Incomplete Gaussian orientation table.')
                except ValueError:
                    if keep_input:
                        continue
                    raise
                geom[:] = coords
                start += index  # mark end for next loop if there is
                found = True
                break

        if not max2frag or (keep_input and not found):
            break
        else:
            from kinbot.stationary_pt import StationaryPoint
            temp = StationaryPoint('dummy',
                                   charge,
                                   mult,
                                   atom=[i for i in mol.symbols],
                                   geom=geom)
            temp.characterize()
            fragments, maps = temp.start_multi_molecular()
            if len(fragments) <= 2:
                break

    return geom

def read_all_geoms(outfile, mol, charge=None, mult=None, from_line=0):
    """
    Read all geometries from a Gaussian file.
    """

    with open(outfile) as f:
        lines = f.readlines()

    geoms = []
    geom = np.zeros((len(mol), 3))
    if not from_line:
        data = lines
    else:
        data = lines[:-from_line]
    for index, line in enumerate(reversed(data)):
        if 'Input orientation:' in line:
            for n in range(len(mol)):
                geom[n][0:3] = np.array(data[-index+4+n].split()[3:6]).astype(float)
            geoms.append(copy.deepcopy(geom)) 

    return geoms

def read_zpe(outfile):
    """Return the ZPE of the final harmonic analysis, if present."""
    with open(outfile) as f:
        for line in reversed(f.readlines()):
            if 'Zero-point correction=' in line:
                return float(line.split()[2])
            if 'Harmonic frequencies' in line:
                break
    return np.nan


def read_freq(outfile, atom):
    """
    Read the frequencies
    """

    with open(outfile) as f:
        lines = f.readlines()

    freq = []
    for line in lines:
        if 'Harmonic frequencies' in line:
            freq.clear()
        if line.lstrip().startswith('Frequencies -- '):
            freq.extend(map(float, line.split()[2:]))
    return freq if len(atom) > 1 else []


def read_convergence(outfile):
    """
    Check for the four YES.
    0: did not converge
    1: forces and displacements converged
    2: forces converged
    """

    with open(outfile) as f:
        lines = f.readlines()
        
    for n, line in enumerate(lines):
        if 'Item               Value     Threshold  Converged?' in line:
            if 'YES' in lines[n+1]:
                if 'YES' in lines[n+2]:
                    if 'YES' in lines[n+3]:
                        if 'YES' in lines[n+4]:
                            return 1
                    else:
                        return 2

    return 0  # will look through the whole file

def read_converged_geom_energy(outfile, mol):
    """
    Return the lowest energy geometry with converged forces during an optimization, with its energy
    """

    with open(outfile) as f:
        lines = f.readlines()
    
    msg1 = "Lowest energy point so far.  Saving SCF results."
    msg2 = "Optimization completed"
    

    for n, line in enumerate(reversed(lines)):
        if 'Item               Value     Threshold  Converged?' in line:
            if 'YES' in lines[len(lines)-n]:
                if 'YES' in lines[len(lines)-n+1]:
                    forces_converged = True
                else:
                    forces_converged = False
            else:
                forces_converged = False

            if forces_converged:
                if msg1 in lines[len(lines)-n+5] or\
                msg1 in lines[len(lines)-n+6] or\
                msg2 in lines[len(lines)-n+5] or\
                msg2 in lines[len(lines)-n+6] or\
                read_convergence(outfile) == 1:
                    geom = read_geom(outfile, mol, from_line=n)
                    e = read_energy(outfile, from_line=n)

                    return e, geom
            else:
                raise Exception('Forces are not converged for the lowest energy geometry.')
                
def read_lowest_geom_energy(outfile, mol):
    """
    Return the lowest energy geometry during an optimization, with its energy
    """

    with open(outfile) as f:
        lines = f.readlines()
    
    msg = "Lowest energy point so far.  Saving SCF results."

    geom = mol.positions

    for n, line in enumerate(reversed(lines)):
        if 'Item               Value     Threshold  Converged?' in line:
            if msg in lines[len(lines)-n+5] or msg in lines[len(lines)-n+6]:
                geom = read_geom(outfile, mol, from_line=n)
                e = read_energy(outfile, from_line=n)

                return e, geom


def read_bimol_retry_geom_energy(outfile, mol):
    """Keep actual coordinates when a bimolecular endpoint fails before SCF."""
    try:
        result = read_lowest_geom_energy(outfile, mol)
    except IndexError:
        result = None  # Gaussian stopped within its optimization summary.
    if result is not None:
        return result
    return read_energy(outfile), read_geom(outfile, mol, keep_input=True)


def constraint(mol, fix, change):
    """
    Convert constraints into ASE constraints.
    Angles are in degrees according to angles_deg and dihedrals_deg.
    Careful: atom indices in the fix and change lists start at 1
    """

    bonds = []
    angles = []
    dihedrals = []
    for fi in fix:
        if len(fi) == 2:
            bondlength = mol.get_distance(fi[0]-1, fi[1]-1)
            bonds.append([bondlength, [fi[0]-1, fi[1]-1]])
        if len(fi) == 3:
            angle = mol.get_angle(fi[0]-1, fi[1]-1, fi[2]-1)
            angles.append([angle, [fi[0]-1, fi[1]-1, fi[2]-1]])
        if len(fi) == 4:
            dihed = mol.get_dihedral(fi[0]-1, fi[1]-1, fi[2]-1, fi[3]-1)
            dihedrals.append([dihed, [fi[0]-1, fi[1]-1, fi[2]-1, fi[3]-1]])
    for ci in change:
        if len(ci) == 3:
            bondlength = ci[2]
            bonds.append([bondlength, [ci[0]-1, ci[1]-1]])
        if len(ci) == 4:
            angle = ci[3]
            angles.append([angle, [ci[0]-1, ci[1]-1, ci[2]-1]])
        if len(ci) == 5:
            dihed = ci[4]
            dihedrals.append([dihed, [ci[0]-1, ci[1]-1, ci[2]-1, ci[3]-1]])

    return bonds, angles, dihedrals


def read_hess(job, natom):
    """
    Read the hessian of a gaussian chk file
    """

    # initialize Hessian
    hess = np.zeros((3*natom, 3*natom))
    
    fchk = str(job) + '.fchk'
    chk = str(job) + '.chk'
    if os.path.exists(chk):
        # create the fchk file using formchk
        os.system('formchk ' + job + '.chk > /dev/null')
    
    with open(fchk) as f:
        lines = f.read().split('\n')
    
    nvals = 3 * natom * (3 * natom + 1) / 2

    for index, line in enumerate(reversed(lines)):
        if re.search('Cartesian Force Constants', line) != None:
            hess_flat = []
            n = 0
            while len(hess_flat) < nvals:
                hess_flat.extend([float(val) for val in lines[-index + n].split()])
                n += 1
            n = 0
            for i in range(3*natom):
                for j in range(i+1):
                    hess[i][j] = hess_flat[n]
                    hess[j][i] = hess_flat[n]
                    n += 1
            break
    return hess


def read_imag_mode(job, natom):
    """
    Read the imaginary normal mode displacements from a log file.
    Only for saddle points! It will read the firs normal mode
    for a well, but that's not very useful.
    """

    nmode = np.zeros([natom, 3])
    joblog = '{}.log'.format(job)
    with open(joblog) as f:
        lines = f.read().split('\n')
    
    for l, line in enumerate(lines):
        if line[:10] == '  Atom  AN':
            for n in range(natom):
                mm = lines[l + n + 1].split() 
                nmode[n][0] = float(mm[2])
                nmode[n][1] = float(mm[3])
                nmode[n][2] = float(mm[4])
            break

    return nmode


def read_all_irc_geoms(outfile):
    """Read only closed CURRENT STRUCTURE tables, skipping trial orientations."""
    frames = []
    atom = charge = mult = rows = None
    with open(outfile) as stream:
        for line in stream:
            if 'Charge =' in line and 'Multiplicity =' in line:
                charge, mult = line.split()[2:6:3]
            if 'CURRENT STRUCTURE' in line:
                rows = []
            elif rows is not None:
                if '-------' in line and rows:
                    numbers = np.array([r[0] for r in rows])
                    geom = np.array([r[1:] for r in rows])
                    if np.isfinite(geom).all() and (atom is None or np.array_equal(atom, numbers)):
                        atom = numbers
                        frames.append(geom)
                    rows = None
                    continue
                fields = line.split()
                if not rows and (not fields or not fields[0].isdigit()):
                    if 'orientation:' in line:
                        rows = None
                    continue
                try:
                    if len(fields) not in (5, 6) or int(fields[0]) != len(rows) + 1:
                        rows = None
                    else:
                        rows.append((int(fields[1]), *map(float, fields[-3:])))
                except ValueError:
                    rows = None
    return atom, np.asarray(frames) if frames else None, charge, mult


def irc_retry_kwargs(kwargs):
    """Recompute force constants for a failed corrector at the original TS."""
    result = kwargs.copy()
    opts = {keyword(opt): opt for opt in route_options(result['irc'])}
    if 'dvv' in opts:
        return result
    step = int(opts.pop('stepsize', 'StepSize=10').split('=')[1])
    cycles = int(opts.pop('maxcycle', 'MaxCycle=20').split('=')[1])
    for flag in ('rcfc', 'calcfc', 'restart'):
        opts.pop(flag, None)
    smaller = (-1 if step < 0 else 1) * max(1, abs(step) // 2)
    result['irc'] = ','.join([*opts.values(), 'CalcFC', f'StepSize={smaller}',
                              f'MaxCycle={max(100, cycles)}'])
    result.pop('geom', None)
    fresh_guess(result)
    return result


def write_irc_trajectory(outfile, destination):
    """Export available native IRC points without blocking endpoint recovery."""
    from ase import Atoms
    from ase.io import write
    try:
        atoms, geometries, _, _ = read_all_irc_geoms(outfile)
        if geometries is not None and len(geometries):
            write(destination, [Atoms(numbers=np.asarray(atoms, dtype=int), positions=geom)
                                for geom in geometries])
            return True
    except (OSError, ValueError, IndexError, TypeError) as error:
        logging.getLogger('KinBot').warning('Could not export IRC trajectory %s: %s', outfile, error)
    return False


def correct_kwargs(outfile, kwargs):
    """Return a changed optimizer only for the matching native failure."""
    from kinbot.utils import tail
    if 'opt' not in kwargs:
        return kwargs
    ending = tail(outfile, 15).lower()
    limit = 'error termination request processed by link 9999' in ending
    if not (limit or 'error in internal coordinate system' in ending):
        return kwargs
    result = kwargs.copy()
    options = route_options(kwargs['opt'])
    if limit and 'calcfc' in {keyword(opt) for opt in options}:
        options = ['CalcAll' if keyword(opt) == 'calcfc' else opt for opt in options]
        result.pop('freq', None)
    if not any(keyword(opt) in ('cartesian', 'modredundant', 'modredun') for opt in options):
        options.append('Cartesian')
    result['opt'] = ','.join(options)
    return result
