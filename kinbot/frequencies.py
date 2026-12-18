import os
import shutil
import logging
import numpy as np
from ase.data import atomic_numbers, covalent_radii
from ase import Atoms, units
from ase.vibrations import Vibrations

from kinbot import constants
from kinbot import geometry
from kinbot.stationary_pt import StationaryPoint
from kinbot.constants import EVtoHARTREE
from kinbot.calculation import geometry_reference, array_fingerprint

logger = logging.getLogger('KinBot')

# Linearity is decided in get_frequencies by three gates (see assess_linearity):
#  1. every bond angle lies within LINEAR_ANGLE_TOLERANCE degrees of 180, which
#     is what an optimiser without symmetry constraints leaves behind;
#  2. the curvature of the Hessian along the rigid rotation about the
#     molecular axis, expressed as a wavenumber, exceeds LINEAR_AXIS_MODE_MIN.
#     For a molecule whose minimum is linear that curvature is the second
#     component of the degenerate bend (hundreds of cm-1); for a molecule whose
#     minimum is genuinely bent it is a free rotation (zero);
#  3. it also exceeds LINEAR_AXIS_MODE_NOISE_FACTOR times the residual
#     curvature of the other five rigid-body motions, i.e. the noise of that
#     particular Hessian.
# A geometry is never modified; a linearised copy is used for the rigid-body
# vectors here and for the MESS geometry block, so MESS's own linearity test
# reaches the same conclusion.
LINEAR_ANGLE_TOLERANCE = 2.0
# MESS decides the rotational dimension itself from the geometry it is given:
# linear when I_min/I_mid < 1e-5 (libmess model.cc, RigidRotor). KinBot's
# decision above is stricter about a bent minimum, so a species can be
# non-linear for KinBot yet linear for MESS; MESS.rotor_core_line handles it.
MESS_LINEAR_MOMENT_RATIO = 1.e-5
# h / (8 pi^2 c) in cm-1 amu Angstrom^2: B = ROTATIONAL_CONSTANT_FACTOR / I
ROTATIONAL_CONSTANT_FACTOR = 16.857629
LINEAR_AXIS_MODE_MIN = 50.
LINEAR_AXIS_MODE_NOISE_FACTOR = 3.


def max_bend_deviation(geom, bond):
    """Largest deviation (degrees) of any bond angle a-b-c from 180."""
    geom = np.asarray(geom, dtype=float)
    natom = len(geom)
    worst = 0.
    for b in range(natom):
        neighbours = [i for i in range(natom) if i != b and bond[b][i] > 0]
        for k, a in enumerate(neighbours):
            for c in neighbours[k + 1:]:
                u = geom[a] - geom[b]
                v = geom[c] - geom[b]
                cosine = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
                worst = max(worst, 180. - np.degrees(np.arccos(np.clip(cosine, -1., 1.))))
    return worst


def moment_ratio(geom, atom):
    """I_min / I_mid of the principal moments of inertia; MESS's linearity measure."""
    moments = geometry.get_moments_of_inertia(np.asarray(geom, dtype=float), atom)[0]
    return moments[0] / moments[1] if moments[1] > 0. else 0.


def rotational_constants(geom, atom):
    """Rotational constants in cm-1 from the principal moments (amu Angstrom^2)."""
    geom = np.asarray(geom, dtype=float)
    _, rotations = rigid_body_vectors(geom - geometry.get_center_of_mass(geom, atom), atom)
    moments = [r @ r for r in rotations]
    return [ROTATIONAL_CONSTANT_FACTOR / m if m else np.inf for m in moments]


def linearize(geom, atom):
    """Copy of geom with every atom projected onto the principal axis with the
    smallest moment of inertia. The input array is not modified."""
    geom = np.asarray(geom, dtype=float)
    com = geometry.get_center_of_mass(geom, atom)
    axis = geometry.get_moments_of_inertia(geom - com, atom)[1][0]
    axis = axis / np.linalg.norm(axis)
    return com + np.outer(np.dot(geom - com, axis), axis)


def rigid_body_vectors(geom, atom):
    """Mass-weighted translation vectors (normalised) and rotation vectors
    (unnormalised; their norms are the square roots of the principal moments)
    for a geometry centred on its centre of mass."""
    natom = len(atom)
    masses = np.array([constants.exact_mass[at] for at in atom])
    tvecs = np.kron(np.sqrt(masses / masses.sum()), np.eye(3))
    if natom == 1:
        # Centering an atom can leave a roundoff-sized displacement.
        return tvecs, [np.zeros(3) for _ in range(3)]
    I = geometry.get_moments_of_inertia(geom, atom)[1]
    P = np.dot(geom, I.T)
    D = np.zeros((natom, 3, 3))
    for i, Pi in enumerate(P):
        D[i] = np.cross(Pi, I.T) * np.sqrt(constants.exact_mass[atom[i]])
    # Squared rotation norms give the principal moments without cancellation
    # in a tiny eigenvalue. Projection and MESS must drop the same axis.
    rotations = D.transpose(2, 0, 1).reshape(3, -1)
    moments = np.sum(rotations**2, axis=1)
    rotations[moments <= 3 * np.finfo(float).eps * max(moments)] = 0.
    return tvecs, list(rotations)


def external_vectors(geom, atom):
    """Unit translations and resolvable rotations of a centred geometry."""
    translations, rotations = rigid_body_vectors(geom, atom)
    return list(translations) + [r / np.linalg.norm(r) for r in rotations if r.any()]


def assess_linearity(species, hess_mw, geom):
    """Three-gate linearity decision; see the module constants.

    geom must be centred on the centre of mass and hess_mw mass-weighted and
    symmetric, as prepared in get_frequencies. Returns a dict with 'linear'
    and the diagnostics behind the decision.
    """
    natom = len(species.atom)
    result = {'linear': False, 'angle_deviation': 0., 'axis_mode': None,
              'noise_floor': None, 'reason': ''}
    if natom < 3:
        result.update(linear=(natom == 2), reason='diatomic' if natom == 2 else 'atom')
        return result
    deviation = max_bend_deviation(geom, species.bond)
    result['angle_deviation'] = deviation
    if deviation > LINEAR_ANGLE_TOLERANCE:
        result['reason'] = f'bond angles deviate up to {deviation:.1f} degrees from 180'
        return result
    tvecs, rotations = rigid_body_vectors(geom, species.atom)
    norms = [np.linalg.norm(r) for r in rotations]
    k_axis = int(np.argmin(norms))
    if norms[k_axis] == 0.:
        result.update(linear=True, axis_mode=np.inf, noise_floor=0.,
                      reason='numerically linear geometry')
        return result
    others = list(tvecs) + [rotations[k] / norms[k] for k in range(3) if k != k_axis]
    v = rotations[k_axis] / norms[k_axis]
    for b in others:
        v = v - np.dot(v, b) * b
    v /= np.linalg.norm(v)
    axis_mode = convert_to_wavenumbers(v @ hess_mw @ v)
    noise = max(abs(convert_to_wavenumbers(b @ hess_mw @ b)) for b in others)
    result.update(axis_mode=axis_mode, noise_floor=noise)
    if axis_mode > max(LINEAR_AXIS_MODE_MIN, LINEAR_AXIS_MODE_NOISE_FACTOR * noise):
        result.update(linear=True, reason=(
            f'curvature along the axis rotation is a vibration ({axis_mode:.0f} cm-1, '
            f'rigid-body noise {noise:.0f} cm-1)'))
    else:
        result['reason'] = (f'curvature along the axis rotation is {axis_mode:.0f} cm-1 '
                            f'(rigid-body noise {noise:.0f} cm-1): a free rotation, so the '
                            'minimum is bent')
    return result


def thermochemical_frequencies(raw, wellorts=0, imagfreq_threshold=50.):
    """Copy modes and apply KinBot's accepted small-imaginary correction.

    The first saddle mode remains the reaction coordinate. This prepares
    thermochemical data; it does not validate or change the raw calculation.
    """
    result = [float(value) for value in raw]
    for index in range(int(bool(wellorts)), len(result)):
        if -imagfreq_threshold <= result[index] < 0.:
            result[index] *= -1.
    return result


def _projected_frequencies(hessian, constraints):
    """Diagonalize only the complement of the mass-weighted constraints."""
    _, singular, basis = np.linalg.svd(constraints, full_matrices=True)
    cutoff = np.finfo(float).eps * len(hessian) * singular[0]
    if np.count_nonzero(singular > cutoff) != len(constraints):
        raise np.linalg.LinAlgError('Linearly dependent translation, rotation or rotor vectors')
    vibrations = basis[len(constraints):]
    values = np.linalg.eigvalsh(vibrations @ hessian @ vibrations.T)
    return [convert_to_wavenumbers(value) for value in values]


def get_frequencies(species, hess, geom, checkdist=0, massweighted=False):
    """Return harmonic and rotor-reduced frequencies in cm⁻¹.

    The Hessian is in hartree/bohr², optionally mass-weighted in amu.
    Set checkdist to restrict rotor partitions to strongly bonded atoms.
    """
    reference = geometry_reference(species, geom)
    reference['dihedrals'] = [list(map(int, rotor)) for rotor in species.dihed]
    reference['hessian_sha256'] = None if hess is None else array_fingerprint(hess)
    reference['hessian_source_job'] = getattr(species, 'hessian_source_job', None)
    reference['hessian_massweighted'] = bool(massweighted)
    reference['hessian_unit'] = ('hartree / (bohr^2 * amu)' if massweighted
                                 else 'hartree / bohr^2')
    atom = species.atom
    natom = species.natom

    hir = getattr(species, 'hir', None)
    if hir is not None:
        hir.projection_status = []
    if natom == 1:
        species.rotor_projection = {
            'method': 'atomic_no_vibrations', 'reference': reference,
            'external_rank': 3, 'internal_rank': 0, 'rotors': [],
        }
        return [], []

    masses = np.repeat([constants.exact_mass[at] for at in atom], 3)

    # Translate molecule's center of mass to (0, 0, 0)
    geom = geom - geometry.get_center_of_mass(geom, atom)

    # Mass-weight the hessian
    hess = np.asarray(hess)
    if not massweighted:
        # Cannot use /= on immutable arrays read from db. (Sella)
        hess = hess / np.sqrt(np.outer(masses, masses))
    # Average numerical noise in the two triangles before projection.
    hess = 0.5 * (hess + hess.T)

    # A linear molecule keeps both components of the degenerate bend.
    verdict = assess_linearity(species, hess, geom)
    if natom >= 3:
        name = getattr(species, 'name', '')
        if verdict['linear']:
            logger.info(f'{name}: treated as a linear rotor, 3N-5 frequencies '
                        f'(max bend deviation {verdict["angle_deviation"]:.2f} deg; '
                        f'{verdict["reason"]}).')
        elif verdict['angle_deviation'] <= 10.:
            logger.warning(f'{name}: geometry is within {verdict["angle_deviation"]:.1f} deg '
                           f'of linear but is treated as non-linear ({verdict["reason"]}). '
                           'If this species is linear, tighten the optimisation.')
    if verdict['linear']:
        geom = linearize(geom, atom)
    external = external_vectors(geom, atom)
    freqs = _projected_frequencies(hess, external)

    internal = []
    evidence = []
    for rotor, rot in enumerate(species.dihed):
        if hir is not None and not hir.is_valid_rotor(rotor):
            evidence.append({'rotor_index': rotor, 'projected': False,
                             'reason': hir.invalid_rotor_reason(rotor)})
            continue
        if skip_rotor(species.name, rot) == 1:
            evidence.append({'rotor_index': rotor, 'projected': False,
                             'reason': 'rotor excluded for this stationary point'})
            continue

        l1, l2 = partition(species, rot, natom, checkdist=checkdist)
        # Construct the physical rotation in Cartesian coordinates. Weight
        # the displacement afterwards: differences of mass-weighted atom
        # positions do not describe rotation about the actual bond axis.
        axis = geom[rot[1]] - geom[rot[2]]
        length = np.linalg.norm(axis)
        if not length:
            raise np.linalg.LinAlgError(f'Rotor {rotor} has coincident axis atoms')
        tangent = np.cross(geom - geom[rot[2]], axis / length)
        tangent[np.linalg.norm(tangent, axis=1) <= 1.e-6] = 0.
        signs = np.zeros(natom)
        signs[l2] = -1.
        signs[l1] = 1.
        displacement = (signs[:, None] * tangent).ravel() * np.sqrt(masses)
        norm = np.linalg.norm(displacement)
        if not norm:
            raise np.linalg.LinAlgError(f'Rotor {rotor} has no rotational displacement')
        internal.append(displacement / norm)
        evidence.append({'rotor_index': rotor, 'projected': True, 'reason': None})

    reduced_freqs = _projected_frequencies(hess, external + internal) if internal else freqs.copy()
    species.rotor_projection = {
        'method': 'mass_weighted_cartesian_tangent_svd',
        'reference': reference, 'external_rank': len(external),
        'internal_rank': len(internal), 'rotors': evidence,
    }
    if hir is not None:
        hir.projection_status = evidence
    return freqs, reduced_freqs


def convert_to_wavenumbers(val):
    """
    Convert an eigenvalue in Hartree * bohr^-2 * amu^-1
    to a frequency in wavenumbers
    """
    denominator = 2. * np.pi * constants.SPEEDofLIGHT * constants.BOHRtoCM
    if val < 0.:
        fr = -np.sqrt(-val / constants.MEtoAMU) / denominator
    else:
        fr = np.sqrt(val / constants.MEtoAMU) / denominator

    return fr


def partition(species, rotor, natom, checkdist=0):
    l1 = [rotor[1]]
    forbidden = [rotor[2]]
    visited = [rotor[1], rotor[2]]
    get_neighbors(rotor[1], visited, forbidden, l1, species, natom, checkdist)
    if checkdist == 0:
        return l1, [x for x in range(natom) if x not in l1]
    else:
        l2 =[rotor[2]]
        forbidden = [rotor[1]]
        visited = [rotor[1], rotor[2]]
        get_neighbors(rotor[2], visited, forbidden, l2, species, natom, checkdist)
        return l1, l2


def get_neighbors(ati, visited, forbidden, division, species, natom, checkdist):
    for atj in range(natom):
        if atj not in visited and atj not in forbidden:
            if species.bond[atj, ati] > 0:
                if checkdist == 0:
                    division.append(atj)
                    visited.append(atj)
                    get_neighbors(atj, visited, forbidden, division, species, natom, checkdist)
                else:
                    try:
                        cutoff = constants.st_bond[''.join(sorted(species.atom[atj] + species.atom[ati]))]
                    except KeyError:
                        cutoff = 1.2 * (covalent_radii[atomic_numbers[species.atom[ati]]]
                                        + covalent_radii[atomic_numbers[species.atom[atj]]])
                    if species.dist[atj, ati] < cutoff:
                        division.append(atj)
                        visited.append(atj)
                        get_neighbors(atj, visited, forbidden, division, species, natom, checkdist)


def skip_rotor(name, rot):
    if 'prod' in name:
        return 1
    return 0


def calc_vibrations(mol, label):
    # this is a frequency calculator when ASE is used
    mol.calc.label = f'{label}_vib'
    if 'chk' in mol.calc.parameters:
        del mol.calc.parameters['chk']
    from kinbot.ase_modules.calculators.gaussian import Gaussian
    if isinstance(mol.calc, Gaussian):
        from kinbot.gaussian_input import fresh_guess
        fresh_guess(mol.calc.parameters)
    # Compute frequencies in a separate temporary directory to avoid
    # conflicts accessing the cache in parallel calculations.
    if not os.path.isdir(f'{label}_vib'):
        os.mkdir(f'{label}_vib')
    init_dir = os.getcwd()
    os.chdir(f'{label}_vib')
    try:
        if os.path.isdir('vib'):
            shutil.rmtree('vib')
        vib = Vibrations(mol)
        vib.run()
        vib.write_jmol()
        # Use kinbot frequencies to avoid mixing low vib frequencies with
        # the values associated with external rotations.
        _ = vib.get_frequencies()
        hessian = vib.H / 97.17370087
        st_pt = StationaryPoint.from_ase_atoms(mol)
        st_pt.characterize()
    except Exception:
        return None, None, None
    finally:
        os.chdir(init_dir)
    # Invalid constraints are model errors, not a failed force calculation.
    freqs, _ = get_frequencies(st_pt, hessian, st_pt.geom)
    # The zero-point energy comes from the same projected frequencies.
    # ASE's own value also counts the residual translations and
    # rotations of the finite-difference Hessian whenever they are real.
    if not np.all(np.isfinite(freqs)):
        # NaN compares false with zero and would be dropped from the sum.
        raise ValueError(f'{label}: non-finite projected frequencies; no zero-point energy.')
    zpe = 0.5 * sum(f for f in freqs if f > 0.) * units.invcm * EVtoHARTREE
    return freqs, zpe, hessian


def checked_frequencies(natom, frequencies, zpe):
    """Require a complete linear or nonlinear spectrum with its own finite ZPE."""
    values = np.asarray(frequencies, dtype=float)
    counts = (0,) if natom == 1 else (1,) if natom == 2 else (3 * natom - 6, 3 * natom - 5)
    if (values.ndim != 1 or values.size not in counts or not np.isfinite(values).all()
            or zpe is None or not np.isfinite(zpe)):
        raise ValueError('Incomplete or nonfinite vibrational analysis')
    return values


def profile_vibrations(mol, label, mode='auto'):
    """Evaluate frequencies on the same calculator as the optimization.

    Gaussian can provide a native Hessian after Sella; other force-based
    calculations retain KinBot's existing finite-difference implementation.
    The native Hessian is read from the checkpoint by QuantumChemistry later.
    """
    if mode != 'native_hessian':
        return calc_vibrations(mol, os.path.basename(label))
    from kinbot.ase_modules.calculators.gaussian import Gaussian
    from kinbot import reader_gauss
    from kinbot.utils import iowait
    if not isinstance(mol.calc, Gaussian):
        raise ValueError('Native Hessians after Sella require Gaussian.')
    from kinbot.gaussian_input import fresh_guess
    kwargs = {key: value for key, value in mol.calc.parameters.items()
              if key.lower() not in {'force', 'opt', 'geom', 'symm', 'symmetry', 'nosymm', 'nosymmetry'}}
    fresh_guess(kwargs)
    kwargs.update(freq='', symmetry='PG=C1', chk=os.path.basename(label))
    mol.calc = Gaussian(label=label, command=mol.calc.command, **kwargs)
    mol.get_potential_energy()
    iowait(label + '.log', 'gauss')
    return (reader_gauss.read_freq(label + '.log', mol.get_chemical_symbols()),
            reader_gauss.read_zpe(label + '.log'), None)
