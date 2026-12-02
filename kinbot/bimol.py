"""Low-cost candidate generation and validation for bimolecular reactions.

Reaction families provide encounter geometries and formed/broken bond lists.
This module drives forming and breaking bonds, refines saddle candidates,
clusters equivalent candidates, validates unique representatives by L0 IRC,
and promotes validated structures to KinBot's normal L1 workflow.
"""

import ast
import copy
import hashlib
import json
import logging
import math
import shutil
import time
import traceback
from importlib import import_module
from pathlib import Path

import numpy as np
import rmsd
from ase import Atoms
from ase.constraints import ExternalForce
from ase.data import atomic_numbers, covalent_radii, vdw_radii
from ase.io import read, write
from ase.optimize import BFGS
from sella import IRC as SellaIRC
from sella import Sella

from kinbot.calculation import load_calculation_record, selected_calculation_job
from kinbot import constants, frequencies, geometry
from kinbot.stationary_pt import StationaryPoint


GOLDEN_ANGLE = math.pi * (3. - math.sqrt(5.))
logger = logging.getLogger('KinBot')
DEFAULTS = {
    'sequential': True,
    'pose_angles': [0., 20., 40., 60.],
    'pose_azimuths': 4,
    'max_poses': 16,
    'encounter_extra_distance': constants.BIMOL_EXTRA_DISTANCE,
    'collision_scale': .7,
    'force_max': 3.,
    'force_levels': 31,
    'force_bisections': 5,
    'break_scale': 1.,
    'form_scale': 1.,
    'path_fmax': .1,
    'path_steps': 80,
    'max_candidates': 4,
    'candidate_rmsd': .08,
    'irc_fmax': .01,
    'irc_steps': 100,
    'endpoint_fmax': .03,
    'endpoint_steps': 300,
}


def same_stereopath(first, second):
    """Compare bimolecular reaction-site classes during candidate clustering.

    These labels describe the enumerated abstraction sites. The shared TS
    pathway metadata additionally protects configurations during refinement.
    """
    return (getattr(first, 'stereopath_id', None)
            == getattr(second, 'stereopath_id', None))


def search_job(name, attempt=0, sequential=False):
    """Return the L0 candidate-search job label for a reaction channel."""
    suffix = '_sequential' if sequential else ''
    suffix += f'_try{attempt:04d}' if attempt else ''
    return str(Path('bimol', name, f'{name}_bimol_guess{suffix}'))


def validation_job(directory):
    """Return the L0 IRC-validation job label for a unique candidate."""
    directory = Path(directory)
    return str(directory / f'{directory.name}_bimol_irc')


def validate_search_kwargs(kwargs):
    """Validate user overrides for the bimolecular search."""
    unknown = set(kwargs) - set(DEFAULTS)
    if unknown:
        raise ValueError(f'Unknown bimol_search_kwargs: {sorted(unknown)}')
    settings = DEFAULTS.copy()
    settings.update(kwargs)
    if not isinstance(settings['sequential'], bool):
        raise ValueError('bimol_search_kwargs.sequential must be true or false.')
    if type(settings['max_poses']) is not int or settings['max_poses'] < 1:
        raise ValueError('bimol_search_kwargs.max_poses must be a positive integer.')
    positive = [key for key in DEFAULTS if key not in {'pose_angles', 'sequential'}]
    if any(settings[key] <= 0 for key in positive):
        raise ValueError('Bimolecular search values must be positive.')
    if settings['force_levels'] < 2:
        raise ValueError('force_levels must be at least two.')
    if any(angle < 0 or angle > 180 for angle in settings['pose_angles']):
        raise ValueError('pose_angles must be between 0 and 180 degrees.')
    return settings


def _search_settings(overrides):
    overrides = overrides or {}
    settings = validate_search_kwargs({key: value
                                        for key, value in overrides.items()
                                        if key in DEFAULTS})
    settings.update({key: value for key, value in overrides.items()
                     if key not in DEFAULTS})
    return settings


def create_calculator(qc, module, calculator_class, kwargs, command, ppn,
                      model, task, device, compile_model=False):
    """Construct the configured ASE calculator inside a queued worker."""
    if qc == 'fc':
        from fairchem.core import FAIRChemCalculator
        from kinbot.fairchem_utils import load_predictor
        return FAIRChemCalculator(load_predictor(model, device, compile_model=compile_model),
                                  task_name=task)
    calculator_type = getattr(import_module(module), calculator_class)
    kwargs = kwargs.copy()
    if calculator_class == 'ORCA':
        from kinbot.ase_modules.calculators.orca import OrcaProfile
        kwargs['profile'] = OrcaProfile(command=kwargs['profile'])
    calculator = calculator_type(**kwargs)
    if qc == 'gauss':
        calculator.command = f'{command} < PREFIX.com > PREFIX.log'
    elif qc == 'qchem':
        calculator.command = (f'{command} -nt {ppn} -save '
                              'PREFIX.inp PREFIX.out PREFIX.sv')
    return calculator


def _json(path, data):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


def unit_vector(vector):
    vector = np.asarray(vector, dtype=float)
    norm = np.linalg.norm(vector)
    if norm < 1.e-12:
        raise ValueError('Cannot normalize a zero vector.')
    return geometry.unit_vector(vector)


def _perpendiculars(axis):
    axis = unit_vector(axis)
    trial = np.array([1., 0., 0.])
    if abs(np.dot(axis, trial)) > .8:
        trial = np.array([0., 1., 0.])
    first = unit_vector(np.cross(axis, trial))
    return first, unit_vector(np.cross(axis, first))


def rotate_between(source, target):
    source, target = unit_vector(source), unit_vector(target)
    cross = np.cross(source, target)
    dot = float(np.clip(np.dot(source, target), -1., 1.))
    if np.linalg.norm(cross) > 1.e-12:
        return geometry.rotation_matrix(cross, math.acos(dot))
    if dot > 0.:
        return np.eye(3)
    return geometry.rotation_matrix(_perpendiculars(source)[0], math.pi)


def open_directions(fragment, geom, center):
    """Return geometric open-valence directions at a KinBot radical center."""
    neighbors = np.flatnonzero(fragment.bond01[center])
    if not len(neighbors):
        return [np.array([0., 0., 1.])]
    vectors = [unit_vector(geom[index] - geom[center])
               for index in neighbors]
    if len(vectors) == 1:
        angle = math.radians(104.5 if fragment.atom[center] == 'O' else 109.47)
        return [unit_vector(math.cos(angle) * vectors[0]
                            + math.sin(angle)
                            * _perpendiculars(vectors[0])[0])]
    if len(vectors) == 2:
        direction = vectors[0] + vectors[1]
        if np.linalg.norm(direction) < 1.e-8:
            direction = _perpendiculars(vectors[0])[0]
        else:
            direction = -unit_vector(direction)
        return [direction, -direction]
    covariance = sum(np.outer(vector, vector) for vector in vectors)
    direction = np.linalg.eigh(covariance)[1][:, 0]
    return [direction, -direction]


def approach_directions(axis, settings):
    first, second = _perpendiculars(axis)
    for ring, angle in enumerate(settings['pose_angles']):
        count = 1 if abs(angle) < 1.e-8 else settings['pose_azimuths']
        theta = math.radians(angle)
        for azimuth in range(count):
            phi = 2. * math.pi * azimuth / count + ring * GOLDEN_ANGLE
            yield unit_vector(math.cos(theta) * axis + math.sin(theta)
                              * (math.cos(phi) * first
                                 + math.sin(phi) * second))


def _bond_limit(first, second):
    for key in (first + second, second + first):
        if key in constants.st_bond:
            return float(constants.st_bond[key])
    return float(1.2 * (covalent_radii[atomic_numbers[first]]
                        + covalent_radii[atomic_numbers[second]]))


def _bond_graph(atoms):
    return {(i, j) for i in range(len(atoms)) for j in range(i + 1, len(atoms))
            if atoms.get_distance(i, j) < _bond_limit(atoms[i].symbol,
                                                       atoms[j].symbol)}


def _expected_graphs(species, formed_bonds, broken_bonds):
    graph = set()
    shift = 0
    for fragment in (species.fragA, species.fragB):
        graph.update((i + shift, j + shift)
                     for i in range(fragment.natom)
                     for j in range(i + 1, fragment.natom)
                     if fragment.bond01[i][j])
        shift += fragment.natom
    product = graph.copy()
    for bond in broken_bonds:
        product.remove(tuple(sorted(bond)))
    product.update(tuple(sorted(bond)) for bond in formed_bonds)
    return graph, product


def _collision_free(atoms, size_a, formed_bonds, scale):
    intended = {tuple(sorted(bond)) for bond in formed_bonds}
    for i in range(size_a):
        for j in range(size_a, len(atoms)):
            if (i, j) in intended:
                continue
            radii = []
            for number in (atoms.numbers[i], atoms.numbers[j]):
                radius = vdw_radii[number]
                radii.append(radius if np.isfinite(radius)
                             else 1.5 * covalent_radii[number])
            if atoms.get_distance(i, j) < scale * sum(radii):
                return False
    return True


def _bias_constraints(strength, formed_bonds, broken_bonds, settings):
    constraints = [ExternalForce(*bond,
                                 strength * settings['break_scale'])
                   for bond in broken_bonds]
    constraints.extend(ExternalForce(*bond,
                                     -strength * settings['form_scale'])
                       for bond in formed_bonds)
    return constraints


def _distances(atoms, formed_bonds, broken_bonds):
    return {
        'formed': [float(atoms.get_distance(*bond)) for bond in formed_bonds],
        'broken': [float(atoms.get_distance(*bond)) for bond in broken_bonds],
    }


def _progress_milestone(atoms, reference, continuation=None):
    """Find a compact new contact or a stretched original bond, of any kind."""
    if continuation is not None:
        pair = continuation['bond']
        distance = atoms.get_distance(*pair)
        target = continuation['distance']
        reached = (distance <= target + 1.e-12 if continuation['kind'] == 'formed'
                   else distance >= target - 1.e-12)
        return dict(continuation, distance=distance) if reached else None
    original = _bond_graph(reference)
    for first in range(len(atoms)):
        for second in range(first + 1, len(atoms)):
            pair = (first, second)
            distance = atoms.get_distance(*pair)
            if pair in original:
                reached = distance >= 1.5 * reference.get_distance(*pair) - 1.e-12
                kind = 'broken'
            else:
                limit = sum(covalent_radii[atoms.numbers[i]] for i in pair) + .15
                reached = distance <= limit + 1.e-12
                kind = 'formed'
            if reached:
                return {'kind': kind, 'bond': list(pair), 'distance': distance}
    return None


def _trial(start, strength, formed_bonds, broken_bonds, calculator, settings,
           directory, reference=None, continuation=None):
    class MilestoneReached(RuntimeError):
        pass

    reference = start if reference is None else reference
    original = _bond_graph(reference)
    atoms = start.copy()
    atoms.calc = calculator
    atoms.set_constraint(_bias_constraints(
        strength, formed_bonds, broken_bonds, settings))
    frames = []
    first_change = None
    milestone = None

    def monitor():
        nonlocal first_change, milestone
        frame = atoms.copy()
        frame.set_constraint()
        frame.info.update({
            'force': strength,
            'energy': float(atoms.get_potential_energy(apply_constraint=False)),
        })
        frames.append(frame)
        if first_change is None and _bond_graph(atoms) != original:
            first_change = len(frames) - 1
        milestone = _progress_milestone(atoms, reference, continuation)
        if milestone is not None:
            raise MilestoneReached

    optimizer = BFGS(atoms, logfile=str(directory / 'opt.log'), maxstep=.05)
    optimizer.attach(monitor)
    try:
        converged = bool(optimizer.run(fmax=settings['path_fmax'],
                                       steps=settings['path_steps']))
    except MilestoneReached:
        converged = False
    record = {
        'force': strength,
        'energy': float(atoms.get_potential_energy(apply_constraint=False)),
        'distances': _distances(atoms, formed_bonds, broken_bonds),
        'state': 'changed' if _bond_graph(atoms) != original else 'reactant',
        'milestone': milestone,
        'converged': converged,
        'first_connectivity_change': first_change,
    }
    atoms.set_constraint()
    write(directory / 'path.xyz', frames)
    _json(directory / 'result.json', record)
    return {'force': strength, 'atoms': atoms.copy(), 'frames': frames,
            'milestone': milestone, 'first_change': first_change,
            'record': record}


def _tangent(frames, index):
    before = frames[max(0, index - 1)].positions
    after = frames[min(len(frames) - 1, index + 1)].positions
    return unit_vector((after - before).ravel())


def _force_path(encounter, formed_bonds, broken_bonds, calculator, settings,
                directory):
    directory.mkdir(parents=True, exist_ok=True)
    trials = []

    def run(start, force, phase, parent, continuation=None):
        trial_dir = directory / f'{len(trials) + 1:03d}_{phase}'
        trial_dir.mkdir(exist_ok=True)
        trial_settings = (dict(settings, path_steps=min(80, settings['path_steps']))
                          if continuation else settings)
        result = _trial(start, force, formed_bonds, broken_bonds, calculator,
                        trial_settings, trial_dir, reference=encounter,
                        **({'continuation': continuation} if continuation else {}))
        history = parent.get('history', [])
        frames = result['frames']
        if history and frames and np.array_equal(history[-1].positions, frames[0].positions):
            frames = frames[1:]
        result['history'] = history + frames
        trials.append(result)
        return result

    low = {'force': 0., 'atoms': encounter.copy(), 'frames': [],
           'milestone': None}
    high = None
    for force in np.linspace(0., settings['force_max'],
                             settings['force_levels'])[1:]:
        trial = run(low['atoms'], float(force), 'coarse', low)
        if trial.get('milestone') is not None:
            high = trial
            break
        low = trial
    if high is not None:
        for _ in range(settings['force_bisections']):
            force = .5 * (low['force'] + high['force'])
            trial = run(low['atoms'], force, 'bisect', low)
            if trial.get('milestone') is not None:
                high = trial
            else:
                low = trial

    # One probe for the selected path, not for every force or saved image.
    selected = high if high is not None else trials[-1]
    probe = None
    if high is not None:
        probe_dir = directory / 'minimum_check'
        probe_dir.mkdir(exist_ok=True)
        try:
            original_identity = _endpoint_configuration(encounter)
            expected = (_bond_graph(encounter), set(), formed_bonds, broken_bonds)
            probe, _ = _endpoint(selected['atoms'].copy(), calculator,
                dict(settings, endpoint_steps=min(50, settings['endpoint_steps'])),
                expected, probe_dir)
            identity = probe.get('configured_identity', {})
            changed_graph = ('bonds' in probe and
                {tuple(pair) for pair in probe['bonds']} != _bond_graph(encounter))
            different = (original_identity.get('status') == identity.get('status') == 'assigned'
                         and (original_identity['id'] != identity['id'] or changed_graph))
            probe['different_minimum'] = bool(probe['converged'] and different)
            probe['state'] = ('different_minimum' if probe['different_minimum'] else
                              'reactant' if probe['converged'] and not different
                              and identity.get('status') == 'assigned' else 'unresolved')
        except Exception:
            probe = {'converged': False, 'different_minimum': False,
                     'state': 'unresolved', 'traceback': traceback.format_exc()}
        _json(probe_dir / 'result.json', probe)
        if not probe['different_minimum']:
            milestone = selected['milestone']
            direction = -.15 if milestone['kind'] == 'formed' else .15
            continuation = dict(milestone, distance=milestone['distance'] + direction)
            increment = settings['force_max'] / (settings['force_levels'] - 1)
            force = min(settings['force_max'], selected['force'] + increment)
            selected = run(selected['atoms'], force, 'continue', selected, continuation)

    # A probe or a milestone does not decide whether a saddle may be searched.
    # Preserve maxima even when none of the force trials reached a milestone.
    peaks, anchors, bordering = [], [], []
    ordered = [selected] + [trial for trial in reversed(trials) if trial is not selected]
    for trial in ordered:
        frames = trial['history']
        if len(frames) < 2:
            continue

        def candidate(index, source):
            return {'atoms': frames[index].copy(), 'mode': _tangent(frames, index),
                    'source': source}

        energies = [frame.info['energy'] for frame in frames]
        original = _bond_graph(encounter)
        change = next((i for i, frame in enumerate(frames)
                       if _bond_graph(frame) != original), None)
        maxima = []
        for index in range(1, len(frames) - 1):
            if (energies[index] >= max(energies[index - 1], energies[index + 1])
                    and energies[index] > min(energies[index - 1], energies[index + 1])):
                maxima.append(index)
                peaks.append(candidate(index, 'energy_maximum'))
        if change is not None:
            before = [i for i in maxima if i < change]
            after = [i for i in maxima if i >= change]
            for index in before[-1:] + after[:1]:
                bordering.append(candidate(index, 'energy_maximum'))
        if change is not None:
            anchors.append(candidate(max(0, change - 1), 'pre_connectivity'))
        coordinate = [sum(frame.get_distance(*bond) for bond in broken_bonds)
                      - sum(frame.get_distance(*bond) for bond in formed_bonds)
                      for frame in frames]
        anchors.append(candidate(int(np.argmax(np.abs(np.diff(coordinate)))),
                                 'pre_discontinuity'))
        anchors.append(candidate(len(frames) - 1, 'force_endpoint'))
    # Start with the bond-change geometry. Approach-energy maxima can occur
    # before H transfer and waste a full saddle search on a distant guess.
    contacts = [item for item in anchors if item['source'] == 'pre_connectivity']
    raw = contacts[:1] + bordering[:2] + peaks + anchors
    candidates = []
    for candidate in raw:
        if all(rmsd.kabsch_rmsd(candidate['atoms'].positions, kept['atoms'].positions,
                             translate=True) >= settings['candidate_rmsd']
               for kept in candidates):
            candidates.append(candidate)
        if len(candidates) == settings['max_candidates']:
            break
    metadata = {
        'status': 'candidates generated' if candidates else 'no usable force path',
        'critical_force': [low['force'], high['force']] if high is not None else None,
        'trials': [trial['record'] for trial in trials],
        'minimum_check': probe,
        'candidates': [candidate['source'] for candidate in candidates],
    }
    _json(directory / 'path.json', metadata)
    return candidates, metadata


def _endpoint_point(atoms):
    point = StationaryPoint('l0_endpoint', atoms.info['charge'], atoms.info['spin'],
                            atom=atoms.get_chemical_symbols(), geom=atoms.positions)
    for key in ('isotopes', 'formal_charges'):
        if key in atoms.info:
            setattr(point, key, list(atoms.info[key]))
    point.characterize()
    return point


def _endpoint_graph(atoms):
    """Keep validated C-H-C bridges when classifying relaxed cation endpoints."""
    if atoms.info.get('charge', 0) > 0 and 'spin' in atoms.info:
        try:
            point = _endpoint_point(atoms)
            if point.hydrogen_bridges:
                return {(i, j) for i in range(point.natom)
                        for j in range(i + 1, point.natom) if point.bond01[i, j]}
        except (ValueError, RuntimeError, KeyError):
            pass
    # The force search still uses its original distance-based graph. Only
    # relaxed endpoints can be interpreted as positive-ion minima here.
    return _bond_graph(atoms)


def _endpoint_configuration(atoms):
    """Record the supplied total charge/spin without guessing fragment states."""
    from kinbot.stereo_identity import canonical_identity
    if 'charge' not in atoms.info or 'spin' not in atoms.info:
        return {'status': 'unavailable', 'reason': 'endpoint total charge/spin not supplied'}
    try:
        return canonical_identity(_endpoint_point(atoms))
    except (ValueError, RuntimeError, KeyError) as error:
        return {'status': 'unsupported', 'reason': str(error)}


def _endpoint(atoms, calculator, settings, expected, directory):
    atoms = atoms.copy()
    atoms.calc = calculator
    optimizer = Sella(atoms, order=0, internal=False,
                      trajectory=str(directory / 'opt.traj'),
                      logfile=str(directory / 'opt.log'))
    error = None
    try:
        converged = bool(optimizer.run(
            fmax=settings['endpoint_fmax'],
            steps=settings['endpoint_steps']))
    except (RuntimeError, ValueError) as exc:
        converged = False
        error = str(exc)
    graph = _endpoint_graph(atoms)
    state = 'reactant' if graph == expected[0] else (
        'product' if graph == expected[1] else 'unexpected')
    write(directory / 'endpoint.xyz', atoms, format='xyz')
    result = {
        'converged': converged,
        'state': state,
        'bonds': [list(bond) for bond in sorted(graph)],
        'distances': _distances(atoms, expected[2], expected[3]),
        'geometry_angstrom': atoms.positions.tolist(),
        'configured_identity': _endpoint_configuration(atoms),
    }
    if error:
        result['error'] = error
    return result, atoms


def _refine_candidate(candidate, charge, mult, calculator, settings,
                      directory):
    directory.mkdir(parents=True, exist_ok=True)
    atoms = candidate['atoms'].copy()
    atoms.info.update({'charge': charge, 'spin': mult})
    atoms.calc = calculator
    optimizer = Sella(atoms, order=1, internal=False,
                      trajectory=str(directory / 'sella.traj'),
                      logfile=str(directory / 'sella.log'))
    # Sella currently expects v0 in its projected free-coordinate basis.
    optimizer.pes.v0 = (unit_vector(candidate['mode'])
                        @ optimizer.pes.get_Ufree())
    error = None
    try:
        converged = bool(optimizer.run(
            fmax=settings.get('sella_fmax', .005),
            steps=settings.get('sella_steps', 300)))
    except (RuntimeError, ValueError) as exc:
        converged = False
        error = str(exc)
    result = {'converged': converged, 'saddle': False}
    if error:
        result['error'] = error
    if converged:
        optimizer.pes.diag()
        free = optimizer.pes.get_Ufree()
        projected = optimizer.pes.get_HL_projected(free)
        result['sella_order'] = int(np.count_nonzero(projected.evals < 0.))
        if result['sella_order'] == 1:
            result['energy'] = float(atoms.get_potential_energy())
            result['saddle'] = True
    write(directory / 'candidate.xyz', atoms, format='xyz')
    _json(directory / 'result.json', result)
    return result, atoms


_REACTION_FIELDS = ('reac_type', 'reac_inst', 'reac_step', 'reac_scan_energy',
                    'reac_ts_done', 'reac_ts_geom', 'reac_ts_freq', 'reac_name', 'reac_obj')
