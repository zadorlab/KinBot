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


_REACTION_FIELDS = ('reac_type', 'reac_inst', 'reac_step', 'reac_scan_energy',
                    'reac_ts_done', 'reac_ts_geom', 'reac_ts_freq', 'reac_name', 'reac_obj')
