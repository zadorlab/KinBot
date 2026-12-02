"""Canonical reaction network for bimolecular KinBot searches."""

import hashlib
import copy
import json
import logging
import shutil
import tempfile
from pathlib import Path

import networkx as nx
import numpy as np
from kinbot.stereo_identity import canonical_identity
import rmsd
from ase import Atoms
from ase.io import write

from kinbot import constants, kb_path
from kinbot.bimol import same_stereopath
from kinbot.thermochemistry import thermochemistry_evidence, json_record
from kinbot.counting_contract import site_counting
from kinbot.reaction_path import compare_pathways, reaction_path_id


def _digest(value):
    return hashlib.sha1(value.encode()).hexdigest()[:10]


def unique_observation_id(base, used):
    """Allocate a technical ID; coarse/hash identity is never proof of a basin."""
    value, suffix = base, 2
    while value in used:
        value = f'{base}_{suffix}'
        suffix += 1
    used.add(value)
    return value


def _atomic_text(path, value):
    """Replace one text artifact only after its complete contents are ready."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
                mode='w', dir=path.parent,
                prefix=f'.{path.name}.', delete=False) as handle:
            handle.write(value)
            temporary = Path(handle.name)
        temporary.replace(path)
    except Exception:
        if temporary is not None and temporary.exists():
            temporary.unlink()
        raise


def _graph(species):
    """Build a graph using KinBot's characterized chemical information."""
    graph = nx.Graph()
    for index, element in enumerate(species.atom):
        radicals = tuple(sorted(
            int(radical_pattern[index])
            for radical_pattern in getattr(species, 'rads', [])
        ))
        graph.add_node(
            index, element=str(element),
            atomid=int(species.atomid[index]), radicals=radicals)
    for first in range(species.natom):
        for second in range(first):
            if not species.bond01[first][second]:
                continue
            orders = {int(matrix[first][second])
                      for matrix in getattr(species, 'bonds', [])
                      if matrix[first][second]}
            if species.bond[first][second]:
                orders.add(int(species.bond[first][second]))
            graph.add_edge(first, second, orders=tuple(sorted(orders)))
    return graph


def symmetry_rmsd(first, second, first_geom=None, second_geom=None,
                  first_instance=None, second_instance=None,
                  allow_reflection=True):
    """Return the lowest RMSD over graph automorphisms and reflections."""
    if (first.natom != second.natom or first.charge != second.charge
            or first.mult != second.mult):
        return np.inf
    if first_instance is not None and (second_instance is None
            or len(first_instance) != len(second_instance)):
        return np.inf
    left = first.geom if first_geom is None else np.asarray(first_geom)
    right = second.geom if second_geom is None else np.asarray(second_geom)
    matcher = nx.algorithms.isomorphism.GraphMatcher(
        _graph(first), _graph(second),
        node_match=lambda a, b: (
            a['element'] == b['element']
            and a['atomid'] == b['atomid']
            and a['radicals'] == b['radicals']),
        edge_match=lambda a, b: a['orders'] == b['orders'])
    best = np.inf
    for mapping in matcher.isomorphisms_iter():
        if first_instance is not None and any(
                mapping[a] != b
                for a, b in zip(first_instance, second_instance)):
            continue
        reordered = np.asarray([right[mapping[i]]
                                for i in range(first.natom)])
        value = rmsd.kabsch_rmsd(left, reordered, translate=True)
        if allow_reflection:
            value = min(value, rmsd.kabsch_rmsd(
                left, reordered * [-1., 1., 1.], translate=True))
        best = min(best, value)
        if best < 1.e-5:
            break
    return best


def geometry_signature(species, geom=None):
    geom = species.geom if geom is None else np.asarray(geom)
    distances = []
    for first in range(species.natom):
        for second in range(first):
            pair = ''.join(sorted((str(species.atom[first]),
                                   str(species.atom[second]))))
            distances.append((pair, round(float(np.linalg.norm(
                geom[first] - geom[second])), 2)))
    return _digest(json.dumps(sorted(distances)))


def _species_data(species):
    if getattr(species, 'bimol_reactant_only', False):
        species = copy.copy(species)
        species.bimol_reactant_only = False
    data = {
        'atom': [str(atom) for atom in species.atom],
        'geometry': np.asarray(species.geom).tolist(),
        'energy': float(species.energy),
        'zpe': float(species.zpe),
        'frequencies': [float(freq) for freq in
                        getattr(species, 'reduced_freqs', [])],
        'charge': int(species.charge),
        'mult': int(species.mult),
        'name': str(species.name),
        'chemid': str(species.chemid),
        'bond': np.asarray(species.bond).tolist(),
        # Legacy fields above retain their values; units are local to this
        # stationary-point record, not the network's relative kcal/mol scale.
        'energy_unit': 'hartree', 'geometry_unit': 'angstrom',
        'frequency_unit': 'cm^-1',
        'frequencies_semantics': 'thermochemical frequencies after any HIR projection',
        'thermochemistry': thermochemistry_evidence(species),
    }
    for attribute in ('sigma_ext', 'nopt', 'optical_isomers',
                      'proper_mirror_rmsd'):
        value = getattr(species, attribute, None)
        if value is not None and value != -1:
            data[attribute] = (int(value) if attribute in {
                'nopt', 'optical_isomers'} else float(value))
    data['stereochemical_identity'] = canonical_identity(species)
    if hasattr(species, 'conformer_symmetry'):
        data['conformer_symmetry'] = species.conformer_symmetry
    return json_record(data)
