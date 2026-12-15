"""Select a calculated rotor potential only for its own well conformer."""
import hashlib
import json
from pathlib import Path
import re
import numpy as np
import networkx as nx

from kinbot.molecular_symmetry import proper_rmsd


def theory_key(provenance):
    values = tuple((provenance or {}).get(k) for k in ('backend', 'method', 'basis', 'level'))
    profile = (provenance or {}).get('theory_profile')
    if not profile and (not (values[0] and values[1]) or values[0] == 'orca'):
        return None
    return hashlib.sha256(json.dumps([values, profile], sort_keys=True).encode()).hexdigest()


def same_well_geometry(atoms_a, a, atoms_b, b, *, mirror=False, tolerance=.05):
    """Compare all atoms after a proper rotation and permitted atom exchanges."""
    if sorted(atoms_a) != sorted(atoms_b):
        return False
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if (a.shape != (len(atoms_a), 3) or b.shape != a.shape or not len(a)
            or not np.isfinite(a).all() or not np.isfinite(b).all()):
        return False
    if mirror:
        b = b * [-1., 1., 1.]
    if list(atoms_a) == list(atoms_b) and proper_rmsd(a, b) <= tolerance:
        return True

    def graph(atoms, xyz):
        g = nx.Graph()
        for i, atom in enumerate(atoms):
            g.add_node(i, atom=atom)
            for j in range(i):
                g.add_edge(i, j, distance=np.linalg.norm(xyz[i] - xyz[j]))
        return g

    bound = 2 * np.sqrt(len(a)) * tolerance
    matcher = nx.isomorphism.GraphMatcher(graph(atoms_a, a), graph(atoms_b, b),
        node_match=lambda x, y: x['atom'] == y['atom'],
        edge_match=lambda x, y: abs(x['distance'] - y['distance']) <= bound)
    return any(proper_rmsd(a, b[[mapping[i] for i in range(len(a))]]) <= tolerance
               for mapping in matcher.isomorphisms_iter())


def prefer_rotor_well(current, proposed, *, mirror=False):
    """Compare two records of the same configured species or its mirror."""
    a, b = (p['thermochemistry'] for p in (current, proposed))
    if any(t.get('conformer_representation') == 'MC-RRHO' for t in (a, b)):
        return False

    def has_rotor(t):
        projected = {r['rotor_index'] for r in (t.get('frequency_projection') or {}).get('rotors', ())
                     if r['projected']}
        usable = {r['index'] for r in t['hir']['rotors'] if r['usable']}
        weight = (t.get('optical_counting') or {}).get('remaining_multiplier')
        sigma = t.get('sigma_ext')
        return (weight is not None and np.isfinite(weight) and weight > 0
                and sigma is not None and np.isfinite(sigma) and sigma > 0
                and bool(projected) and projected <= usable and
                len(t['raw_harmonic_frequencies_cm-1']) - len(t['thermochemical_frequencies_cm-1'])
                == len(projected))

    if has_rotor(a) or not has_rotor(b):
        return False
    level = theory_key(a.get('calculation_provenance'))
    if not level or level != theory_key(b.get('calculation_provenance')):
        return False
    def atoms(p):
        return list(zip(p['atom'], p.get('isotopes', [0] * len(p['atom']))))
    return same_well_geometry(atoms(current), current['geometry'],
                              atoms(proposed), proposed['geometry'], mirror=mirror)

def well_rotor_record(species):
    from kinbot.thermochemistry import thermochemistry_evidence
    return dict(atom=list(species.atom), geometry=species.geom,
                isotopes=getattr(species, 'isotopes', [0] * species.natom),
                thermochemistry=thermochemistry_evidence(species))


def scanned_well(reference, candidates):
    """Retain the selected minimum, allowing a verified calculation of its rotor."""
    options = [p for p in candidates if p is not reference and getattr(p, 'hir', None) is not None]
    if options:
        current = well_rotor_record(reference)
        for candidate in sorted(options, key=lambda p: (p.energy + p.zpe, p.name)):
            if prefer_rotor_well(current, well_rotor_record(candidate)):
                return candidate
    return reference


def select_pes_rotor(block, filename, directories, reference, *, use_l3):
    """Use the complete rotor of the conformer chosen by the PES energy comparison."""
    from kinbot.mess_mirrors import _POP, well_geometry

    atoms, xyz, energy, zpe, level = reference
    population = _POP.search(block)
    if level is None or population is None:
        return block, 0.
    selected, ground, correction = block, float('inf'), 0.
    for directory in directories:
        path = Path(directory, filename)
        if not path.is_file():
            continue
        candidate = path.read_text()
        if not re.search(r'^\s*Rotor\s+(?:Hindered|Free)\b', candidate, re.M):
            continue
        identity = _POP.search(candidate)
        if identity is None or identity.groups() != population.groups():
            continue
        model = well_geometry(candidate)
        fields = re.search(r'^! kinbot_well_hartree (\S+) (\S+)$', candidate, re.M)
        if not model or model[0] != level or not fields:
            continue
        if not same_well_geometry(model[1], model[2], atoms, xyz):
            continue
        electronic, vibration = map(float, fields.groups())
        if electronic + vibration < ground:
            selected, ground = candidate, electronic + vibration
            correction = vibration - zpe if use_l3 else ground - (energy + zpe)
    return selected, correction
