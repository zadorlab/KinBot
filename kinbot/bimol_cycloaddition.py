"""Enumerate cyclic products from distinct approaches of two fragments.

Bond edits describe chemistry; the ordinary L1 optimizer and reverse reaction
classes decide whether the proposed product and transition state exist.
"""

import copy
import itertools
from types import SimpleNamespace

import networkx as nx
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from kinbot import geometry
from kinbot.bimol import _perpendiculars, unit_vector
from kinbot.bimol_adducts import _spectators_preserved
from kinbot.bimol_network import symmetry_rmsd
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereochemistry import motif_identity
from kinbot.stereo_identity import (_molecules, _strings, canonical_identity,
                                   endpoint_configuration_allowed)


FAMILIES = ('Diels_alder_addition', 'r22_cycloaddition', 'r12_cycloaddition',
            'r32_cycloaddition', 'cheletropic_addition')


def product_geometry_rmsd(first, second, first_bonds=(), second_bonds=None):
    """Compare products without exchanging a reverse bond cut or labelled atom."""
    left = {frozenset(pair) for pair in first_bonds}
    right = left if second_bonds is None else {frozenset(pair) for pair in second_bonds}
    first_atoms = sorted({atom for bond in left for atom in bond})
    second_atoms = sorted({atom for bond in right for atom in bond})
    if len(first_atoms) != len(second_atoms):
        return np.inf
    labelled = {index for point in (first, second) for attribute in ('isotopes', 'formal_charges')
                for index, value in enumerate(getattr(point, attribute, [])) if value}
    best = np.inf
    for order in itertools.permutations(second_atoms):
        mapping = dict(zip(first_atoms, order))
        if ({frozenset(mapping[i] for i in bond) for bond in left} != right
                or any(mapping.get(i, i) != i for i in labelled)):
            continue
        labels = sorted(labelled - set(first_atoms))
        best = min(best, symmetry_rmsd(first, second,
            first_instance=first_atoms + labels, second_instance=list(order) + labels,
            allow_reflection=False))
    return best


def _molecule(atom, bond, charges, geom=None, isotopes=None):
    molecule = Chem.RWMol()
    isotopes = [0] * len(atom) if isotopes is None else isotopes
    for element, charge, isotope in zip(atom, charges, isotopes):
        item = Chem.Atom(str(element))
        item.SetNoImplicit(True)
        item.SetFormalCharge(int(charge))
        item.SetIsotope(int(isotope))
        molecule.AddAtom(item)
    for i in range(len(atom)):
        for j in range(i):
            if bond[i, j]:
                molecule.AddBond(i, j, {1: Chem.BondType.SINGLE,
                    2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}[int(bond[i, j])])
    molecule = molecule.GetMol()
    Chem.SanitizeMol(molecule)
    if geom is not None:
        conformer = Chem.Conformer(len(atom))
        conformer.Set3D(True)
        for i, position in enumerate(geom):
            conformer.SetAtomPosition(i, position)
        molecule.AddConformer(conformer)
        Chem.AssignStereochemistryFrom3D(molecule, replaceExistingTags=True)
    return molecule


def _forms(fragment):
    """Recover valid Lewis structures without changing KinBot's input graph.

    KinBot permits valence five on N and represents ozone by two single
    bonds. Prefer a valid supplied SMILES, then normalize those small dipoles
    locally so a 3+2 recipe consumes the correct electron pair.
    """
    atoms = list(map(str, fragment.atom))
    graph = nx.from_numpy_array(np.asarray(fragment.bond01))
    labels = {i: atom for i, atom in enumerate(atoms)}
    nx.set_node_attributes(graph, labels, 'element')
    nx.set_node_attributes(graph, {i: int(value) for i, value in enumerate(
        getattr(fragment, 'isotopes', [0] * len(atoms)))}, 'isotope')
    found = []
    text = getattr(fragment, 'smiles', '')
    if text:
        molecule = Chem.MolFromSmiles(text)
        if molecule is not None:
            molecule = Chem.AddHs(molecule)
            Chem.Kekulize(molecule, clearAromaticFlags=True)
            other = nx.Graph()
            other.add_nodes_from((a.GetIdx(), {'element': a.GetSymbol(), 'isotope': a.GetIsotope()})
                                 for a in molecule.GetAtoms())
            other.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in molecule.GetBonds())
            matcher = nx.algorithms.isomorphism.GraphMatcher(graph, other,
                node_match=lambda left, right: (left['element'], left['isotope'])
                    == (right['element'], right['isotope']))
            if matcher.is_isomorphic():
                # Atoms are not renumbered. Equivalent H permutations cannot
                # change the Lewis graph or a reacting heavy-atom selection.
                mapping = next(matcher.isomorphisms_iter())
                bond = np.zeros((len(atoms), len(atoms)), dtype=int)
                charges = [int(molecule.GetAtomWithIdx(mapping[i]).GetFormalCharge()) for i in graph]
                for i, j in graph.edges:
                    order = molecule.GetBondBetweenAtoms(mapping[i], mapping[j]).GetBondTypeAsDouble()
                    if order != int(order):
                        break
                    bond[i, j] = bond[j, i] = int(order)
                else:
                    if sum(charges) == fragment.charge:
                        found.append((bond, charges))
    supplied = list(getattr(fragment, 'formal_charges', [0] * len(atoms)))
    for matrix in fragment.bonds:
        bond = np.asarray(matrix, int).copy()
        charges = supplied.copy()
        if len(atoms) == 3 and atoms == ['O'] * 3 and fragment.charge == 0 and fragment.mult == 1:
            middle = next((i for i in graph if graph.degree(i) == 2), None)
            if middle is not None:
                for terminal in graph[middle]:
                    normalized = bond.copy()
                    for end in graph[middle]:
                        normalized[middle, end] = normalized[end, middle] = 2 if end == terminal else 1
                    q = [0] * 3
                    q[middle], q[next(end for end in graph[middle] if end != terminal)] = 1, -1
                    found.append((normalized, q))
                continue
        # A singlet carbonyl oxide can be perceived as C-O-O with one
        # valence remainder on C and the terminal O. Its C=O(+)-O(-)
        # description supplies the electron pair consumed in 3+2 addition.
        # Requiring C valence three and an unprotonated terminal O excludes
        # ordinary alkyl peroxides and hydroperoxides.
        if fragment.charge == 0 and fragment.mult == 1:
            for center in graph:
                if atoms[center] != 'O' or graph.degree(center) != 2 or sum(bond[center]) != 2:
                    continue
                carbons = [end for end in graph[center] if atoms[end] == 'C'
                           and sum(bond[end]) == 3 and bond[center, end] == 1]
                oxygens = [end for end in graph[center] if atoms[end] == 'O'
                           and graph.degree(end) == 1 and bond[center, end] == 1]
                for carbon, terminal in itertools.product(carbons, oxygens):
                    normalized, q = bond.copy(), charges.copy()
                    normalized[carbon, center] = normalized[center, carbon] = 2
                    q[center], q[terminal] = 1, -1
                    found.append((normalized, q))
        # A neutral terminal O or N attached to a five-valent N is the
        # anionic terminus in nitrile oxide, diazo and azide descriptions.
        for center in graph:
            if atoms[center] != 'N' or np.sum(bond[center]) != 5 or fragment.charge != 0:
                continue
            ends = [end for end in graph[center] if bond[center, end] > 1
                    and ((atoms[end] == 'O' and graph.degree(end) == 1)
                         or (atoms[end] == 'N' and sum(bond[end]) == 3))]
            if not ends:
                # A neutral five-valent imine N with two C=N contacts can
                # represent an azomethine ylide. Either equivalent carbon
                # terminus may carry its negative charge; ordinary imines
                # have N valence three and never enter this correction.
                ends = [end for end in graph[center] if atoms[end] == 'C'
                        and bond[center, end] == 2 and sum(bond[end]) == 4
                        and all(bond[end, other] == 1 for other in graph[end] if other != center)]
            for end in ends:
                normalized, q = bond.copy(), charges.copy()
                normalized[center, end] -= 1
                normalized[end, center] -= 1
                q[center], q[end] = 1, -1
                found.append((normalized, q))
            if ends:
                end = min(ends, key=lambda i: (atoms[i] != 'O', i))
                bond[center, end] -= 1
                bond[end, center] -= 1
                charges[center], charges[end] = 1, -1
        found.append((bond, charges))
    seen = set()
    for bond, charges in found:
        key = (bond.tobytes(), tuple(charges))
        if key in seen or sum(charges) != fragment.charge:
            continue
        try:
            _molecule(atoms, bond, charges)
        except (ValueError, RuntimeError):
            continue
        seen.add(key)
        yield bond, charges


def _paths(bond, count):
    graph = nx.from_numpy_array(bond > 0)
    for start in graph:
        stack = [(start,)]
        while stack:
            path = stack.pop()
            if len(path) == count:
                yield path
                continue
            stack.extend(path + (neighbor,) for neighbor in graph[path[-1]] if neighbor not in path)


def _pi_bonds(bond):
    return [(i, j) for i in range(len(bond)) for j in range(i + 1, len(bond)) if bond[i, j] > 1]


def _set_order(bond, i, j, change):
    bond[i, j] += change
    bond[j, i] += change


def _variants(family, instance):
    if family == 'Diels_alder_addition':
        return (instance, [instance[i] for i in (1, 0, 5, 4, 3, 2)])
    if family == 'r22_cycloaddition':
        return [list(np.roll(order, k)) for order in (instance, instance[::-1]) for k in range(4)]
    if family == 'r12_cycloaddition':
        return (instance, [instance[1], instance[0], instance[2]])
    if family == 'r32_cycloaddition':
        return (instance, [instance[i] for i in (2, 1, 0, 4, 3)])
    return (instance, [instance[i] for i in (0, 4, 3, 2, 1)])


def _key(species, family, instance):
    return min(motif_identity(species, list(map(int, order)))['id']
               for order in _variants(family, instance))


def find_cycloadditions(species, par):
    """Return mapped two-bond cycloadditions, merging whole equivalent motifs."""
    if not par.get('bimol', False):
        return []
    selected = par.get('bimol_families', ['all'])
    skipped = par.get('skip_families', [])
    enabled = {family for family in FAMILIES
               if (family in selected or 'all' in selected) and family not in skipped}
    if not enabled:
        return []
    fragments = (species.fragA, species.fragB)
    identity_species = copy.copy(species)
    identity_species.isotopes = [int(value) for fragment in fragments
        for value in getattr(fragment, 'isotopes', [0] * fragment.natom)]
    size = fragments[0].natom
    forms = [list(_forms(fragment)) for fragment in fragments]
    result = {}
    for left in (0, 1):
        right = 1 - left
        shift_l, shift_r = (0, size) if left == 0 else (size, 0)
        for (bond_l, charge_l), (bond_r, charge_r) in itertools.product(forms[left], forms[right]):
            source = np.zeros((species.natom, species.natom), dtype=int)
            source[shift_l:shift_l + len(bond_l), shift_l:shift_l + len(bond_l)] = bond_l
            source[shift_r:shift_r + len(bond_r), shift_r:shift_r + len(bond_r)] = bond_r
            charges = [0] * species.natom
            charges[shift_l:shift_l + len(bond_l)] = charge_l
            charges[shift_r:shift_r + len(bond_r)] = charge_r

            def add(family, instance, contacts, changes, product_charges=None, paths=None):
                if family not in enabled:
                    return
                product = source.copy()
                for first, second, delta in changes:
                    _set_order(product, first, second, delta)
                for first, second in contacts:
                    _set_order(product, first, second, 1)
                q = charges.copy() if product_charges is None else product_charges
                try:
                    _molecule(list(map(str, species.atom)), product, q)
                except (ValueError, RuntimeError):
                    return
                instance = list(map(int, instance))
                key = (family, _key(identity_species, family, instance))
                contacts = sorted(sorted(map(int, pair)) for pair in contacts)
                equivalent = dict(instance=instance, formed_bonds=contacts, broken_bonds=[],
                    product_bond=product.copy(), product_formal_charges=list(q))
                if key in result:
                    record = result[key]
                    if not any(old['formed_bonds'] == contacts
                               for old in record['equivalent_bond_changes']):
                        record['equivalent_bond_changes'].append(equivalent)
                    return
                result[key] = dict(family=family, instance=instance, formed_bonds=equivalent['formed_bonds'],
                    bond=product, reactant_bond=source.copy(), formal_charges=q,
                    reactant_formal_charges=charges.copy(), paths=paths,
                    equivalent_bond_changes=[equivalent], stereopath_id=family + ':' + key[1],
                    metadata=dict(family=family))

            dienes = [path for path in _paths(bond_l, 4)
                      if bond_l[path[0], path[1]] == 2 and bond_l[path[1], path[2]] == 1
                      and bond_l[path[2], path[3]] == 2]
            for path in dienes:
                a, b, c, d = [i + shift_l for i in path]
                for pair in _pi_bonds(bond_r):
                    for first, second in (pair, pair[::-1]):
                        e, f = first + shift_r, second + shift_r
                        add('Diels_alder_addition', [b, c, d, f, e, a], [(a, e), (d, f)],
                            [(a, b, -1), (b, c, 1), (c, d, -1), (e, f, -1)],
                            paths=([a, b, c, d], [e, f]))
                # Sulfur dioxide attaches through its sulfur atom at both
                # diene ends. The two S=O bonds remain unchanged.
                fragment = fragments[right]
                if fragment.natom == 3 and sorted(map(str, fragment.atom)) == ['O', 'O', 'S']:
                    center = list(map(str, fragment.atom)).index('S')
                    if np.count_nonzero(bond_r[center]) == 2 and np.all(bond_r[center][bond_r[center] > 0] == 2):
                        e = center + shift_r
                        add('cheletropic_addition', [e, a, b, c, d], [(e, a), (e, d)],
                            [(a, b, -1), (b, c, 1), (c, d, -1)], paths=([a, b, c, d], [e]))
            for first, second in _pi_bonds(bond_l):
                a, b = first + shift_l, second + shift_l
                for pair in _pi_bonds(bond_r):
                    for third, fourth in (pair, pair[::-1]):
                        c, d = third + shift_r, fourth + shift_r
                        add('r22_cycloaddition', [a, c, d, b], [(a, c), (b, d)],
                            [(a, b, -1), (c, d, -1)], paths=([a, b], [c, d]))
                fragment = fragments[right]
                if fragment.mult == 1:
                    for center, symbol in enumerate(fragment.atom):
                        expected = {'C': 2, 'Si': 2, 'N': 1, 'O': 0}.get(str(symbol))
                        if expected is None or charge_r[center] or int(sum(bond_r[center])) != expected:
                            continue
                        e = center + shift_r
                        add('r12_cycloaddition', [a, b, e], [(a, e), (b, e)], [(a, b, -1)],
                            paths=([a, b], [e]))
            for path in _paths(bond_l, 3):
                x, y, z = path
                if charge_l[y] != 1 or charge_l[z] != -1 or bond_l[x, y] < 2:
                    continue
                a, b, c = [i + shift_l for i in path]
                q = charges.copy()
                q[b] -= 1
                q[c] += 1
                for pair in _pi_bonds(bond_r):
                    for first, second in (pair, pair[::-1]):
                        d, e = first + shift_r, second + shift_r
                        add('r32_cycloaddition', [a, b, c, e, d], [(a, d), (c, e)],
                            [(a, b, -1), (d, e, -1)], product_charges=q,
                            paths=([a, b, c], [d, e]))
    for record in result.values():
        record['site_tuples'] = [dict((f'atom_{i}', atom) for i, atom in enumerate(item['instance']))
                                for item in record['equivalent_bond_changes']]
        record['site_degeneracy'] = len(record['site_tuples'])
        record['site_members'] = {role: sorted({item[role] for item in record['site_tuples']})
                                  for role in record['site_tuples'][0]}
        record['site_relations'] = {role: ('singleton' if len(atoms) == 1 else 'homotopic')
                                    for role, atoms in record['site_members'].items()}
        record['metadata'].update({name: record[name] for name in
            ('stereopath_id', 'site_degeneracy', 'site_members', 'site_relations', 'site_tuples')})
    return list(result.values())


def _normal(geom, path, bond, atoms):
    axis = unit_vector(geom[path[-1]] - geom[path[0]]) if len(path) > 1 else np.array([1., 0., 0.])
    vectors = [geom[index] - geom[path[0]] for index in path[1:-1]]
    substituents = [(center, int(neighbor)) for center in (path[0], path[-1])
                    for neighbor in np.flatnonzero(bond[center]) if neighbor not in path]
    substituents.sort(key=lambda pair: (atoms[pair[1]] == 'H', pair))
    vectors.extend(geom[neighbor] - geom[center] for center, neighbor in substituents)
    vectors.extend(geom[index] - geom[path[0]] for index in range(len(geom)))
    for vector in vectors:
        cross = np.cross(axis, vector)
        if np.linalg.norm(cross) > .1:
            return axis, unit_vector(cross)
    return axis, _perpendiculars(axis)[0]


def _cis_diene(species, geom, path):
    """Rotate an acyclic central single bond before assembling the ring."""
    result = np.asarray(geom).copy()
    if len(path) != 4:
        return result
    graph = nx.from_numpy_array(species.bond01)
    graph.remove_edge(path[1], path[2])
    if nx.has_path(graph, path[1], path[2]):
        return result
    view = copy.copy(species)
    view.geom = result
    molecule = _molecules(view, result)[0]
    rdMolTransforms.SetDihedralDeg(molecule.GetConformer(), *map(int, path), 0.)
    return np.asarray(molecule.GetConformer().GetPositions())


def _assembled_geometries(species, record, geom_a, geom_b):
    """Rigid rotations cover both faces and both in-plane substituent directions."""
    original = np.vstack((geom_a, geom_b))
    first, second = record['paths']
    geom = _cis_diene(species, original, first)
    bond = record['reactant_bond']
    axis_a, normal_a = _normal(geom, first, bond, species.atom)
    axis_b, normal_b = _normal(geom, second, bond, species.atom)
    side_a = unit_vector(np.cross(normal_a, axis_a))
    side_b = unit_vector(np.cross(normal_b, axis_b))
    frame_b = np.column_stack((axis_b, side_b, normal_b))
    center_a = .5 * (geom[first[0]] + geom[first[-1]])
    center_b = .5 * (geom[second[0]] + geom[second[-1]])
    size = species.fragA.natom
    incoming = range(size) if second[0] < size else range(size, species.natom)
    incoming = list(incoming)
    if len(second) == 1:
        orientations = [(0, np.eye(3))]
        if len(incoming) > 1:
            orientations = [(k, np.column_stack((axis_a, sign * side_a, sign * normal_a)) @ frame_b.T)
                            for k, sign in enumerate((1., -1.))]
    else:
        orientations = [(k, np.column_stack((axis_a, sign * side_a, sign * normal_a)) @ frame_b.T)
                        for k, sign in enumerate((1., -1.))]
    for face in (1., -1.):
        for orientation, rotation in orientations:
            assembled = geom.copy()
            assembled[incoming] = ((geom[incoming] - center_b) @ rotation.T
                                   + center_a + 1.5 * face * normal_a)
            yield assembled, dict(face=int(face), orientation=orientation,
                alignment=('endo' if orientation == 0 else 'exo') if len(first) == 4 else str(orientation),
                opening_id=f'f{int(face):+d}_o{orientation}')


def _branch_stream(species, record, conformers_a, conformers_b, branch):
    for (a, first), (b, second) in itertools.product(enumerate(conformers_a), enumerate(conformers_b)):
        for index, (geom, approach) in enumerate(_assembled_geometries(species, record, first, second)):
            if index == branch:
                yield a, b, geom, approach


def enumerate_adducts(reaction, conformers_a, conformers_b, diagnostics=None):
    """Prepare one geometry per cyclic product configuration and bond cut."""
    species, record = reaction.species, reaction.cycloaddition
    diagnostics = {} if diagnostics is None else diagnostics
    diagnostics.update(attempted_seeds=0, duplicate_seeds=0, rejected_seeds=[], retained=0,
                       complete=True)
    conformers_a, conformers_b = list(conformers_a), list(conformers_b)
    incoming_size = species.fragA.natom if record['paths'][1][0] < species.fragA.natom else species.fragB.natom
    branches = 2 if incoming_size == 1 else 4
    # Give each face/orientation one turn before spending another slot on
    # conformers. Many conformers must not consume the budget on one face.
    streams = [iter(_branch_stream(species, record, conformers_a, conformers_b, branch))
               for branch in range(branches)]
    results, prepared, tried = [], set(), set()
    while streams:
        remaining = []
        for stream in streams:
            try:
                a, b, initial, approach = next(stream)
            except StopIteration:
                continue
            remaining.append(stream)
            tried.add(approach['opening_id'])
            diagnostics['attempted_seeds'] += 1
            try:
                molecule = _molecule(list(map(str, species.atom)), record['bond'], record['formal_charges'],
                    geometry.perturb_geometry(initial),
                    list(getattr(species.fragA, 'isotopes', [0] * species.fragA.natom))
                    + list(getattr(species.fragB, 'isotopes', [0] * species.fragB.natom)))
                if AllChem.MMFFHasAllMoleculeParams(molecule):
                    AllChem.MMFFOptimizeMolecule(molecule, maxIters=500)
                    force_field = 'MMFF94'
                elif AllChem.UFFHasAllMoleculeParams(molecule):
                    AllChem.UFFOptimizeMolecule(molecule, maxIters=500)
                    force_field = 'UFF'
                else:
                    force_field = 'none'
                geom = np.asarray(molecule.GetConformer().GetPositions())
                view = SimpleNamespace(atom=species.atom, bond=record['bond'], bonds=[record['bond']],
                    geom=initial, formal_charges=record['formal_charges'], charge=species.charge, mult=species.mult,
                    isotopes=(list(getattr(species.fragA, 'isotopes', [0] * species.fragA.natom))
                        + list(getattr(species.fragB, 'isotopes', [0] * species.fragB.natom))))
                if not np.isfinite(geom).all():
                    raise ValueError('Product geometry contains nonfinite coordinates.')
                if not endpoint_configuration_allowed(view, initial, geom, definite_only=True):
                    raise ValueError('Product preparation changed the starting relative stereochemistry.')
                if not _spectators_preserved(species, conformers_a[a], conformers_b[b], geom, record['instance']):
                    raise ValueError('Product preparation changed a reactant spectator configuration.')
                point = StationaryPoint('cycloadduct', species.charge, species.mult, atom=species.atom, geom=geom)
                point.isotopes = (list(getattr(species.fragA, 'isotopes', [0] * species.fragA.natom))
                    + list(getattr(species.fragB, 'isotopes', [0] * species.fragB.natom)))
                point.formal_charges = record['formal_charges'].copy()
                point.characterize()
                if not np.array_equal(point.bond01, record['bond'] > 0):
                    raise ValueError('Product preparation did not retain the proposed cyclic connectivity.')
                # Product identity uses the intended Lewis graph; otherwise
                # five-valent N perception can erase a valid dipolar recipe.
                point.bond, point.bonds = record['bond'].copy(), [record['bond'].copy()]
                identity = _strings(point, geom)
                key = (canonical_identity(point)['id'], tuple(record['instance']))
                if key in prepared:
                    diagnostics['duplicate_seeds'] += 1
                    continue
                prepared.add(key)
                metadata = dict(reactant_conformers=[a, b], product_smiles=list(identity),
                    force_field=force_field, seed=approach, opening_id=approach['opening_id'])
                results.append(dict(geom=geom, bond=record['bond'].copy(),
                    formal_charges=record['formal_charges'].copy(),
                    reactant_bond=record['reactant_bond'].copy(), instance=record['instance'].copy(),
                    reverse_family=record['family'], metadata=metadata))
            except (ValueError, RuntimeError) as error:
                diagnostics['rejected_seeds'].append(dict(reactant_conformers=[a, b], seed=approach, reason=str(error)))
        streams = remaining
    diagnostics.update(retained=len(results), complete=not streams,
                       approaches_tried=sorted(tried), approach_branches=branches)
    return results
