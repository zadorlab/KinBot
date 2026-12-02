"""Radical addition sites, independent faces and queued handoffs without QC."""
import copy
import json
from itertools import permutations
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock

import numpy as np
import pytest
from ase.data import atomic_numbers, covalent_radii
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial.transform import Rotation

from kinbot import bimol
from kinbot.counting_contract import site_counting
from kinbot.parameters import Parameters
from kinbot.molecular_symmetry import proper_rmsd
from kinbot.qc import QuantumChemistry
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.reactions.reac_bimol_addition import _normals, generate_encounters, product_matches
from kinbot.stationary_pt import StationaryPoint


def point(smiles, mult):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=312) == 0
    if mol.GetNumAtoms() > 1:
        AllChem.UFFOptimizeMolecule(mol)
    species = StationaryPoint(smiles, 0, mult,
        atom=[a.GetSymbol() for a in mol.GetAtoms()], geom=mol.GetConformer().GetPositions())
    species.characterize()
    return species


def pair(substrate='C=C', radical='[H]', radical_mult=2):
    a, b = point(substrate, 1), point(radical, radical_mult)
    species = StationaryPoint('addition', 0, radical_mult,
        atom=list(a.atom) + list(b.atom), geom=np.vstack((a.geom, b.geom + [10., 0., 0.])),
        fragA=a, fragB=b)
    species.characterize()
    return species


def enumerate_sites(species):
    with TemporaryDirectory() as directory:
        path = Path(directory, 'input.json')
        path.write_text(json.dumps({'barrier_threshold': 50., 'me': 0, 'high_level': 0}))
        par = Parameters(path).par
    par.update(bimol=1, bimol_families=['R_Addition_MultipleBond'])
    finder = ReactionFinderBimol(species, par, None)
    finder.find_reactions()
    return finder


@pytest.mark.parametrize('smiles,sites,degeneracies', [
    ('C=C', 1, [2]), ('C=CC', 2, [1, 1]), ('C#C', 1, [2]),
    ('C#CC', 2, [1, 1]), ('C=C=C', 2, [1, 2]), ('C=C=CC', 3, [1, 1, 1]),
    ('C=C=C=C', 2, [2, 2]), ('C1=CCC1', 1, [2]), ('C1=CCCC1', 1, [2]),
    ('C=O', 2, [1, 1]), ('C=N', 2, [1, 1]), ('C#N', 2, [1, 1]),
    ('C=CC=C', 2, [2, 2]),
])
def test_attachment_sites_and_two_independent_faces(smiles, sites, degeneracies):
    species = pair(smiles)
    enumerate_sites(species)
    reactions = species.reac_obj
    assert len(reactions) == 2 * sites
    assert len(set(species.reac_name)) == len(reactions)
    assert sorted(r.site_degeneracy for r in reactions[::2]) == degeneracies
    assert len({r.stereopath_id for r in reactions}) == sites
    for first, second in zip(reactions[::2], reactions[1::2]):
        assert first.instance == second.instance
        assert (first.addition_face, second.addition_face) == (0, 1)
        data = first.get_bimol_search_data()
        assert data['broken_bonds'] == []
        assert data['formed_bonds'] == [first.instance[:2]]
        counting = site_counting(first.site_degeneracy, first.site_members,
            first.site_relations, first.stereopath_id, site_tuples=first.site_tuples)
        assert counting['unlabelled_model_conversion']['additional_site_multiplier'] == 1.


@pytest.mark.parametrize('radical,mult,expected', [('[CH2]', 1, False),
                                                  ('[CH2]C[CH2]', 1, True),
                                                  ('[O][O]', 3, False)])
def test_separate_one_electron_centres_are_not_a_carbene_recipe(radical, mult, expected):
    species = pair(radical=radical, radical_mult=mult)
    enumerate_sites(species)
    assert bool(species.reac_obj) is expected


@pytest.mark.parametrize('smiles', ['C=C', 'C#C', 'C#CC', 'CC#CC', 'C=C=C',
                                   'C=C=C=C', 'C1=CCC1', 'C1=CCCC1',
                                   'C/C=C\\C', 'C/C=C/C', 'C=C[C@H](O)C'])
def test_encounters_keep_fragments_intact_and_cover_both_faces(smiles):
    species = pair(smiles, '[OH]')
    enumerate_sites(species)
    settings = dict(bimol.DEFAULTS, pose_angles=[0., 20., 40.])
    for first, second in zip(species.reac_obj[::2], species.reac_obj[1::2]):
        initial = []
        for reaction in (first, second):
            data = reaction.get_bimol_search_data()
            generate = getattr(import_module(data['family_module']), data['encounter_function'])
            poses = list(generate(species, species.fragA.geom, species.fragB.geom,
                                  reaction.instance, settings))
            assert poses
            r, a = reaction.instance
            for atoms, info in poses:
                assert np.isfinite(atoms.positions).all()
                assert atoms.get_distance(r, a) == pytest.approx(info['distance'])
                # Begin farther from bond formation so the force search
                # includes the approach to the addition saddle.
                assert atoms.get_distance(r, a) > 3.5
                assert np.allclose(atoms.positions[:species.fragA.natom], species.fragA.geom)
                incoming = atoms.positions[species.fragA.natom:]
                assert np.linalg.norm(incoming[1] - incoming[0]) == pytest.approx(
                    np.linalg.norm(species.fragB.geom[1] - species.fragB.geom[0]))
            initial.append(poses[0][0].positions[r] - species.fragA.geom[a])
        assert np.allclose(initial[0], -initial[1])


@pytest.mark.parametrize('reverse', [False, True])
def test_explicit_shorter_encounter_gap_in_either_fragment_order(reverse):
    species = pair('C/C=C/C', '[OH]')
    if reverse:
        a, b = species.fragB, species.fragA
        species = StationaryPoint('reversed addition', 0, 2,
            atom=list(a.atom) + list(b.atom),
            geom=np.vstack((a.geom, b.geom + [10., 0., 0.])), fragA=a, fragB=b)
        species.characterize()
    enumerate_sites(species)
    settings = bimol.validate_search_kwargs({'encounter_extra_distance': 1.})
    for reaction in species.reac_obj:
        data = reaction.get_bimol_search_data()
        generate = getattr(import_module(data['family_module']), data['encounter_function'])
        atoms, _ = next(generate(species, species.fragA.geom, species.fragB.geom,
                                 reaction.instance, settings))
        assert atoms.get_distance(*reaction.instance) == pytest.approx(2.42)


@pytest.mark.parametrize('smiles,bond', [('C#C', (0, 1)), ('C#CC', (0, 1)),
                                       ('CC#CC', (1, 2)), ('C=C=C=C', (1, 2))])
def test_nearly_linear_geometry_still_samples_azimuths(smiles, bond):
    substrate = point(smiles, 1)
    geom = substrate.geom.copy()
    geom[-1] += [.0001, .0002, -.0001]
    _, normals = _normals(substrate, geom, *bond, 4)
    assert len(normals) == 4
    assert np.linalg.matrix_rank(normals) == 2


def test_fixed_axial_configuration_disallows_reflection():
    substrate = StationaryPoint('axial allene', 0, 1,
        atom=['C', 'C', 'C', 'H', 'F', 'H', 'F'],
        geom=np.array([[-1.3, 0, 0], [0, 0, 0], [1.3, 0, 0], [-1.8, .9, 0],
                       [-1.8, -1.1, 0], [1.8, 0, .9], [1.8, 0, -1.1]]))
    substrate.characterize()
    species = pair()
    species = StationaryPoint('axial addition', 0, 2,
        atom=list(substrate.atom) + ['H'],
        geom=np.vstack((substrate.geom, [10., 0., 0.])),
        fragA=substrate, fragB=species.fragB)
    species.characterize()
    enumerate_sites(species)
    assert species.reac_obj and all(not r.allow_reflection for r in species.reac_obj)


def test_lateral_approaches_reach_both_faces_of_substituted_alkene():
    species = pair('C=C[C@H](O)C', '[OH]')
    enumerate_sites(species)
    settings = dict(bimol.DEFAULTS, pose_angles=[0., 20., 40.])
    for reaction in species.reac_obj:
        data = reaction.get_bimol_search_data()
        generator = getattr(import_module(data['family_module']), data['encounter_function'])
        poses = list(generator(species, species.fragA.geom, species.fragB.geom,
                               reaction.instance, settings))
        assert any(bimol._collision_free(atoms, species.fragA.natom,
            data['formed_bonds'], settings['collision_scale']) for atoms, _ in poses)


def test_custom_cone_angles_do_not_cross_to_the_other_face():
    species = pair('C=C', '[OH]')
    enumerate_sites(species)
    for reaction in species.reac_obj:
        data = reaction.get_bimol_search_data()
        generator = getattr(import_module(data['family_module']), data['encounter_function'])
        arguments = (species, species.fragA.geom, species.fragB.geom, reaction.instance)
        expected = list(generator(*arguments, dict(bimol.DEFAULTS, pose_angles=[0.])))
        observed = list(generator(*arguments, dict(bimol.DEFAULTS, pose_angles=[0., 90., 120., 180.])))
        assert len(observed) == len(expected)
        assert all(np.allclose(a.positions, b.positions)
                   for (a, _), (b, _) in zip(expected, observed))


@pytest.mark.parametrize('substrate', ['C=C', 'C#C', 'C=C=C', 'C=C=C=C'])
@pytest.mark.parametrize('budget', [1, 5, 16])
def test_one_pose_budget_covers_all_pi_partners_and_planes(substrate, budget):
    species = pair(substrate, '[OH]')
    enumerate_sites(species)
    for reaction in species.reac_obj:
        settings = dict(bimol.DEFAULTS, max_poses=budget)
        args = (species, species.fragA.geom, species.fragB.geom, reaction.instance, settings)
        first = list(generate_encounters(*args, face=reaction.addition_face))
        second = list(generate_encounters(*args, face=reaction.addition_face))
        assert 0 < len(first) <= budget
        assert [data['pose'] for _, data in first] == list(range(len(first)))
        assert [data for _, data in first] == [data for _, data in second]
        assert all(np.array_equal(a.positions, b.positions)
                   for (a, _), (b, _) in zip(first, second))


def test_positions_keep_long_gap_to_each_pi_atom_and_broaden_oh_angles():
    species = pair('C=C', '[OH]')
    r, a = species.fragA.natom, 0
    settings = bimol.DEFAULTS
    poses = list(generate_encounters(species, species.fragA.geom, species.fragB.geom,
                                     [r, a], settings))
    assert {data['placement'] for _, data in poses} == {'atom', 'midpoint', 'lateral', 'inward'}
    angles = []
    midpoint = .5 * (species.fragA.geom[0] + species.fragA.geom[1])
    for atoms, data in poses:
        assert bimol._collision_free(atoms, species.fragA.natom, [[r, a]], settings['collision_scale'])
        for pi_atom in (0, 1):
            gap = (covalent_radii[atomic_numbers[species.atom[pi_atom]]]
                   + covalent_radii[atomic_numbers['O']] + settings['encounter_extra_distance'])
            assert atoms.get_distance(pi_atom, r) >= gap - 1.e-9
        assert atoms.get_distance(a, r) == pytest.approx(data['distance'])
        toward = bimol.unit_vector(midpoint - atoms.positions[r])
        oh = bimol.unit_vector(atoms.positions[r+1] - atoms.positions[r])
        angles.append(np.degrees(np.arccos(np.clip(toward @ oh, -1., 1.))))
    assert min(angles) < 60.
    assert max(angles) > 120.


@pytest.mark.parametrize('radical', ['[H]', '[OH]', '[O]O', '[CH3]', '[CH2][C@H](F)Cl'])
def test_radical_sampling_preserves_geometry_and_configured_chirality(radical):
    species = pair('C=C[C@H](O)C', radical)
    r, a = species.fragA.natom, 0
    poses = list(generate_encounters(species, species.fragA.geom, species.fragB.geom,
                                     [r, a], bimol.DEFAULTS))
    assert poses
    for atoms, _ in poses:
        assert np.array_equal(atoms.positions[:r], species.fragA.geom)
        # Proper alignment of the original atom order detects an accidental
        # reflection, including when the incoming radical is itself chiral.
        assert proper_rmsd(species.fragB.geom, atoms.positions[r:]) < 1.e-7
    if radical == '[H]':
        assert len(poses) <= 4
        assert len({tuple(np.round(atoms.positions[r], 7)) for atoms, _ in poses}) == len(poses)


def test_methyl_hydrogen_permutations_do_not_consume_pose_budget():
    species = pair('C=CC', '[CH3]')
    r = species.fragA.natom
    poses = list(generate_encounters(species, species.fragA.geom, species.fragB.geom,
                                     [r, 0], bimol.DEFAULTS))
    orders = [[0, *order] for order in permutations((1, 2, 3))]
    for i, (first, _) in enumerate(poses):
        for second, _ in poses[:i]:
            distance = min(np.sqrt(np.mean(np.sum(
                (first.positions[r:] - second.positions[r:][order]) ** 2, axis=1)))
                for order in orders)
            assert distance > .08


def test_nonlinear_target_sampling_rotates_with_the_input():
    species = pair('C=C[C@H](O)C', '[O]O')
    r = species.fragA.natom
    args = (species, species.fragA.geom, species.fragB.geom, [r, 0], bimol.DEFAULTS)
    original = list(generate_encounters(*args))
    rotation = Rotation.from_rotvec([.43, -.71, .26]).as_matrix()
    shift = np.array([2., -3., 4.])
    rotated = list(generate_encounters(species, species.fragA.geom @ rotation.T + shift,
        species.fragB.geom @ rotation.T + shift, [r, 0], bimol.DEFAULTS))
    assert len(original) == len(rotated)
    assert all(np.allclose(first.positions @ rotation.T + shift, second.positions)
               for (first, _), (second, _) in zip(original, rotated))


def test_blocked_position_is_replaced_before_spending_the_pose_budget(monkeypatch):
    species = pair('C=CC', '[OH]')
    r = species.fragA.natom
    settings = dict(bimol.DEFAULTS, max_poses=1, pose_angles=[20.])
    # Block the first midpoint approach while leaving tilted atom-centred
    # positions available; the blocked choice must not consume the budget.
    original = bimol._collision_free
    blocked = []
    def collision_free(atoms, *args):
        if not blocked:
            blocked.append(atoms.positions[r].copy())
        if np.allclose(atoms.positions[r], blocked[0]):
            return False
        return original(atoms, *args)
    monkeypatch.setattr('kinbot.reactions.reac_bimol_addition._collision_free', collision_free)
    poses = list(generate_encounters(species, species.fragA.geom, species.fragB.geom,
                                     [r, 0], settings))
    assert len(poses) == 1
    assert not np.allclose(poses[0][0].positions[r], blocked[0])


@pytest.mark.parametrize('value', [0, -1, 2.5, True])
def test_addition_pose_budget_requires_a_positive_integer(value):
    with pytest.raises(ValueError, match='max_poses'):
        bimol.validate_search_kwargs({'max_poses': value})


def test_joint_site_selections_do_not_invent_cross_combinations():
    members = dict(radical=[0, 1], attacked_atom=[2, 3])
    relations = dict(radical='homotopic', attacked_atom='homotopic')
    pairs = [dict(radical=0, attacked_atom=2), dict(radical=1, attacked_atom=3)]
    checked = site_counting(2, members, relations, 'joint', site_tuples=pairs)
    assert checked['unlabelled_model_conversion']['additional_site_multiplier'] == 1.
    assert site_counting(2, members, relations, 'joint')[
        'unlabelled_model_conversion']['status'] == 'unresolved'
    assert site_counting(3, members, relations, 'joint', site_tuples=pairs + pairs[:1])[
        'unlabelled_model_conversion']['status'] == 'unresolved'


def test_product_orders_are_checked_in_addition_atom_order():
    species = pair()
    r, a, b = species.natom - 1, 0, 1
    expected = species.bond.copy()
    expected[r, a] = expected[a, r] = 1
    expected[a, b] = expected[b, a] = 1
    mol = Chem.RWMol()
    for symbol in species.atom:
        atom = Chem.Atom(str(symbol))
        atom.SetNoImplicit(True)
        mol.AddAtom(atom)
    for i, j in zip(*np.nonzero(np.triu(expected, 1))):
        mol.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    assert AllChem.EmbedMolecule(mol, randomSeed=29) == 0
    AllChem.UFFOptimizeMolecule(mol)
    geom = mol.GetConformer().GetPositions()
    assert product_matches(species, geom, [[r, a]])
    assert not product_matches(species, geom, [[r, b]])


def test_l0_product_check_marks_unexpected_orders(tmp_path, monkeypatch):
    species = pair()
    from tests.test_bimol_observed_products import addition_product
    product = addition_product(species, species.natom - 1, 0)
    endpoints = [dict(state='reactant', converged=True, geometry_angstrom=species.geom.tolist()),
                 dict(state='product', converged=True, geometry_angstrom=product.geom.tolist())]
    monkeypatch.setattr(bimol, '_irc_endpoints', lambda *args: copy.deepcopy(endpoints))
    checked = bimol.validate_candidate(species, species.geom, [[species.natom - 1, 0]], [],
        None, tmp_path, product_check=lambda *args: False)
    assert checked['valid'] and not checked['product_matches_expected']
    assert checked['endpoints'][1]['state'] == 'unexpected'


def test_both_faces_survive_sequential_promotion(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair('C=C', '[OH]')
    finder = enumerate_sites(species)
    bimol._initialize_pose_searches(species, finder.par)
    for state in species.bimol_pose_searches:
        parent = state['reaction']
        candidate = dict(geometry=species.geom.tolist(), cursor=[0, 0, 0, 0],
                         directory='test', validation_source='test/validation',
                         validation={'valid': True, 'endpoints': []})
        # The controller copies chemistry metadata when it constructs the L1 job.
        index = bimol._promote_pose(species, finder.par, None, state, candidate)
        child = species.reac_obj[index]
        assert child.addition_face == parent.addition_face
        assert child.site_tuples == parent.site_tuples


def test_queued_addition_workers_include_product_check(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair('C=C', '[OH]')
    finder = enumerate_sites(species)
    par = finder.par
    par.update(qc='fc', fc_model_path='uma-m-1p1', high_level=0, conformer_search=0, rotor_scan=0,
               l0_profile={'calculator': 'fairchem', 'model_path': 'uma-s-1p1'},
               l1_profile={'calculator': 'fairchem', 'model_path': 'uma-m-1p1'})
    monkeypatch.setattr(QuantumChemistry, 'submit_qc', Mock(return_value=0))
    qc = QuantumChemistry(par)
    for reaction in species.reac_obj:
        qc.qc_bimol_search(reaction)
        qc.qc_bimol_irc(reaction, dict(validation_directory='bimol/' + reaction.instance_name + '/validation',
                                      candidate={'geometry': species.geom.tolist()}))
    workers = list(Path('bimol').rglob('*.py'))
    assert len(workers) == 4
    for worker in workers:
        compile(worker.read_text(), str(worker), 'exec')
        assert 'product_check=getattr(' in worker.read_text()


def test_allene_partner_exchange_reuses_the_same_central_attachment():
    import networkx as nx
    from kinbot.bimol_network import _graph
    species = pair('C=C=C')
    enumerate_sites(species)
    reaction = next(r for r in species.reac_obj if r.instance[1] == 1)
    graph = _graph(species)
    matcher = nx.algorithms.isomorphism.GraphMatcher(graph, graph,
        node_match=lambda a, b: a == b, edge_match=lambda a, b: a == b)
    mapping = next(m for m in matcher.isomorphisms_iter() if m[0] == 2 and m[2] == 0)
    geom = species.geom.copy()
    geom[-1] = geom[1] + [.3, .5, 2.]
    reordered = np.array([geom[mapping[i]] for i in range(species.natom)])
    assert bimol._same_l0_saddle(species,
        {'geometry': geom, 'result': {'energy': -10.}},
        {'geometry': reordered, 'result': {'energy': -10.}},
        reaction.instance, reaction.instance, .1, .25, False)


@pytest.mark.parametrize('explicit_profile', [False, True])
def test_addition_product_pes_input_is_unimolecular(tmp_path, explicit_profile):
    from kinbot.pes import write_input
    from kinbot.species_routing import routing_name
    from kinbot.theory import resolve_profiles
    reactants = pair()
    structures = [[value for atom, xyz in zip(fragment.atom, fragment.geom)
                   for value in (str(atom), *map(float, xyz))]
                  for fragment in (reactants.fragA, reactants.fragB)]
    source = tmp_path / 'input.json'
    source.write_text(json.dumps(dict(bimol=1, barrier_threshold=50., me=0,
        qc='fc', fc_model_path='uma-m-1p1',
        families=['R_Addition_MultipleBond'], bimol_families=['R_Addition_MultipleBond'],
        charge=[0, 0], mult=[1, 2, 2],
        structure=structures,
        l1_profile={'calculator': 'fairchem', 'model_path': 'uma-m-1p1'})))
    if not explicit_profile:
        data = json.loads(source.read_text())
        del data['l1_profile']
        source.write_text(json.dumps(data))
    parent_profiles = resolve_profiles(Parameters(source).par)
    product = point('C[CH2]', 2)
    write_input(source, product, 70., None, str(tmp_path), 0)
    generated = next(tmp_path.glob(f'*/{routing_name(product)}.json'))
    par = Parameters(generated).par
    assert par['bimol'] == 0 and par['charge'] == 0 and par['mult'] == 2
    assert par['families'] == ['R_Addition_MultipleBond']
    assert par['l1_profile']['model_path'] == 'uma-m-1p1'
    assert par['title'] == routing_name(product)
    assert resolve_profiles(par) == parent_profiles
    # Restart generation must compare the child's unimolecular theory settings.
    write_input(source, product, 70., None, str(tmp_path), 0)
