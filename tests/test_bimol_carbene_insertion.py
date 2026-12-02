"""Carbene insertion products, spin conservation and reverse IRC assignment."""

from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from rdkit import Chem

from kinbot import bimol, bimol_insertion, bimol_scission, reac_family
from kinbot.bimol_association import enabled
from kinbot.irc import IRC
from kinbot.parameters import Parameters
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.stereo_identity import canonical_identity
from tests.test_bimol_addition import pair as radical_pair
from tests.test_bimol_cycloaddition import pair, setup_search


def insertions(species):
    par = dict(bimol=1, bimol_families=['carbene_insertion'], skip_families=[])
    return bimol_insertion.find_insertions(species, par)


@pytest.mark.parametrize('first,second,counts', [
    ('[CH2]', 'C', [4]), ('C', '[CH2]', [4]), ('[CH2]', 'CCC', [2, 6]),
    ('[CH2]', 'CO', [1, 3]), ('[CH2]', 'O', [2]), ('[CH2]', 'N', [3]),
    ('[CH2]', 'S', [2]), ('[CH2]', '[SiH4]', [4]), ('[CH2]', 'Cl', [1]),
    ('[CH2]', '[H][H]', [1]), ('[CH2]', 'C=C', [4]), ('C', 'C', []),
])
def test_distinct_hydrogens(first, second, counts):
    entries = insertions(pair(first, second))
    assert sorted(r['metadata']['site_degeneracy'] for r in entries) == counts


@pytest.mark.parametrize('substrate,smiles', [
    ('C', {'CC'}), ('CCC', {'CCCC', 'CC(C)C'}), ('CO', {'CCO', 'COC'}),
    ('O', {'CO'}), ('N', {'CN'}), ('S', {'CS'}), ('Cl', {'CCl'}),
    ('[SiH4]', {'C[SiH3]'}), ('C=C', {'C=CC'}), ('[H][H]', {'C'}),
])
def test_inserted_products(tmp_path, monkeypatch, substrate, smiles):
    species, _, _ = setup_search(tmp_path, monkeypatch, '[CH2]', substrate, 'carbene_insertion')
    states = species.bimol_product_searches
    products = [s['seed']['metadata']['product_smiles'][0] for s in states]
    assert {Chem.MolToSmiles(Chem.MolFromSmiles(p)) for p in products} == smiles
    for s in states:
        c, x, h = s['seed']['instance']
        assert s['point'].bond01[c, x] and s['point'].bond01[c, h]
        assert not s['point'].bond01[x, h]


def test_labelled_hydrogen_and_chiral_donor():
    species = pair('[CH2]', '[H][H]')
    species.fragB.isotopes = [1, 2]
    first, = insertions(species)
    species.fragB.isotopes.reverse()
    second, = insertions(species)
    assert first['stereopath_id'] == second['stereopath_id']
    assert first['instance'][1:] == second['instance'][1:][::-1]
    entries = insertions(pair('[CH2]', 'C[C@H](O)CC'))
    ch2_sites = [r for r in entries if r['metadata']['site_relations']['hydrogen'] == 'diastereotopic']
    assert len(ch2_sites) == 2
    assert not any(r['metadata']['allow_reflection'] for r in entries)


def test_two_faces_and_two_hydrogens_keep_four_configurations(tmp_path, monkeypatch):
    species, _, _ = setup_search(tmp_path, monkeypatch, 'F[C]Cl', 'CCO', 'carbene_insertion')
    methylene = [s for s in species.bimol_product_searches if s['seed']['instance'][1] == 4]
    assert len({canonical_identity(s['point'])['id'] for s in methylene}) == 4


def test_triplet_uses_abstraction_and_open_addition(tmp_path):
    from kinbot.bimol_adducts import _product_bonds
    input_file = tmp_path / 'input.json'
    input_file.write_text('{"barrier_threshold": 100}')
    par = Parameters(input_file, show_warnings=False).par
    par.update(bimol=1, bimol_families=['carbene_insertion', 'abstraction', 'R_Addition_MultipleBond'])
    for substrate in ('C', 'C=C'):
        species = radical_pair(substrate, '[CH2]', 3)
        ReactionFinderBimol(species, par, None).find_reactions()
        assert 'carbene_insertion' not in species.reac_type
        assert 'abstraction' in species.reac_type
        if substrate == 'C=C':
            addition = [r for r in species.reac_obj if r.family_name == 'R_Addition_MultipleBond']
            assert addition
            for reaction in addition:
                bonds = list(_product_bonds(species, reaction.instance))
                assert bonds
                for bond, partner in bonds:
                    c, target = reaction.instance[:2]
                    assert bond[c, target] == bond[target, partner] == 1
                    assert sum(bond[c]) == sum(bond[partner]) == 3


def test_selecting_only_insertion_for_noncarbenes_does_no_qc():
    from kinbot.bimol_association import prepare
    species = pair('C', 'O')
    qc = Mock()
    prepare(species, dict(bimol=1, bimol_families=['carbene_insertion']), qc)
    assert not qc.mock_calls


def test_unforced_search_and_exact_product_coverage(tmp_path, monkeypatch):
    from kinbot.bimol_association import product_key
    species, par, qc = setup_search(tmp_path, monkeypatch, '[CH2]', 'CO', 'carbene_insertion')
    assert enabled(par)
    assert not enabled(dict(par, skip_families=['barrierless']))
    assert not enabled(dict(par, skip_families=['carbene_insertion']))
    expected = species.bimol_product_searches[0]['point']
    other = species.bimol_product_searches[1]['point']
    # A new run knows only the first configured product from unforced approach.
    (tmp_path / 'fresh').mkdir()
    monkeypatch.chdir(tmp_path / 'fresh')
    species.bimol_associations = [dict(validated=True, products=[expected])]
    bimol_scission.initialize_product_searches(species, par, qc)
    assert [product_key([s['point']]) for s in species.bimol_product_searches] == [product_key([other])]


@pytest.mark.parametrize('substrate', ['C', 'O', 'Cl', '[H][H]'])
def test_l1_reverse_template_and_promotion(tmp_path, monkeypatch, substrate):
    species, par, qc = setup_search(tmp_path, monkeypatch, '[CH2]', substrate, 'carbene_insertion')
    state, = species.bimol_product_searches
    c, x, h = state['seed']['instance']
    bimol._initialize_pose_searches(species, par)
    assert not species.bimol_pose_searches
    assert bimol_scission.advance_product_searches(species, par, qc)

    def carry(reaction, step, command, bimol):
        assert reaction.search_from_product and bimol == 0
        np.testing.assert_array_equal(reaction.species.geom, qc.db.get(name=state['job']).positions)
        if substrate == '[H][H]':
            assert reaction.family_name == 'h2elim'
            assert list(reaction.instance) == [x, c, h]
        else:
            assert reaction.family_name == 'r12insertion'
            assert list(reaction.instance) == [c, x, h]
            _, _, changes, _ = reaction.get_constraints(reaction.max_step-1, reaction.species.geom)
            lengths = {frozenset((a-1, b-1)): d for a, b, d in changes}
            assert lengths[frozenset((c, h))] == pytest.approx(1.7)
            xh = 1.09 if substrate == 'C' else np.linalg.norm(species.geom[x] - species.geom[h])
            assert lengths[frozenset((x, h))] == pytest.approx(xh)
            assert lengths[frozenset((c, x))] > 1.9
        qc.db.write(Atoms(species.atom, positions=reaction.species.geom), name=reaction.instance_name,
                    data=dict(status='normal', energy=-99., zpe=.01,
                              frequencies=[-500.] + [100.] * (3 * species.natom - 7)))
        return reaction.max_step + 1

    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    variant = species.reac_obj[-1]
    assert list(variant.instance) == list(species.reac_inst[-1]) == [c, x, h]
    assert variant.expected_insertion_product['id'] == canonical_identity(state['point'])['id']
    assert all(call.args[0] == 'l1' for call in qc.for_level.call_args_list)
    qc.get_qc_geom = Mock(side_effect=[(0, species.geom), (0, state['point'].geom)])
    result = IRC(variant, par).irc2stationary_pt()
    assert result.initial_reactant_connected and result.product_matches_expected


def test_different_stereochemical_product_is_retained(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch, 'F[C]Cl', 'CCO', 'carbene_insertion')
    states = [s for s in species.bimol_product_searches if s['seed']['instance'][1] == 4]
    target, other = states[:2]
    rxn = target['reaction']
    rxn.expected_insertion_product = canonical_identity(target['point'])
    qc.get_qc_geom = Mock(side_effect=[(0, species.geom), (0, other['point'].geom)])
    result = IRC(rxn, par).irc2stationary_pt()
    assert result.initial_reactant_connected and not result.product_matches_expected
    assert canonical_identity(result.product)['id'] == canonical_identity(other['point'])['id']


@pytest.mark.parametrize('data', [dict(converged=False), dict(frequencies=[100.]), dict(frequencies=[-500.] * 18)])
def test_invalid_ethane_minimum_stops_reverse_search(tmp_path, monkeypatch, data):
    species, par, qc = setup_search(tmp_path, monkeypatch, '[CH2]', 'C', 'carbene_insertion')
    state, = species.bimol_product_searches
    assert bimol_scission.advance_product_searches(species, par, qc)
    row = qc.db.get(name=state['job'])
    qc.db.update(row.id, data=dict(row.data, **data))
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert 'scission' not in state
    assert not bimol_scission.advance_addition_fallbacks(species, par, qc)
    assert not getattr(species, 'bimol_associations', [])


@pytest.mark.parametrize('calculator', ['gauss', 'qchem', 'orca', 'fc'])
def test_controller_writes_selected_l1_reverse_worker(tmp_path, monkeypatch, calculator):
    import ast
    from pathlib import Path
    from kinbot import fairchem_utils
    from kinbot.qc import QuantumChemistry

    species, par, _ = setup_search(tmp_path, monkeypatch, '[CH2]', 'O', 'carbene_insertion')
    state, = species.bimol_product_searches
    par.update(qc=calculator, queuing='local', error_missing_local=0, fc_model_path='uma-m-1p1',
               method='hf', basis='sto-3g')
    qc = QuantumChemistry(par, profile_backend=True)
    qc.submit_qc = Mock(return_value=1)
    qc.check_qc = Mock(return_value=0)
    qc.is_in_database = Mock(return_value=False)
    name = 'insertion_scission_test'
    rxn = bimol_insertion.reverse_reaction(state['point'], qc, par, state['seed'], name, species)
    rxn.search_from_product = True
    end = reac_family.carry_out_reaction(rxn, 0, '', bimol=0)
    assert end == (rxn.max_step if calculator == 'fc' else 1)
    script = Path(name + '.py').read_text()
    ast.parse(script)
    qc.submit_qc.assert_called_once()
    if calculator != 'fc':
        return
    assignments = {n.targets[0].id: n.value for n in ast.parse(script).body
                   if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)}
    reverse = ast.literal_eval(assignments['reverse'])
    assert reverse['family'] == rxn.family_name
    assert reverse['insertion_distances'] == rxn.insertion_distances
    assert 'uma-m-1p1' in script and script.count('load_predictor(') == 1
    mol = Atoms(species.atom, positions=ast.literal_eval(next(k.value for k
                in assignments['mol'].keywords if k.arg == 'positions')))
    mol.info.update(charge=0, spin=1)
    from ase.calculators.calculator import Calculator
    mol.calc = Calculator()
    # Compare all twelve coordinate changes with the ordinary template. Only
    # the electronic optimization between steps is omitted.
    current = mol.positions.copy()
    expected_steps = []
    for step in range(1, rxn.max_step):
        _, current, _, _, _ = reac_family.prepare_constraints(rxn, step, current.copy())
        expected_steps.append(current.copy())
    actual_steps = []

    def save_step(atoms, *args, **kwargs):
        actual_steps.append(atoms.positions.copy())
        return float(len(actual_steps))

    monkeypatch.setattr(fairchem_utils, 'constrained_ts_step', save_step)
    assert fairchem_utils.remaining_reverse_steps(mol, reverse, name, {}) == rxn.max_step - 1
    np.testing.assert_allclose(actual_steps, expected_steps, atol=1.e-9)


def test_irc_keeps_deuterium_on_product(tmp_path, monkeypatch):
    _, par, qc = setup_search(tmp_path, monkeypatch, '[CH2]', '[H][H]', 'carbene_insertion')
    species = pair('[CH2]', '[H][H]')
    species.fragB.isotopes = [0, 2]
    ReactionFinderBimol(species, par, qc).find_reactions()
    bimol_scission.initialize_product_searches(species, par, qc)
    state = species.bimol_product_searches[-1]
    rxn = state['reaction']
    rxn.expected_insertion_product = canonical_identity(state['point'])
    qc.get_qc_geom = Mock(side_effect=[(0, state['point'].geom), (0, species.geom)])
    result = IRC(rxn, par).irc2stationary_pt()
    assert result.initial_reactant_connected and result.product_matches_expected
    assert result.product.isotopes[-1] == result.reactant.isotopes[-1] == 2


def test_reverse_search_uses_one_selected_l1_product_per_propane_site(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from kinbot import optimize

    species, par, qc = setup_search(tmp_path, monkeypatch, '[CH2]', 'CCC', 'carbene_insertion')
    par['conformer_search'] = 1
    assert bimol_scission.advance_product_searches(species, par, qc)
    qc.publish_result = Mock()
    selected_geometries = {}

    def select(point, parameters, backend, *, conformers_only):
        assert conformers_only and backend is qc and parameters['optical_population'] == 'specified'
        name = point.bimol_product_job + '_selected'
        geom = point.geom + [1., -1., 2.]
        qc.db.write(Atoms(point.atom, positions=geom), name=name,
                    data=dict(status='normal', energy=-100.001, zpe=.01,
                              frequencies=[100.] * (3 * point.natom - 6)))
        selected_geometries[name] = geom
        return SimpleNamespace(do_optimization=Mock(), shigh=0, sconf=1, selected_job=name)

    monkeypatch.setattr(optimize, 'Optimize', select)
    steps = Mock(return_value=1)
    monkeypatch.setattr(reac_family, 'carry_out_reaction', steps)
    assert bimol_scission.advance_product_searches(species, par, qc)
    assert len(selected_geometries) == steps.call_count == 2
    for state in species.bimol_product_searches:
        np.testing.assert_array_equal(state['scission'].species.geom, selected_geometries[state['job']])


def test_unexpected_h_transfer_is_retained(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch, '[CH2]', 'C', 'carbene_insertion')
    state, = species.bimol_product_searches
    rxn = state['reaction']
    rxn.expected_insertion_product = canonical_identity(state['point'])
    # Stretch only ethane's C-C bond to construct the two methyl endpoints
    # of a competing H-transfer pathway in the original atom order.
    c, x, _ = state['seed']['instance']
    methyls = state['point'].geom.copy()
    move = [c, *[i for i in np.flatnonzero(state['point'].bond01[c]) if i != x]]
    axis = methyls[c] - methyls[x]
    methyls[move] += 7. * axis / np.linalg.norm(axis)
    qc.get_qc_geom = Mock(side_effect=[(0, species.geom), (0, methyls)])
    result = IRC(rxn, par).irc2stationary_pt()
    assert result.initial_reactant_connected and not result.product_matches_expected
    assert not result.product.bond01[c, x]
    assert sum(result.product.bond01[c]) == sum(result.product.bond01[x]) == 3
