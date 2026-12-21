"""Declared cation H2 losses reuse fragment optimization without a TS job."""
import json

import numpy as np
import pytest
from ase.build import molecule
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reaction_finder import ReactionFinder
from kinbot.reaction_generator import ReactionGenerator
from kinbot.reactions.reac_h2_elim_barrierless import H2ElimBarrierless
from kinbot.reactions.reac_homolytic_scission import HS
from kinbot.stationary_pt import StationaryPoint
from kinbot.vrc_tst_scan import UnsupportedVRCScan, VTS


def benzenium(charge=1):
    molecule = Chem.AddHs(Chem.MolFromSmiles('C1C=CC=C[CH+]1'))
    assert AllChem.EmbedMolecule(molecule, randomSeed=312) == 0
    point = StationaryPoint('benzenium', charge, 1 if charge else 2,
        atom=[atom.GetSymbol() for atom in molecule.GetAtoms()],
        geom=molecule.GetConformer().GetPositions())
    point.characterize()
    return point


def test_benzenium_addition_fits_angle_with_requested_bond_length():
    from ase import Atoms
    from scipy.spatial.distance import pdist
    from kinbot.modify_geom import modify_coordinates
    from kinbot.reactions.reac_R_Addition_MultipleBond import RAdditionMultipleBond

    point = benzenium()
    rxn = RAdditionMultipleBond(point, None, {}, [5, 0, 1], 'R_Addition_MultipleBond_6_1_2')
    _, _, changes, _ = rxn.get_constraints(0, point.geom)
    targets = [[*(i - 1 for i in indices), value] for *indices, value in changes]
    ok, geom = modify_coordinates(point, rxn.instance_name, point.geom, targets, point.bond)
    atoms = Atoms(list(point.atom), geom)
    assert ok and min(pdist(geom[:6])) > 1.
    assert atoms.get_angle(5, 0, 1) == pytest.approx(90., abs=.05)
    assert atoms.get_distance(0, 1) == pytest.approx(targets[1][-1], abs=.001)


def find(point, tmp_path, **settings):
    filename = tmp_path / 'input.json'
    options = dict(barrier_threshold=100.,
        families=['h2_elim_barrierless'], ringrange=[4, 9])
    options.update(settings)
    filename.write_text(json.dumps(options))
    par = Parameters(filename, show_warnings=False).par
    ReactionFinder(point, par, None).find_reactions()
    return par


@pytest.mark.parametrize('charge, count', [(1, 1), (0, 0), (-1, 0)])
def test_same_carbon_pair_only_for_cations(tmp_path, charge, count):
    point = benzenium(charge)
    find(point, tmp_path)
    assert len(point.reac_obj) == count
    if count:
        reaction = point.reac_obj[0]
        first, carbon, second = reaction.instance
        assert point.atom[carbon] == 'C'
        assert point.atom[first] == point.atom[second] == 'H'
        assert point.bond[first, carbon] == point.bond[second, carbon] == 1
        assert reaction.scan == reaction.max_step == 0


def test_declared_family_can_be_disabled(tmp_path):
    point = benzenium()
    find(point, tmp_path, families=['all'], skip_families=['h2_elim_barrierless'])
    assert 'h2_elim_barrierless' not in point.reac_type


@pytest.mark.parametrize('reactant', ['benzenium', 'ethane cation'])
def test_h2_searches_select_the_same_1_1_sites(tmp_path, reactant):
    if reactant == 'benzenium':
        point = benzenium()
    else:
        point = StationaryPoint.from_ase_atoms(molecule('C2H6'), charge=1, mult=2)
        point.characterize()
    find(point, tmp_path, families=['h2_elim', 'h2_elim_barrierless'], ringrange=[3, 4])
    sites = {'h2_elim': set(), 'h2_elim_barrierless': set()}
    for family, (first, carbon, second) in zip(point.reac_type, point.reac_inst):
        sites[family].add((carbon, min(first, second), max(first, second)))
    assert len(sites['h2_elim']) == 1
    assert sites['h2_elim'] == sites['h2_elim_barrierless']


def test_h2_geometry_charge_choices_and_parent_are_preserved(tmp_path):
    point = benzenium()
    find(point, tmp_path)
    original_geom = point.geom.copy()
    original_bond = point.bond.copy()
    reaction = point.reac_obj[0]
    product = reaction.get_barrierless_product()
    first, carbon, second = reaction.instance
    assert product.name == reaction.instance_name + '_prod'
    assert product.bond[first, carbon] == product.bond[second, carbon] == 0
    assert product.bond[first, second] == 1
    assert np.linalg.norm(product.geom[first] - product.geom[second]) == pytest.approx(.74)
    fragments, _ = product.start_multi_molecular(vary_charge=True)
    assert sorted((frag.natom, frag.charge, frag.mult) for frag in fragments) == [
        (2, 0, 1), (2, 1, 2), (11, 0, 2), (11, 1, 1)]
    np.testing.assert_array_equal(point.geom, original_geom)
    np.testing.assert_array_equal(point.bond, original_bond)


def test_homolytic_scission_still_only_deletes_its_bond(tmp_path):
    point = benzenium()
    par = find(point, tmp_path)
    reaction = HS(point, None, par, [0, 1], 'hom_sci_1_2')
    product = reaction.get_barrierless_product()
    expected = point.bond.copy()
    expected[0, 1] = expected[1, 0] = 0
    np.testing.assert_array_equal(product.bond, expected)
    np.testing.assert_array_equal(product.geom, point.geom)


def test_controller_starts_product_optimization_without_a_saddle(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    point = benzenium()
    par = find(point, tmp_path)
    qc = QuantumChemistry(par)
    qc.check_qc = lambda name: 0

    class ProductSubmitted(Exception):
        pass

    def submit(fragment, geometry, **kwargs):
        assert fragment.natom in (2, 11)
        assert kwargs['initial_product']
        raise ProductSubmitted

    qc.qc_opt = submit
    with pytest.raises(ProductSubmitted):
        ReactionGenerator(point, par, qc, 'input.json').generate()
    assert point.reac_ts_done == [2]
    assert point.reac_obj[0].ts is None
    assert isinstance(point.reac_obj[0], H2ElimBarrierless)


def test_dication_skips_h2_family_before_any_product_job(tmp_path, caplog):
    parent = benzenium(2)
    parent.mult = 2
    parent.calc_chemid()
    find(parent, tmp_path)
    assert parent.reac_inst == []
    assert caplog.text.count('cannot compare charge splitting') == 1


def test_bridge_with_double_bond_rejects_one_h_pair_and_continues(tmp_path, monkeypatch):
    from pathlib import Path

    monkeypatch.chdir(tmp_path)
    coordinates = json.loads((Path(__file__).parent/'reference/hydrogen_bridges.json').read_text())['ethyl']
    parent = StationaryPoint('bridged ethyl', 1, 1, atom=coordinates['atom'],
                             geom=np.array(coordinates['geom']))
    parent.characterize()
    par = find(parent, tmp_path)
    a, h, b = parent.hydrogen_bridges[0]
    # Reproduce the reported unsupported bonding after the ordinary finder
    # identified the two distinct H pairs in bridged ethyl.
    for matrix in parent.bonds:
        matrix[a, b] = matrix[b, a] = 2
    bridge, terminal = parent.reac_obj
    assert h in bridge.instance and h not in terminal.instance
    qc = QuantumChemistry(par)
    qc.check_qc = lambda job: 0

    class OtherPairReached(Exception):
        pass

    def submit(*args, **kwargs):
        raise OtherPairReached

    qc.qc_opt = submit
    with pytest.raises(OtherPairReached):
        ReactionGenerator(parent, par, qc, 'input.json').generate()
    assert parent.reac_ts_done == [-999, 2]
    assert bridge.instance_name in bridge.product_warnings[0]
    assert 'No localized carbon bonding' in bridge.product_warnings[0]


@pytest.mark.parametrize('option', ['vrc_tst_scan', 'vrc_tst_noscan'])
def test_vrc_refuses_barrierless_h2_loss_before_fragment_optimization(tmp_path, option):
    point = benzenium()
    par = find(point, tmp_path)
    reaction = point.reac_obj[0].instance_name
    par[option] = {str(point.chemid): [reaction]}
    scanner = VTS(point, par, None)
    with pytest.raises(UnsupportedVRCScan, match='not supported for h2_elim_barrierless'):
        scanner.calculate_correction_potentials()


def test_h2_loss_gaussian_input_has_no_saddle_optimization(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    point = benzenium()
    par = find(point, tmp_path)
    qc = QuantumChemistry(par)
    reaction = point.reac_obj[0].instance_name
    assert 'opt' not in qc.get_qc_arguments(reaction, point.mult, point.charge, point.nel, ts=1)
    assert 'opt' in qc.get_qc_arguments(reaction.replace('h2_elim_barrierless', 'h2_elim'),
                                        point.mult, point.charge, point.nel, ts=1)
