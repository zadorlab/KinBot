"""Cation product handling and spectator bridges across bimolecular copies."""
import copy
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms

from kinbot import bimol, constants
from kinbot.qc import QuantumChemistry
from kinbot.reaction_generator import ReactionGenerator
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint
from tests.test_h2_product_states import ethyl_endpoint
from tests.test_hydrogen_bridges import point


def test_h2_exit_reaches_product_refinement_without_a_saddle(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    parent, endpoint, par = ethyl_endpoint(tmp_path, mult=1)
    products, _ = endpoint.start_multi_molecular()
    parent.energy = parent.start_energy = -12.
    parent.zpe = parent.start_zpe = 0.
    reaction = SimpleNamespace(instance_name='ethyl_h2_elim_barrierless',
        species=parent, products=products, prod_opt=[], do_vdW=False,
        irc_prod=endpoint, irc_product_reference=endpoint)
    parent.reac_obj, parent.reac_inst = [reaction], [[2, 0, 3]]
    parent.reac_type = ['h2_elim_barrierless']
    parent.reac_name, parent.reac_step, parent.reac_ts_done = [reaction.instance_name], [0], [3]
    qc = QuantumChemistry(par)
    for product in products:
        qc.db.write(Atoms(product.atom, positions=product.geom),
            name=routing_name(product)+'_well', data=dict(status='normal',
                energy=-1./constants.EVtoHARTREE, zpe=0.,
                frequencies=[100.] * max(1, 3*product.natom-6)))

    qc.check_qc = lambda job: ('normal' if qc.db.count(name=job) else 0)

    class ReachedProductRefinement(Exception):
        pass

    def optimize(product, *args, **kwargs):
        assert product in reaction.products
        assert reaction.ts.wellorts == 1
        np.testing.assert_array_equal(reaction.ts.geom, parent.geom)
        raise ReachedProductRefinement

    monkeypatch.setattr('kinbot.reaction_generator.Optimize', optimize)
    with pytest.raises(ReachedProductRefinement):
        ReactionGenerator(parent, par, qc, 'input.json').generate()


def spectator_endpoints():
    cation = point('ethyl')
    atoms = list(cation.atom) + ['O', 'H']
    geometry = np.vstack((cation.geom, [[6., 0., 0.], [6., .97, 0.]]))
    reactant = StationaryPoint('bridged ion and OH', 1, 2, atom=atoms, geom=geometry)
    reactant.characterize()
    # Transfer a terminal H; the pre-existing bridging H stays in place.
    bridge_h = {hydrogen for _, hydrogen, _ in reactant.hydrogen_bridges}
    transferred = next(i for i, atom in enumerate(cation.atom)
                       if atom == 'H' and i not in bridge_h)
    geometry = geometry.copy()
    geometry[transferred] = [6.94, -.24, 0.]
    product = StationaryPoint('bridged radical ion and water', 1, 2, atom=atoms, geom=geometry)
    product.characterize()
    assert reactant.hydrogen_bridges == product.hydrogen_bridges
    return reactant, product


def test_bimolecular_ts_and_final_irc_keep_a_spectator_bridge(monkeypatch):
    reactant, product = spectator_endpoints()
    reaction = SimpleNamespace(instance_name='spectator_bridge_abstraction',
        species=reactant)
    qc = SimpleNamespace(get_qc_geom=lambda *args: (0, reactant.geom.copy()))
    def load(species, *args):
        species.freq = [-1000.] + [100.] * (3*species.natom-7)
        species.energy, species.zpe = -100., .01
    monkeypatch.setattr(bimol, 'load_calculation_record', load)
    monkeypatch.setattr(bimol, '_l0_endpoint_species', lambda _: (reactant, product))
    ts = bimol.build_bimolecular_ts(reaction, qc)
    assert ts.hydrogen_bridges == reactant.hydrogen_bridges
    assert all(hydrogen not in cycle for cycle in ts.cycle_chain
               for _, hydrogen, _ in ts.hydrogen_bridges)
    reaction.irc_reactant, reaction.irc_prod = reactant, product
    bimol.update_ts_topology_from_irc(reaction)
    assert ts.hydrogen_bridges == reactant.hydrogen_bridges
    clone = copy.copy(ts)
    from kinbot.hydrogen_bridges import copy_ts_bridges
    copy_ts_bridges(ts, clone)
    assert clone.hydrogen_bridges == ts.hydrogen_bridges


@pytest.mark.parametrize('distance, retained', [(1.49, True), (1.51, False)])
def test_spectator_bridge_must_fit_the_current_ts_geometry(monkeypatch, distance, retained):
    reactant, product = spectator_endpoints()
    first, hydrogen, second = reactant.hydrogen_bridges[0]
    geometry = reactant.geom.copy()
    middle = (geometry[first]+geometry[second])/2.
    axis = geometry[second]-geometry[first]
    half = np.linalg.norm(axis)/2.
    perpendicular = geometry[hydrogen]-middle
    perpendicular -= np.dot(perpendicular, axis)/np.dot(axis, axis)*axis
    geometry[hydrogen] = middle + perpendicular/np.linalg.norm(perpendicular)*np.sqrt(distance**2-half**2)
    reaction = SimpleNamespace(instance_name='bridge_geometry_check', species=reactant)
    qc = SimpleNamespace(get_qc_geom=lambda *args: (0, geometry.copy()))
    monkeypatch.setattr(bimol, '_l0_endpoint_species', lambda _: (reactant, product))
    monkeypatch.setattr(bimol, 'load_calculation_record', lambda *args: None)
    # These tests isolate copying already confirmed contacts; they do not
    # claim that the displaced geometry is a calculated reaction saddle.
    from kinbot.reaction_path import prepare_ts_context
    monkeypatch.setattr('kinbot.reaction_path.prepare_stereopath', prepare_ts_context)
    monkeypatch.setattr(bimol, 'assign_observed_site', lambda *args: None)
    ts = bimol.build_bimolecular_ts(reaction, qc)
    assert bool(ts.hydrogen_bridges) is retained
    reaction.irc_reactant, reaction.irc_prod = reactant, product
    bimol.update_ts_topology_from_irc(reaction)
    assert bool(ts.hydrogen_bridges) is retained


def test_l0_endpoint_classification_keeps_an_existing_bridge(tmp_path, monkeypatch):
    reactant, product = spectator_endpoints()
    cation = point('ethyl')
    hydroxyl = StationaryPoint('OH', 0, 2, atom=['O', 'H'], geom=reactant.geom[-2:])
    hydroxyl.characterize()
    reactant.fragA, reactant.fragB = cation, hydroxyl
    before = {(i, j) for i in range(reactant.natom)
              for j in range(i+1, reactant.natom) if reactant.bond01[i, j]}
    after = {(i, j) for i in range(product.natom)
             for j in range(i+1, product.natom) if product.bond01[i, j]}
    formed, broken = sorted(after-before), sorted(before-after)
    expected = (*bimol._expected_graphs(reactant, formed, broken), formed, broken)

    class StationaryOptimizer:
        def __init__(self, *args, **kwargs):
            pass

        def run(self, **kwargs):
            return True

    monkeypatch.setattr(bimol, 'Sella', StationaryOptimizer)
    endpoints = []
    for name, geometry in (('reactant', reactant.geom), ('product', product.geom)):
        atoms = Atoms(reactant.atom, positions=geometry,
                      info=dict(charge=reactant.charge, spin=reactant.mult))
        directory = tmp_path/name
        directory.mkdir()
        result, _ = bimol._endpoint(atoms, None, bimol._search_settings(None), expected, directory)
        assert result['state'] == name
        assert result['configured_identity']['status'] == 'assigned'
        # The original force-search graph deliberately retains its cutoff.
        assert bimol._bond_graph(atoms) != bimol._endpoint_graph(atoms)
        endpoints.append(result)
    assert bimol.matches_expected_product(reactant, product.geom, formed, broken)
    monkeypatch.setattr(bimol, '_irc_endpoints', lambda *args: endpoints)
    result = bimol.validate_candidate(reactant, reactant.geom, formed, broken,
                                      None, tmp_path/'validation')
    assert result['valid']
    assert result['initial_reactant_connected']
    assert result['product_matches_expected']
