"""Observed left wells retain their actual calculation names and properties."""
from types import SimpleNamespace as NS
from unittest.mock import Mock

import numpy as np
from ase import Atoms
from ase.db import connect

from kinbot import bimol, constants
from kinbot.parameters import Parameters
from kinbot.reaction_generator import ReactionGenerator
from tests.test_bimol_addition import pair, enumerate_sites
from tests.test_bimol_observed_products import addition_product


def left_well_record(tmp_path, monkeypatch, converged=True):
    monkeypatch.chdir(tmp_path)
    (tmp_path/'input.json').write_text('{"barrier_threshold": 60, "bimol": 0, '
        '"high_level": 0, "conformer_search": 0, "rotor_scan": 0, "me": 0}')
    par = Parameters(tmp_path/'input.json').par
    par['bimol'] = 1
    species = pair('C=CC', '[OH]')
    enumerate_sites(species)
    reaction = species.reac_obj[0]
    left = addition_product(species, species.fragA.natom, 1)
    left.name = 'observed_saddle_final_l1_hash_IRC_F_prod'
    original = left.geom.copy()
    reaction.irc_reactant = left
    reaction.initial_reactant_connected = False
    species.reac_ts_done = [2] * len(species.reac_obj)
    db = connect('kinbot.db')
    row_id = db.write(Atoms(left.atom, positions=left.geom), name=left.name,
        data=dict(status='normal', energy=-100./constants.EVtoHARTREE,
                  zpe=.1, frequencies=[200.]*(3*left.natom-6),
                  endpoint_converged=converged, backend='fc', method='test'))
    qc = NS(db=db, par=par,
        for_job=lambda name: NS(theory_level='l1', qc='fc'),
        qc_opt=Mock(side_effect=AssertionError('unnecessary fragment job')),
        qc_freq=Mock(side_effect=AssertionError('unnecessary frequency job')),
        publish_result=Mock())
    generator = ReactionGenerator(species, par, qc, 'input.json')
    return generator, reaction, qc, row_id, left.name, original


def test_connected_left_well_reuses_named_irc_record_with_real_optimize(tmp_path, monkeypatch):
    generator, reaction, qc, row_id, job, original = left_well_record(tmp_path, monkeypatch)
    assert generator._advance_observed_reactants(0, reaction)
    assert len(reaction.reactant_opt) == 1
    optimization = reaction.reactant_opt[0]
    assert optimization.shir == optimization.shigh == 1
    assert optimization.selected_job == job
    assert optimization.species.source_row_id == row_id
    assert np.isclose(optimization.species.energy, -100.)
    assert optimization.species.zpe == .1
    assert optimization.species is not reaction.observed_reactants[0]
    np.testing.assert_array_equal(reaction.irc_reactant.geom, original)
    assert generator._advance_observed_reactants(0, reaction)
    qc.qc_opt.assert_not_called()


def test_unconverged_observed_left_endpoint_gets_an_ordinary_minimum_job(tmp_path, monkeypatch):
    from kinbot.species_routing import routing_name
    generator, reaction, qc, row_id, job, original = left_well_record(
        tmp_path, monkeypatch, converged=False)
    qc.qc_opt = Mock()
    qc.check_qc = Mock(return_value='running')
    assert not generator._advance_observed_reactants(0, reaction)
    assert not reaction.reactant_opt
    qc.qc_opt.assert_called_once()
    point = qc.qc_opt.call_args.args[0]
    replacement = routing_name(point) + '_well'
    assert replacement != job
    qc.db.write(Atoms(point.atom, positions=point.geom), name=replacement,
        data=dict(status='normal', energy=-100./constants.EVtoHARTREE,
                  zpe=.1, frequencies=[200.]*(3*point.natom-6),
                  converged=True, backend='fc', method='test'))
    qc.check_qc.return_value = 'normal'
    assert generator._advance_observed_reactants(0, reaction)
    assert reaction.reactant_opt[0].selected_job == replacement


def test_l0_two_adducts_are_valid_without_original_reactants(tmp_path, monkeypatch):
    species = pair('C=CC', '[OH]')
    enumerate_sites(species)
    reaction = species.reac_obj[0]
    points = [addition_product(species, species.fragA.natom, i) for i in (0, 1)]
    endpoints = [dict(state='unexpected', converged=True,
        geometry_angstrom=point.geom.tolist(), bonds=np.argwhere(np.triu(point.bond01, 1)).tolist(),
        direction=direction) for point, direction in zip(points, ('forward','reverse'))]
    monkeypatch.setattr(bimol, '_irc_endpoints', lambda *args: endpoints)
    data = reaction.get_bimol_search_data()
    validation = bimol.validate_candidate(species, species.geom,
        data['formed_bonds'], data['broken_bonds'], None, tmp_path)
    assert validation['valid']
    assert not validation['initial_reactant_connected']
    assert not bimol._requested_reactant_configuration(species, validation, 'specified')
    assert len(bimol._l0_endpoint_identities(reaction, validation)) == 2


def test_methane_methyl_h_exchange_is_retained_despite_equal_chemical_identity(tmp_path, monkeypatch):
    from kinbot.irc import IRC, BimolecularIRCResult
    from kinbot.reactions.reac_abstraction import Abstraction
    from kinbot.stereo_identity import canonical_identity
    species = pair('C', '[CH3]')
    radical = species.fragA.natom
    product_geom = species.geom.copy()
    direction = bimol.open_directions(species.fragB, species.fragB.geom, 0)[0]
    product_geom[1] = species.geom[radical] + 1.09 * direction
    from kinbot.stationary_pt import StationaryPoint
    product = StationaryPoint('exchange', 0, 2, atom=species.atom, geom=product_geom)
    product.characterize()
    assert canonical_identity(species)['id'] == canonical_identity(product)['id']
    assert not np.array_equal(species.bond01, product.bond01)
    reaction = Abstraction(species, None, {}, [radical, 1, 0], 'exchange_ts')
    reaction.qc = NS(for_level=lambda level: reaction.qc,
        get_qc_geom=lambda name, *args, **kwargs: (0,
            species.geom if '_IRC_F_' in name else product.geom))
    result = IRC(reaction, {'bimol': 1}).irc2stationary_pt()
    assert isinstance(result, BimolecularIRCResult)
    assert result.initial_reactant_connected
    endpoints = [dict(state=state, converged=True, geometry_angstrom=point.geom.tolist())
                 for state, point in [('reactant', species), ('product', product)]]
    monkeypatch.setattr(bimol, '_irc_endpoints', lambda *args: endpoints)
    data = reaction.get_bimol_search_data()
    validation = bimol.validate_candidate(species, species.geom,
        data['formed_bonds'], data['broken_bonds'], None, tmp_path)
    assert validation['valid'] and validation['initial_reactant_connected']
