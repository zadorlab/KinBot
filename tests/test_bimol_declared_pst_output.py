"""Assumed addition capture keeps its warning and yields to actual chemistry."""
import copy
import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import numpy as np
import pytest

from kinbot import postprocess
from kinbot.bimol_mess import BimolecularMESS
from kinbot.bimol_network import BimolecularNetwork
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint
from tests.test_bimol_addition import point
from tests.test_bimol_addition_mess import analytic_data, association_records
from tests.test_bimol_association_mess import (capture_records, competing_records,
                                            abstraction_pair, methane_pair, metadata)
from tests.test_bimol_mess import parameters
from tests.test_bimol_observed_network import migration_network


WARNING = ('No entrance saddle was found by reverse beta scission or forward '
           'force searches. Assigning assumed PST capture from the stable intended adduct; '
           'barrierless association was not established.')


def declared(record):
    result = dict(record, declared=True, warning=WARNING,
                  reaction='example_R_Addition_MultipleBond')
    result.pop('start_distance', None)
    return result


def declared_records():
    records = capture_records()
    records['rate_models']['associations'] = [
        declared(record) for record in records['rate_models']['associations']]
    return records


def test_network_records_declared_capture_without_a_saddle_or_approach():
    species = methane_pair()
    species.bimol_associations = [declared(species.bimol_associations[0])]
    network = BimolecularNetwork(species, {})
    record = network.as_dict()
    assert record['transitions'] == []
    assert len(record['associations']) == 1
    assert record['associations'][0]['declared'] is True
    assert record['associations'][0]['warning'] == WARNING
    assert record['rate_models']['associations'][0]['declared'] is True
    assert record['rate_models']['associations'][0]['warning'] == WARNING
    assert len(record['connections']) == 1
    assert not any('start_distance' in item
                   for item in record['associations'][0]['observations'])


@pytest.mark.parametrize('reverse', [False, True])
def test_independent_association_takes_precedence_over_lower_energy_declaration(reverse):
    species = methane_pair()
    independent = species.bimol_associations[0]
    fallback = copy.deepcopy(independent)
    fallback['products'][0].energy -= .01
    fallback['source_job'] = 'declared_minimum'
    fallback = declared(fallback)
    species.bimol_associations = ([fallback, independent] if reverse
                                 else [independent, fallback])
    records = BimolecularNetwork(species, {}).as_dict()
    association = records['rate_models']['associations'][0]
    assert not association.get('declared', False)
    assert len(association['observations']) == 2
    well = next(node for node in records['nodes'] if node['kind'] == 'well')
    assert well['stationary_point']['energy'] == pytest.approx(-2.11)


def test_independent_association_to_one_diastereomer_does_not_mask_other_declaration(
        tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    first, second = point('C=C[C@H](O)C', 1), point('[OH]', 2)
    analytic_data(first, -1.)
    analytic_data(second, -1.)
    second.freq = second.reduced_freqs = [1000.]
    parent = StationaryPoint('chiral reactants', 0, 2,
        atom=[*first.atom, *second.atom],
        geom=np.vstack((first.geom, second.geom + [10., 0., 0.])),
        fragA=first, fragB=second)
    parent.characterize()
    parent.energy, parent.zpe = -2., 0.
    parent.bimol_associations = []
    for index, smiles in enumerate(['[CH2][C@H](O)[C@H](O)C',
                                   '[CH2][C@@H](O)[C@H](O)C']):
        product = point(smiles, 2)
        analytic_data(product, -2.1-index*.01)
        record = dict(products=[product], reactants=[first, second],
            source_job=f'face_{index}', start_distance=4., validated=True, level='L1')
        parent.bimol_associations.append(declared(record) if index else record)
    records = BimolecularNetwork(parent, {}).as_dict()
    assert len(records['associations']) == 2
    assert sum(record.get('declared', False) for record in records['associations']) == 1
    writer = BimolecularMESS(parameters(tmp_path), json.loads(json.dumps(records)))
    writer.write_input()
    assert len(writer.mess_jobs) == 2
    assert WARNING in '\n'.join(writer.warnings)
    fractions = metadata()['association_capture_allocation'][0]['direct_adducts']
    assert [record['fraction'] for record in fractions] == [.5, .5]


@pytest.mark.parametrize('reactants', [methane_pair, abstraction_pair])
def test_farther_check_warning_reaches_summary_and_each_capture_model(tmp_path, monkeypatch, reactants):
    monkeypatch.chdir(tmp_path)
    species = reactants()
    approach = species.bimol_associations[0]
    warning = 'L1 pose p0002 from 4.00 A formed the product. 0 of 1 checks from 4.50 A confirmed the same product.'
    approach.update(warning=warning, farther_approach_confirmed=False, reaction_energy_kcal=-27.)
    postprocess.create_summary_file(species, SimpleNamespace(qc='fc'), dict(bimol=1, high_level=0))
    assert f'# WARNING: {warning}' in Path(f'summary_{routing_name(species)}.out').read_text()
    # A redundant PST estimate cannot overwrite the unforced approach or its warning.
    species.bimol_associations.extend([declared(approach),
        dict(approach, farther_approach_confirmed=True, warning=None)])
    writer = BimolecularMESS(parameters(tmp_path), BimolecularNetwork(species, {}).as_dict())
    writer.write_input()
    assert writer.warnings == [warning]
    job, = writer.mess_jobs
    text = Path('me', job['stem']+'.inp').read_text()
    assert f'! WARNING: {warning}' in text
    assert WARNING not in text
    assert 'Core PhaseSpaceTheory' in text


def test_summary_warns_without_claiming_a_separated_approach(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = methane_pair()
    record = declared(species.bimol_associations[0])
    record['reaction_energy_kcal'] = -62.75
    species.bimol_associations = [record]
    postprocess.create_summary_file(species, SimpleNamespace(qc='fc'),
                                   dict(bimol=1, high_level=0))
    text = Path(f'summary_{routing_name(species)}.out').read_text()
    assert WARNING in text
    assert 'WARNING' in text
    assert '4.00 A' not in text
    assert 'minimum starting separation' not in text


def test_network_and_pes_keep_actual_entry_and_migration_without_declared_connection(
        tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = migration_network(entrance=True).species
    product = species.reac_obj[0].prod_opt[0].species
    species.bimol_associations = [declared(dict(products=[product],
        reactants=[species.fragA, species.fragB], source_job='saved_minimum',
        validated=True, level='L1'))]
    network = BimolecularNetwork(species, {})
    records = network.as_dict()
    assert len(records['transitions']) == 2
    assert not records.get('associations')
    assert not any(connection['role'] == 'association'
                   for connection in records['connections'])
    network.write_pesviewer()
    text = Path('pesviewer.inp').read_text()
    assert 'association_' not in text


@pytest.mark.parametrize('skip', [0, 1])
def test_saved_network_export_keeps_declared_warning_and_standard_pst(
        tmp_path, monkeypatch, skip):
    monkeypatch.chdir(tmp_path)
    records = json.loads(json.dumps(declared_records()))
    before = copy.deepcopy(records)
    par = dict(parameters(tmp_path), me_skip_vdW=skip)
    writer = BimolecularMESS(par, records)
    writer.write_input()
    assert records == before
    assert WARNING in '\n'.join(writer.warnings)
    assert WARNING in '\n'.join(metadata()['warnings'])
    assert not metadata()['complete']
    assert len(writer.mess_jobs) == 1
    text = Path('me/mess_0000.inp').read_text()
    assert 'Core PhaseSpaceTheory' in text
    assert 'Barrier association adduct reactants' in text
    assert 'Tunneling' not in text


@pytest.mark.parametrize('reverse', [False, True])
def test_actual_same_endpoint_saddle_suppresses_only_declared_capture(
        tmp_path, monkeypatch, reverse):
    monkeypatch.chdir(tmp_path)
    records = declared_records()
    path = association_records()['rate_models']['pathways'][0]
    if reverse:
        path['reactant'], path['product'] = path['product'], path['reactant']
    records['rate_models']['pathways'] = [path]
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    text = ''.join(Path('me', job['stem']+'.inp').read_text()
                   for job in writer.mess_jobs)
    assert 'Barrier inner_' in text
    assert 'Barrier association ' not in text
    assert path['id'] not in metadata().get('activated_pathways_replaced_by_association', [])
    assert WARNING not in '\n'.join(writer.warnings)


def test_different_product_saddle_does_not_suppress_declared_capture(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = competing_records(entrance=True)
    records['rate_models']['associations'] = [
        declared(record) for record in records['rate_models']['associations']]
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    text = ''.join(Path('me', job['stem']+'.inp').read_text()
                   for job in writer.mess_jobs)
    assert 'Barrier direct_capture ' in text
    assert 'Barrier inner_' in text
    assert WARNING in '\n'.join(writer.warnings)
    assert not metadata()['activated_pathways_replaced_by_association']


@pytest.mark.skipif(not shutil.which('mess'), reason='MESS executable required')
def test_declared_capture_runs_in_public_mess(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path), declared_records())
    writer.write_input()
    assert writer.run() == 0
    text = Path('me/mess_0000.out').read_text()
    assert 'adduct' in text and 'reactants' in text
    assert WARNING in '\n'.join(metadata()['warnings'])
