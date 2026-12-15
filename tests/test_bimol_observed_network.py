"""Observed adduct reactions retain their own wells and MESS connections.

The molecules are characterized geometries; the energies and frequencies
below are analytic values for checking network and rate export.
"""
import copy
import json
from pathlib import Path
import re
import shutil
from types import SimpleNamespace

import numpy as np
import pytest

from kinbot import constants
from kinbot.bimol_mess import BimolecularMESS
from kinbot.bimol_network import BimolecularNetwork
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from tests.test_bimol_addition import pair, point, enumerate_sites
from tests.test_bimol_addition_mess import analytic_data, association_records
from tests.test_bimol_mess import parameters


def migration_network(entrance=False, reverse=False):
    species = pair('C=CC', '[OH]')
    finder = enumerate_sites(species)
    analytic_data(species.fragA, -1.)
    analytic_data(species.fragB, -1.)
    species.fragB.freq = species.fragB.reduced_freqs = [1000.]
    species.energy, species.zpe = -2., 0.
    left = point('C[CH]CO', 2)
    right = point('[CH2][C@H](O)C', 2)
    analytic_data(left, -2. - 25. / constants.AUtoKCAL)
    analytic_data(right, -2. - 27. / constants.AUtoKCAL)
    entry = species.reac_obj[0]
    entry.prod_opt = [SimpleNamespace(species=left)]
    entry.ts = copy.deepcopy(left)
    analytic_data(entry.ts, -2. + 5. / constants.AUtoKCAL, saddle=True)
    entry.ts.stereopath_id = entry.stereopath_id
    entry.ts.stereopath_metadata = {'id': entry.stereopath_id}
    entry.do_reac_vdW = entry.do_vdW = False
    entry.irc_reactant, entry.irc_prod = species, left

    migration = copy.copy(entry)
    migration.instance_name = 'hydroxypropyl_migration'
    migration.initial_reactant_connected = False
    migration.reactant_opt = [SimpleNamespace(species=left)]
    migration.prod_opt = [SimpleNamespace(species=right)]
    migration.ts = copy.deepcopy(left)
    analytic_data(migration.ts, -2. - 5. / constants.AUtoKCAL, saddle=True)
    migration.stereopath_id = migration.ts.stereopath_id = 'hydroxypropyl-migration'
    migration.ts.stereopath_metadata = {'id': migration.stereopath_id}
    migration.site_members = {'atom_0': [0]}
    migration.site_relations = {'atom_0': 'singleton'}
    migration.site_tuples = [{'atom_0': 0}]
    migration.site_degeneracy = 1
    migration.product_matches_expected = False
    migration.irc_reactant, migration.irc_prod = left, right
    reactions = [entry, migration] if entrance else [migration]
    if reverse:
        other = copy.copy(migration)
        other.instance_name += '_opposite_irc_sign'
        other.reactant_opt, other.prod_opt = migration.prod_opt, migration.reactant_opt
        other.irc_reactant, other.irc_prod = right, left
        reactions.append(other)
    species.reac_obj, species.reac_ts_done = reactions, [-1] * len(reactions)
    return BimolecularNetwork(species, finder.par)


def barrier_connections(text):
    return [tuple(line.split()[2:4]) for line in text.splitlines()
            if line.startswith('Barrier inner_')]


@pytest.mark.parametrize('entrance', [False, True])
def test_observed_adduct_pair_has_actual_left_well_and_no_invented_capture(
        tmp_path, monkeypatch, entrance):
    network = migration_network(entrance)
    records = network.as_dict()
    migration = next(t for t in records['transitions']
                     if 'hydroxypropyl_migration' in t['members'])
    nodes = {n['id']: n for n in records['nodes']}
    assert migration['reactant'] != records['reference_node']
    assert nodes[migration['reactant']]['kind'] == nodes[migration['product']]['kind'] == 'well'
    assert nodes[migration['reactant']]['energy'] == pytest.approx(-25.)
    assert nodes[migration['product']]['energy'] == pytest.approx(-27.)
    assert migration['energy'] == pytest.approx(-5.)
    path = next(p for p in records['rate_models']['pathways'] if p['id'] == migration['id'])
    assert {path['reactant'], path['product']} == {migration['reactant'], migration['product']}
    assert path['reactant_complex'] is path['product_complex'] is None
    assert not records['rate_models']['warnings']

    monkeypatch.chdir(tmp_path)
    network.write_unique_ts()
    metadata = json.loads((Path('bimol/unique_ts') / migration['id'] / 'metadata.json').read_text())
    assert metadata['endpoints']['reactant']['kind'] == 'well'
    assert metadata['endpoints']['reactant']['node_id'] == migration['reactant']
    assert metadata['endpoints']['product']['node_id'] == migration['product']
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert len(writer.mess_jobs) == 1 and not writer.warnings
    assert writer.mess_jobs[0]['kind'] == 'master_equation'
    text = Path('me/mess_0000.inp').read_text()
    assert set((path['reactant'], path['product'])) in [set(p) for p in barrier_connections(text)]
    assert 'Barrier capture_' not in text
    reference_written = re.search(r'^\s*Bimolecular\s+' + re.escape(records['reference_node'])
                                  + r'\s*$', text, re.MULTILINE) is not None
    assert reference_written is entrance
    if entrance:
        assert re.search(r'^Reactant\s+' + records['reference_node'] + r'\s*$', text, re.MULTILINE)
    else:
        initial = re.search(r'^Reactant\s+(\S+)$', text, re.MULTILINE).group(1)
        assert initial == path['reactant'] and nodes[initial]['kind'] == 'well'
    assert 's^-1 for well loss' in json.loads(Path('me/bimol_models.json').read_text())['rate_units']


def test_opposite_irc_sign_does_not_double_the_selected_migration_rate():
    records = migration_network(reverse=True).as_dict()
    assert len(records['transitions']) == 2
    assert all(not t['endpoint_conflicts'] for t in records['transitions'])
    assert len(records['rate_models']['pathways']) == 1
    assert len(records['rate_models']['pathways'][0]['observations']) == 2


@pytest.mark.parametrize('global_chiral,left_chiral,mirrored', [
    (False, True, True), (True, True, False), (True, False, True)])
def test_mirror_completion_reflects_both_observed_endpoints(
        tmp_path, global_chiral, left_chiral, mirrored):
    records = association_records(chiral=True)
    original = records['rate_models']['pathways'][0]
    reference, right = records['nodes']
    if global_chiral:
        reference['fragment_data'][0]['stereochemical_identity'].update(id='input_R', mirror_id='input_S')
    left = copy.deepcopy(right)
    left['id'] = 'left_adduct'
    left['stationary_point']['stereochemical_identity'].update(
        id='left_R', mirror_id='left_S' if left_chiral else 'left_R')
    right['stationary_point']['stereochemical_identity'].update(id='right_R', mirror_id='right_S')
    records['nodes'].append(left)
    original['reactant'] = left['id']
    writer = BimolecularMESS(parameters(tmp_path), records)
    assert len(writer.models['pathways']) == 1 + int(mirrored)
    if mirrored:
        derived = writer.models['pathways'][1]
        assert derived['product'] == right['id'] + '_mirror'
        assert derived['reactant'] == left['id'] + ('_mirror' if left_chiral else '')
        assert derived['stationary_point']['reflected_model']


def test_explicit_reversed_mirror_path_is_not_derived_twice(tmp_path):
    records = association_records(chiral=True)
    original = records['rate_models']['pathways'][0]
    right = records['nodes'][1]
    left = copy.deepcopy(right)
    left['id'] = 'left_adduct'
    left['stationary_point']['stereochemical_identity'].update(id='left_R', mirror_id='left_S')
    right['stationary_point']['stereochemical_identity'].update(id='right_R', mirror_id='right_S')
    records['nodes'].append(left)
    original['reactant'] = left['id']
    for source in [left, right]:
        other = dict(source, id=source['id'] + '_mirror',
                     stationary_point=BimolecularMESS._mirror_point(source['stationary_point']))
        records['nodes'].append(other)
    records['rate_models']['pathways'].append(dict(original, id='explicit_mirror',
        reactant=right['id'] + '_mirror', product=left['id'] + '_mirror'))
    writer = BimolecularMESS(parameters(tmp_path), records)
    assert len(writer.models['pathways']) == 2


def test_racemic_enantiomer_interconversion_is_retained_without_a_self_rate():
    network = migration_network()
    reaction = network.species.reac_obj[0]
    # Use a chiral pair so racemic population folding identifies both wells.
    left = point('[CH2][C@H](O)C', 2)
    analytic_data(left, -2. - 25. / constants.AUtoKCAL)
    right = copy.deepcopy(left)
    right.geom *= [-1., 1., 1.]
    right.characterize()
    reaction.reactant_opt = [SimpleNamespace(species=left)]
    reaction.prod_opt = [SimpleNamespace(species=right)]
    network.par['optical_population'] = 'racemic'
    network = BimolecularNetwork(network.species, network.par)
    records = network.as_dict()
    assert len(records['transitions']) == 1
    assert not records['rate_models']['pathways']
    assert any('same species population' in message for message in records['rate_models']['warnings'])


def test_dissociation_from_observed_well_uses_that_well_as_reactant(tmp_path, monkeypatch):
    records = association_records()
    path = records['rate_models']['pathways'][0]
    path['reactant'], path['product'] = path['product'], path['reactant']
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert len(writer.mess_jobs) == 1 and not writer.warnings
    text = Path('me/mess_0000.inp').read_text()
    assert set(('adduct', 'reactants')) in [set(p) for p in barrier_connections(text)]
    assert 'Barrier capture_' not in text


def test_bimolecular_h_exchange_retains_its_direct_tst_rate(tmp_path, monkeypatch):
    species = pair('C', '[CH3]')
    par = parameters(tmp_path)
    par.update(bimol=1, bimol_families=['abstraction'])
    ReactionFinderBimol(species, par, None).find_reactions()
    analytic_data(species.fragA, -1.)
    analytic_data(species.fragB, -1.)
    species.energy, species.zpe = -2., 0.
    reaction = species.reac_obj[0]
    reaction.prod_opt = [SimpleNamespace(species=p)
                         for p in (species.fragA, species.fragB)]
    reaction.do_reac_vdW = reaction.do_vdW = False
    reaction.ts = copy.deepcopy(species)
    analytic_data(reaction.ts, -2. + 10. / constants.AUtoKCAL, saddle=True)
    reaction.ts.stereopath_id = reaction.stereopath_id
    reaction.ts.stereopath_metadata = {'id': reaction.stereopath_id}
    species.reac_obj, species.reac_ts_done = [reaction], [-1]
    records = BimolecularNetwork(species, par).as_dict()
    paths = records['rate_models']['pathways']
    assert len(paths) == 1 and not records['rate_models']['warnings']
    assert paths[0]['reactant'] == paths[0]['product'] == records['reference_node']

    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(par, records)
    writer.write_input()
    assert len(writer.mess_jobs) == 1 and not writer.warnings
    job = writer.mess_jobs[0]
    assert job['kind'] == 'direct_tst'
    assert job['endpoints']['R'] == job['endpoints']['P'] == records['reference_node']
    text = (Path('me') / (job['stem'] + '.inp')).read_text()
    assert re.search(r'^\s*Bimolecular\s+R\s*$', text, re.MULTILINE)
    assert re.search(r'^\s*Bimolecular\s+P\s*$', text, re.MULTILINE)
    assert 'Barrier abstraction' in text


@pytest.mark.skipif(not shutil.which('mess'), reason='MESS executable required')
def test_observed_adduct_pair_input_runs_in_mess(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path), migration_network().as_dict())
    writer.write_input()
    assert len(writer.mess_jobs) == 1
    writer.run()
    output = Path('me/mess_0000.out').read_text()
    assert 'Well-to-Well Barriers' in output
    assert 'Unimolecular Rate Units: 1/sec' in output
    assert writer.records['reference_node'] not in output
    high_pressure = output.split('Temperature = 300 K', 1)[1].split(
        'Temperature = 300 K    Pressure', 1)[0]
    values = [float(word) for line in high_pressure.splitlines()
              if line.split() and line.split()[0] in writer.nodes
              for word in line.split()[1:] if word != '***']
    assert values and np.all(np.isfinite(values)) and min(values) > 0.
