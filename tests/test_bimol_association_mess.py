"""Direct capture from characterized reactants to an adduct, without a TS."""
import copy
import json
from pathlib import Path
import re
import shutil

import numpy as np
import pytest

from kinbot.bimol_network import BimolecularNetwork
from kinbot.bimol_mess import BimolecularMESS
from kinbot.stationary_pt import StationaryPoint
from kinbot import constants
from tests.test_bimol_addition import point
from tests.test_bimol_addition_mess import analytic_data, association_records
from tests.test_bimol_mess import parameters


def capture_records(chiral=False):
    records = association_records(chiral=chiral)
    records['rate_models']['pathways'] = []
    records['rate_models']['associations'] = [dict(id='association', reactant='reactants',
        product='adduct', multiplicity=2, observations=[dict(source_job='far approach')])]
    return records


def competing_records(entrance=False):
    records = association_records(chiral=True, entrance=entrance)
    # OH + propene has different terminal and internal adduct connectivities.
    # These analytic properties exercise competition, not their actual rates.
    terminal = analytic_data(point('OC[CH]C', 2), -2.1)
    records['nodes'].append(dict(id='direct_adduct', kind='well', stationary_point=terminal))
    records['rate_models']['associations'] = [dict(id='direct_capture', reactant='reactants',
        product='direct_adduct', multiplicity=2)]
    return records


def methane_pair():
    a, b, product = point('[H]', 2), point('[CH3]', 2), point('C', 1)
    for species, energy in [(a, -1.), (b, -1.), (product, -2.1)]:
        analytic_data(species, energy)
    parent = StationaryPoint('reactants', 0, 1,
        atom=[*a.atom, *b.atom], geom=np.vstack((a.geom, b.geom + [10., 0., 0.])),
        fragA=a, fragB=b)
    parent.characterize()
    parent.energy, parent.zpe = -2., 0.
    parent.bimol_associations = [dict(products=[product], reactants=[a, b],
        source_job='far_0000', start_distance=4., validated=True, level='L1')]
    return parent


def abstraction_pair():
    """Methane + H -> methyl + H2 with analytic minimum properties."""
    methane, hydrogen = point('C', 1), point('[H]', 2)
    methyl, h2 = point('[CH3]', 2), point('[H][H]', 1)
    for species, energy in ((methane, -1.), (hydrogen, -1.),
                            (methyl, -1.02), (h2, -1.03)):
        analytic_data(species, energy)
    h2.freq = h2.reduced_freqs = [1000.]
    parent = StationaryPoint('methane and hydrogen', 0, 2,
        atom=[*methane.atom, *hydrogen.atom],
        geom=np.vstack((methane.geom, hydrogen.geom+[10., 0., 0.])),
        fragA=methane, fragB=hydrogen)
    parent.characterize()
    parent.energy, parent.zpe = -2., 0.
    parent.bimol_associations = [dict(products=[methyl, h2], reactants=[methane, hydrogen],
        source_job='far_0000', start_distance=4., validated=True, level='L1')]
    return parent


def test_network_keeps_both_abstraction_products_and_lowest_summed_energy():
    species = abstraction_pair()
    other = copy.deepcopy(species.bimol_associations[0])
    other['products'][1].energy -= .01
    other['source_job'] = 'far_0001'
    species.bimol_associations.append(other)
    network = BimolecularNetwork(species, {})
    assert len(network.associations) == 1
    association = network.associations[0]
    node = network.nodes[association['product']]
    assert node['kind'] == 'bimolecular'
    assert len(node['fragment_species']) == 2
    assert node['energy'] == pytest.approx(-.06*constants.AUtoKCAL)
    assert association['source_job'] == 'far_0001'
    assert len(association['observations']) == 2
    assert all('products' not in record for record in association['observations'])
    json.dumps(network.as_dict())


def test_two_identical_product_fragments_keep_both_slots(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    ethene, h2, methyl = point('C=C', 1), point('[H][H]', 1), point('[CH3]', 2)
    for fragment in (ethene, h2, methyl):
        analytic_data(fragment, -1.)
    h2.freq = h2.reduced_freqs = [1000.]
    parent = StationaryPoint('ethene and hydrogen', 0, 1,
        atom=[*ethene.atom, *h2.atom], geom=np.vstack((ethene.geom, h2.geom+[10., 0., 0.])),
        fragA=ethene, fragB=h2)
    parent.characterize()
    parent.energy, parent.zpe = -2., 0.
    parent.bimol_associations = [dict(products=[methyl, methyl], validated=True)]
    records = BimolecularNetwork(parent, {}).as_dict()
    node = next(node for node in records['nodes']
                if node['id'] == records['associations'][0]['product'])
    assert len(node['fragment_data']) == 2
    assert node['fragments'][0] == node['fragments'][1]
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert len(writer.mess_jobs) == 1
    assert not writer.warnings
    assert metadata()['complete']
    # The single capture surface belongs to ethene + H2. Identical methyl
    # products do not give that entrance surface a second exchange divisor.
    text = Path('me', writer.mess_jobs[0]['stem']+'.inp').read_text()
    block = text.split('Core PhaseSpaceTheory', 1)[1]
    assert float(re.search(r'SymmetryFactor\s+(\S+)', block)[1]) == ethene.sigma_ext * h2.sigma_ext


@pytest.mark.parametrize('endothermic', [False, True])
def test_barrierless_product_pair_uses_one_direct_pst_with_both_endpoints(
        tmp_path, monkeypatch, endothermic):
    monkeypatch.chdir(tmp_path)
    species = abstraction_pair()
    if endothermic:
        species.bimol_associations[0]['products'][0].energy = -0.9
    records = BimolecularNetwork(species, {}).as_dict()
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    if endothermic:
        assert len(writer.warnings) == 1 and 'endothermicity' in writer.warnings[0]
    else:
        assert not writer.warnings
    assert len(writer.mess_jobs) == 1
    job = writer.mess_jobs[0]
    assert job['kind'] == 'direct_tst'
    assert job['endpoints'] == dict(R=records['reference_node'],
                                    P=records['associations'][0]['product'])
    text = Path('me', job['stem']+'.inp').read_text()
    assert text.count('Core PhaseSpaceTheory') == 1
    assert 'Barrier capture\n' in text and 'Well ' not in text and 'Tunneling' not in text
    assert len(re.findall(r'^  Bimolecular\s+', text, flags=re.MULTILINE)) == 2
    threshold = max(0., sum(p.energy+p.zpe for p in species.bimol_associations[0]['products'])
                    - species.energy-species.zpe)*constants.AUtoKCAL
    zero = float(re.findall(r'ZeroEnergy\[kcal/mol\]\s+(\S+)', text)[-1])
    assert zero == pytest.approx(threshold)
    assert metadata()['association_capture_allocation'][0]['direct_adducts'][0]['fraction'] == 1.


def test_three_products_remain_in_network_with_an_explicit_rate_warning(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = abstraction_pair()
    products = [point('[CH2]', 3), point('[H][H]', 1), point('[H]', 2)]
    for product in products:
        analytic_data(product, -1.)
    products[1].freq = products[1].reduced_freqs = [1000.]
    species.bimol_associations[0]['products'] = products
    records = BimolecularNetwork(species, {}).as_dict()
    node = next(node for node in records['nodes']
                if node['id'] == records['associations'][0]['product'])
    assert len(node['fragment_data']) == 3
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert not writer.mess_jobs
    assert any('require two separated fragments' in message for message in writer.warnings)
    assert not metadata()['complete']


def test_adduct_and_product_pair_share_the_same_capture_budget(tmp_path, monkeypatch):
    from kinbot.bimol_network import _species_data
    monkeypatch.chdir(tmp_path)
    records = capture_records()
    vinyl, h2 = point('[CH]=C', 2), point('[H][H]', 1)
    for fragment in (vinyl, h2):
        analytic_data(fragment, -1.05)
    h2.freq = h2.reduced_freqs = [1000.]
    records['nodes'].append(dict(id='product_pair', kind='bimolecular',
                                fragment_data=[_species_data(vinyl), _species_data(h2)]))
    records['rate_models']['associations'].append(dict(id='abstraction',
        reactant='reactants', product='product_pair', multiplicity=2))
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert not writer.warnings
    assert sorted(job['kind'] for job in writer.mess_jobs) == ['direct_tst', 'master_equation']
    allocation = metadata()['association_capture_allocation'][0]
    assert len(allocation['direct_adducts']) == 2
    assert [row['fraction'] for row in allocation['direct_adducts']] == [.5, .5]


@pytest.mark.skipif(not shutil.which(constants.MESS_ABSTRACTION_COMMAND), reason='Argonne abstraction executable required')
def test_barrierless_product_pair_runs_with_forward_and_reverse_rates(tmp_path, monkeypatch):
    from tests.test_bimol_mess import rates
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path),
                             BimolecularNetwork(abstraction_pair(), {}).as_dict())
    writer.write_input()
    assert writer.run() == 0
    output = rates(Path('me', writer.mess_jobs[0]['stem']+'.out'))
    assert output.shape == (3, 3)
    assert np.isfinite(output).all() and np.all(output[:, 1:] > 0)


def metadata():
    return json.loads(Path('me/bimol_models.json').read_text())


def test_network_accepts_association_without_reaction_or_saddle():
    species = methane_pair()
    assert not species.reac_obj
    network = BimolecularNetwork(species, {})
    data = network.as_dict()
    assert data['transitions'] == []
    assert len(data['associations']) == len(data['connections']) == 1
    assert data['connections'][0]['role'] == 'association'
    assert len(data['rate_models']['associations']) == 1
    assert data['rate_models']['pathways'] == []
    assert len([n for n in data['nodes'] if n['kind'] == 'well']) == 1


def test_duplicate_pose_products_select_one_lowest_product_without_extra_capture():
    species = methane_pair()
    other = copy.deepcopy(species.bimol_associations[0])
    other['products'][0].energy -= .01
    other['source_job'] = 'far_0001'
    species.bimol_associations.extend([other, dict(other, validated=False)])
    network = BimolecularNetwork(species, {})
    assert len(network.associations) == 1
    association = network.associations[0]
    assert association['source_job'] == 'far_0001'
    assert len(association['observations']) == 2
    assert network.nodes[association['product']]['species'].energy == pytest.approx(-2.11)


def test_mismatched_product_spin_is_not_exported_as_the_requested_surface():
    species = methane_pair()
    species.bimol_associations[0]['products'][0].mult = 3
    with pytest.raises(ValueError, match='multiplicity'):
        BimolecularNetwork(species, {})


@pytest.mark.parametrize('skip', [0, 1])
def test_direct_capture_is_a_standard_mess_model_without_fake_saddle(tmp_path, monkeypatch, skip):
    monkeypatch.chdir(tmp_path)
    par = parameters(tmp_path)
    par['me_skip_vdW'] = skip
    writer = BimolecularMESS(par, capture_records())
    writer.write_input()
    assert not writer.warnings
    assert len(writer.mess_jobs) == 1
    text = Path('me/mess_0000.inp').read_text()
    assert 'Well adduct\n' in text
    assert 'Barrier association adduct reactants\n' in text
    assert 'Core PhaseSpaceTheory' in text
    assert 'Barrier inner_' not in text and 'Tunneling' not in text
    allocation = metadata()['association_capture_allocation'][0]
    assert allocation['direct_adducts'] == [dict(product='adduct', fraction=1.)]
    assert allocation['activated_pool_fraction'] == 0.


def test_mirror_adducts_share_capture_in_separate_connected_models(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path), capture_records(chiral=True))
    assert len(writer.models['associations']) == 2
    writer.write_input()
    assert len(writer.mess_jobs) == 2
    text = ''.join(Path('me', job['stem']+'.inp').read_text() for job in writer.mess_jobs)
    assert text.count('Core PhaseSpaceTheory') == 2
    assert 'Well adduct\n' in text and 'Well adduct_mirror\n' in text
    allocation = metadata()['association_capture_allocation'][0]
    assert len(allocation['direct_adducts']) == 2
    assert [a['fraction'] for a in allocation['direct_adducts']] == [.5, .5]
    assert sum(a['fraction'] for a in allocation['direct_adducts']) == 1.


def test_specified_chiral_reactant_keeps_both_diastereomers_without_global_mirrors(
        tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    a, b = point('C=C[C@H](O)C', 1), point('[OH]', 2)
    analytic_data(a, -1.)
    analytic_data(b, -1.)
    b.freq = b.reduced_freqs = [1000.]
    parent = StationaryPoint('chiral reactants', 0, 2,
        atom=[*a.atom, *b.atom], geom=np.vstack((a.geom, b.geom + [10., 0., 0.])),
        fragA=a, fragB=b)
    parent.characterize()
    parent.energy, parent.zpe = -2., 0.
    parent.bimol_associations = []
    for index, smiles in enumerate(['[CH2][C@H](O)[C@H](O)C', '[CH2][C@@H](O)[C@H](O)C']):
        product = point(smiles, 2)
        analytic_data(product, -2.1-index*.01)
        parent.bimol_associations.append(dict(products=[product], reactants=[a, b],
            source_job=f'face_{index}', start_distance=4., validated=True, level='L1'))
    network = BimolecularNetwork(parent, {})
    assert len(network.associations) == 2
    writer = BimolecularMESS(parameters(tmp_path), network.as_dict())
    assert len(writer.models['associations']) == 2
    assert not any(node.endswith('_mirror') for node in writer.nodes)
    assert all(member['remaining_optical_weight'] == 1.
               for node in writer.nodes.values() if node['kind'] == 'well'
               for member in writer.members(node['stationary_point']))
    writer.write_input()
    assert not writer.warnings
    allocation = metadata()['association_capture_allocation'][0]
    assert [a['fraction'] for a in allocation['direct_adducts']] == [.5, .5]


def test_invalid_adduct_does_not_reserve_capture_flux(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = capture_records(chiral=True)
    writer = BimolecularMESS(parameters(tmp_path), records)
    # Invalidate only the reflected well after the completed population was
    # constructed. The remaining exported product receives the full flux.
    bad = writer.nodes['adduct_mirror']['stationary_point']
    bad['reflected_model'] = False
    bad['thermochemistry']['thermochemical_frequencies_cm-1'][0] = -1000.
    writer.write_input()
    allocation = metadata()['association_capture_allocation'][0]
    assert allocation['direct_adducts'] == [dict(product='adduct', fraction=1.)]
    assert writer.mess_jobs[0]['pathways'] == ['association']


@pytest.mark.parametrize('reverse', [False, True])
def test_same_connection_replaces_only_activated_rate_not_saved_ts(tmp_path, monkeypatch, reverse):
    monkeypatch.chdir(tmp_path)
    records = capture_records()
    original = association_records()['rate_models']['pathways'][0]
    if reverse:
        original['reactant'], original['product'] = original['product'], original['reactant']
    records['rate_models']['pathways'] = [original]
    before = copy.deepcopy(records)
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert records == before
    assert writer.models['pathways'][0]['id'] == 'addition'
    assert metadata()['activated_pathways_replaced_by_association'] == ['addition']
    text = Path('me/mess_0000.inp').read_text()
    assert 'Barrier inner_' not in text


def test_existing_capture_pool_and_direct_product_share_flux(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = competing_records(entrance=True)
    par = parameters(tmp_path)
    par['me_skip_vdW'] = 1
    writer = BimolecularMESS(par, records)
    writer.write_input()
    assert not writer.warnings
    assert len(writer.mess_jobs) == 2
    assert all(job['kind'] == 'master_equation' for job in writer.mess_jobs)
    allocation = metadata()['association_capture_allocation'][0]
    assert allocation['direct_adducts'][0]['fraction'] == .5
    assert allocation['activated_pool_fraction'] == .5
    assert allocation['activated_capture_edges'] == [dict(complex='entrance', fraction=.5)]
    text = ''.join(Path('me', job['stem']+'.inp').read_text() for job in writer.mess_jobs)
    assert text.count('Core PhaseSpaceTheory') == 2
    assert 'Well entrance\n' in text and 'Barrier inner_0 ' in text


def test_real_inner_saddles_keep_association_products_in_one_model(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = competing_records()
    # The terminal adduct forms directly and can isomerize to either chiral
    # internal adduct. Those actual inner barriers connect all three wells.
    records['rate_models']['pathways'][0]['reactant'] = 'direct_adduct'
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert not writer.warnings
    assert len(writer.mess_jobs) == 1
    text = Path('me/mess_0000.inp').read_text()
    assert text.count('Well ') == 3
    assert text.count('Barrier inner_') == 2
    assert text.count('Core PhaseSpaceTheory') == 1


def test_other_activated_channel_without_capture_is_retained_with_explicit_warning(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = competing_records()
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert any('total capture competition is unresolved' in warning for warning in writer.warnings)
    text = ''.join(Path('me', job['stem']+'.inp').read_text() for job in writer.mess_jobs)
    assert 'Barrier direct_capture ' in text and 'Barrier inner_0 ' in text
    assert not metadata()['complete']


def test_capture_fraction_scales_only_outer_pst_state_counts(tmp_path):
    writer = BimolecularMESS(parameters(tmp_path), capture_records())
    fragments = writer.nodes['reactants']['fragment_data']
    full = writer.pst(fragments, writer.reference, 2)
    half = writer.pst(fragments, writer.reference, 2, capture_weight=.5)
    symmetry = lambda text: float(re.search(r'SymmetryFactor\s+(\S+)', text).group(1))
    assert symmetry(half) == 2 * symmetry(full)
    assert half.replace(str(symmetry(half)), str(symmetry(full)), 1) == full


def test_endothermic_adduct_uses_its_written_well_as_capture_threshold(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = capture_records()
    point = records['nodes'][1]['stationary_point']
    point['energy'] = -2. + 2.236 / 627.509474
    par = parameters(tmp_path)
    par['correct_submerged'] = 0
    writer = BimolecularMESS(par, records)
    writer.write_input()
    text = Path('me/mess_0000.inp').read_text()
    energies = [float(value) for value in re.findall(r'ZeroEnergy\[kcal/mol\]\s+(\S+)', text)]
    assert energies[-1] == pytest.approx(2.24)
    assert any('adduct E + ZPE is above' in warning for warning in writer.warnings)


def test_identical_methyl_radicals_are_exported_with_event_rate_convention(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    a, b, product = point('[CH3]', 2), point('[CH3]', 2), point('CC', 1)
    for species, energy in [(a, -1.), (b, -1.), (product, -2.1)]:
        analytic_data(species, energy)
    parent = StationaryPoint('methyl pair', 0, 1, atom=[*a.atom, *b.atom],
        geom=np.vstack((a.geom, b.geom+[10., 0., 0.])), fragA=a, fragB=b)
    parent.characterize()
    parent.energy, parent.zpe = -2., 0.
    parent.bimol_associations = [dict(products=[product], reactants=[a, b],
        source_job='methyl pair', validated=True, level='L1', start_distance=4.)]
    records = BimolecularNetwork(parent, {}).as_dict()
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert len(writer.mess_jobs) == 1
    assert not writer.warnings
    assert metadata()['complete']
    text = Path('me', writer.mess_jobs[0]['stem']+'.inp').read_text()
    block = text.split('Core PhaseSpaceTheory', 1)[1]
    assert float(re.search(r'SymmetryFactor\s+(\S+)', block)[1]) == 2 * a.sigma_ext * b.sigma_ext


@pytest.mark.skipif(not shutil.which('mess'), reason='MESS executable required')
def test_direct_association_runs_in_public_mess(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path), capture_records())
    writer.write_input()
    assert writer.run() == 0
    output = Path('me/mess_0000.out').read_text()
    assert 'adduct' in output and 'reactants' in output


@pytest.mark.skipif(not shutil.which('mess'), reason='MESS executable required')
@pytest.mark.parametrize('records', [capture_records(chiral=True), competing_records(entrance=True)])
def test_disconnected_capture_products_run_in_public_mess(tmp_path, monkeypatch, records):
    monkeypatch.chdir(tmp_path)
    par = parameters(tmp_path)
    par['me_skip_vdW'] = 1
    writer = BimolecularMESS(par, copy.deepcopy(records))
    writer.write_input()
    assert len(writer.mess_jobs) == 2
    allocation = metadata()['association_capture_allocation'][0]
    assert sum(item['fraction'] for item in allocation['direct_adducts']) + allocation['activated_pool_fraction'] == pytest.approx(1.)
    assert writer.run() == 0
    for job in writer.mess_jobs:
        text = Path('me', job['stem']+'.log').read_text()
        assert 'wells are not connected' not in text and 'unconnected wells' not in text


@pytest.mark.skipif(not shutil.which('mess'), reason='MESS executable required')
def test_public_mess_rates_follow_outer_capture_fraction(tmp_path, monkeypatch):
    rates = []
    for fraction in [1., .5]:
        folder = tmp_path/str(fraction)
        folder.mkdir()
        monkeypatch.chdir(folder)
        writer = BimolecularMESS(parameters(folder), capture_records())
        original = writer.pst

        def scaled(*args, **kwargs):
            kwargs['capture_weight'] = fraction
            return original(*args, **kwargs)

        writer.pst = scaled
        writer.write_input()
        assert writer.run() == 0
        text = Path('me/mess_0000.out').read_text()
        rates.append(np.array([float(value) for value in re.findall(
            r'^reactants\s+([\d.eE+\-]+)\s+\*\*\*', text, flags=re.MULTILINE)]))
    assert len(rates[0]) == len(rates[1]) == 3
    np.testing.assert_allclose(rates[1] / rates[0], .5, rtol=.01)
