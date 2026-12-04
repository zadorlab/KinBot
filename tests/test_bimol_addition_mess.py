"""Association export with characterized molecules and analytic thermochemistry.

The energies and frequencies below test the rate writer and solver, not the
physical barrier or rate of H + ethene or OH + propene.
"""
import copy
import json
from pathlib import Path
import shutil

import pytest

from kinbot import constants
from kinbot.bimol_mess import BimolecularMESS, RecordRenderer
from kinbot.bimol_network import _species_data
from tests.test_bimol_addition import point
from tests.test_bimol_mess import parameters


def zero_energies(text):
    return [float(line.split()[1]) for line in text.splitlines()
            if line.strip().startswith('ZeroEnergy[kcal/mol]')]


def analytic_data(species, energy, saddle=False):
    species.energy, species.zpe, species.sigma_ext = energy, 0., 1.
    species.freq = [1000.] * max(0, 3 * species.natom - 6)
    if saddle:
        species.freq[0] = -500.
    species.reduced_freqs = species.freq[:]
    data = _species_data(species)
    data['thermochemistry']['optical_counting']['remaining_multiplier'] = 1.
    return data


def association_records(chiral=False, entrance=False):
    a = point('C=CC' if chiral else 'C=C', 1)
    b = point('[OH]' if chiral else '[H]', 2)
    product = point('[CH2][C@H](O)C' if chiral else 'C[CH2]', 2)
    da, db = analytic_data(a, -1.), analytic_data(b, -1.)
    # OH needs its one vibrational mode (3N-5 for a linear molecule).
    if b.natom == 2:
        b.freq = b.reduced_freqs = [1000.]
        db = _species_data(b)
        db['thermochemistry']['optical_counting']['remaining_multiplier'] = 1.
    well = analytic_data(product, -2. - 20. / constants.AUtoKCAL)
    ts = analytic_data(copy.deepcopy(product), -2. + 5. / constants.AUtoKCAL, saddle=True)
    path = dict(id='addition', reactant='reactants', product='adduct', path_id='addition-path',
                reactant_complex=None, product_complex=None, stationary_point=ts)
    complexes = []
    if entrance:
        rc = analytic_data(copy.deepcopy(product), -2. - 3. / constants.AUtoKCAL)
        complexes.append(dict(id='entrance', role='rc', asymptote='reactants',
            stationary_point=rc, sampling='analytic entrance well'))
        path['reactant_complex'] = 'entrance'
    return dict(schema_version=constants.BIMOL_NETWORK_SCHEMA, energy_unit='kcal/mol', reference_node='reactants',
        nodes=[dict(id='reactants', kind='bimolecular', fragment_data=[da, db]),
               dict(id='adduct', kind='well', stationary_point=well)],
        rate_models=dict(pathways=[path], complexes=complexes, warnings=[]))


@pytest.mark.parametrize('skip', [0, 1])
@pytest.mark.parametrize('entrance', [False, True])
def test_connected_product_is_a_well_with_or_without_complexes(tmp_path, monkeypatch, skip, entrance):
    monkeypatch.chdir(tmp_path)
    par = parameters(tmp_path)
    par['me_skip_vdW'] = skip
    writer = BimolecularMESS(par, association_records(entrance=entrance))
    writer.write_input()
    assert len(writer.mess_jobs) == 1 and writer.mess_jobs[0]['kind'] == 'master_equation'
    text = Path('me/mess_0000.inp').read_text()
    assert 'Well adduct\n' in text and 'Bimolecular adduct' not in text
    assert ('Well entrance\n' in text) is entrance
    assert json.loads(Path('me/bimol_models.json').read_text())['complete']
    assert writer._depths(writer.models['pathways'][0])[1] == pytest.approx(-2. - 20. / constants.AUtoKCAL)


@pytest.mark.parametrize('both', [False, True])
def test_chiral_adduct_gets_exactly_two_enantiomer_wells(tmp_path, monkeypatch, both):
    monkeypatch.chdir(tmp_path)
    records = association_records(chiral=True)
    if both:
        mirror = copy.deepcopy(records['nodes'][1])
        mirror['id'] = 'other_adduct'
        mirror['stationary_point'] = BimolecularMESS._mirror_point(mirror['stationary_point'])
        records['nodes'].append(mirror)
        records['rate_models']['pathways'].append(dict(records['rate_models']['pathways'][0],
            id='other_path', product='other_adduct'))
    writer = BimolecularMESS(parameters(tmp_path), records)
    assert len(writer.models['pathways']) == 2
    assert len([n for n in writer.nodes.values() if n['kind'] == 'well']) == 2
    writer.write_input()
    assert len(writer.mess_jobs) == 2
    writer.nodes['adduct']['stationary_point']['thermochemistry']['thermochemical_frequencies_cm-1'][0] = -1000.
    writer.write_input()
    assert len(writer.mess_jobs) == 1
    assert any('invalid harmonic frequencies' in message for message in writer.warnings)


def test_submerged_saddle_without_capture_is_not_presented_as_a_rate(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    records = association_records()
    ts = records['rate_models']['pathways'][0]['stationary_point']
    ts['energy'] = -2. - 1. / constants.AUtoKCAL
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert not writer.mess_jobs
    assert any('submerged TS lacks a bound entrance complex' in message for message in writer.warnings)


@pytest.mark.parametrize('corrected', [False, True])
def test_below_well_ts_is_retained_and_correction_uses_written_well_energy(
        tmp_path, monkeypatch, corrected):
    monkeypatch.chdir(tmp_path)
    records = association_records(entrance=True)
    rc = records['rate_models']['complexes'][0]['stationary_point']
    ts = records['rate_models']['pathways'][0]['stationary_point']
    # Reproduce the butadiene ordering without running electronic calculations.
    rc['energy'] = -2. - 2.578497721834248 / constants.AUtoKCAL
    ts['energy'] = -2. - 2.70013362 / constants.AUtoKCAL
    saved = copy.deepcopy(records)
    par = parameters(tmp_path)
    par['correct_submerged'] = int(corrected)
    writer = BimolecularMESS(par, records)
    writer.write_input()
    assert writer.mess_jobs[0]['pathways'] == ['addition']
    assert not writer.warnings
    text = Path('me/mess_0000.inp').read_text()
    well = text.split('Well entrance\n', 1)[1].split('Barrier capture_', 1)[0]
    barrier = text.split('Barrier inner_0 ', 1)[1]
    assert zero_energies(well) == [-2.58]
    written_ts = zero_energies(barrier)[0]
    assert written_ts == (pytest.approx(-2.58) if corrected else pytest.approx(-2.70013362))
    assert (written_ts >= -2.58) is corrected
    assert records == saved


@pytest.mark.parametrize('reflected', [False, True])
def test_bound_well_rounding_applies_to_each_mc_member_without_changing_default_precision(
        tmp_path, reflected):
    records = association_records()
    data = records['nodes'][1]['stationary_point']
    renderer = RecordRenderer(parameters(tmp_path), None)
    member = renderer.members(data)[0]
    data['thermochemistry'].update(conformer_representation='MC-RRHO',
        conformer_inventory=[dict(member, member_id=str(i), status='valid', retained=True,
            zero_energy_hartree=-2. + energy / constants.AUtoKCAL)
            for i, energy in enumerate((-20.123456, -19.987654))])
    data['reflected_model'] = reflected
    saved = copy.deepcopy(data)
    assert zero_energies(renderer.rrho(data, -2.)) == pytest.approx([-20.123456, -19.987654])
    assert zero_energies(renderer.rrho(data, -2., round_energy=True)) == [-20.12, -19.99]
    assert data == saved


@pytest.mark.skipif(not shutil.which('mess'), reason='MESS executable required')
def test_association_input_runs_in_mess(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    writer = BimolecularMESS(parameters(tmp_path), association_records(entrance=True))
    writer.write_input()
    writer.run()
    # MESS must solve a network with the entrance and covalent product wells.
    outputs = list(Path('me').glob('*.out'))
    assert outputs and any('adduct' in p.read_text() for p in outputs)


def test_completed_addition_network_selects_one_connected_product_and_ts():
    from types import SimpleNamespace
    from kinbot.bimol_network import BimolecularNetwork
    from tests.test_bimol_addition import pair, enumerate_sites
    species = pair()
    finder = enumerate_sites(species)
    product = point('C[CH2]', 2)
    analytic_data(species.fragA, -1.)
    analytic_data(species.fragB, -1.)
    analytic_data(product, -2.1)
    species.energy, species.zpe = -2., 0.
    for reaction in species.reac_obj:
        reaction.ts = copy.deepcopy(product)
        analytic_data(reaction.ts, -1.99, saddle=True)
        reaction.ts.stereopath_id = reaction.stereopath_id
        reaction.ts.stereopath_metadata = {'id': reaction.stereopath_id}
        reaction.prod_opt = [SimpleNamespace(species=product)]
    species.reac_ts_done = [-1] * len(species.reac_obj)
    records = BimolecularNetwork(species, finder.par).as_dict()
    assert len([n for n in records['nodes'] if n['kind'] == 'well']) == 1
    assert len(records['transitions']) == 1
    paths = records['rate_models']['pathways']
    assert len(paths) == 1 and paths[0]['product_complex'] is None
    assert paths[0]['site_counting']['degeneracy'] == 2
    assert paths[0]['site_counting']['unlabelled_model_conversion']['additional_site_multiplier'] == 1.
