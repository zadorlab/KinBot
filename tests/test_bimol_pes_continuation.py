"""PES dispatch from optimized adducts; no electronic-structure jobs are run."""
import copy
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import Mock
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from kinbot import bimol, constants, license_message, pes
from kinbot.bimol_network import _species_data
from kinbot.parameters import Parameters
from kinbot.reaction_generator import ReactionGenerator
from kinbot.run_format import ensure_current_run
from kinbot.species_routing import routing_name
from kinbot.stereo_identity import require_supported_identity
from tests.test_bimol_addition import pair, point
from tests.test_bimol_addition_mess import analytic_data
from tests.test_bimol_association_mess import methane_pair


def write_empty_summary(name):
    # A completed search with zero reactions writes just the KinBot license header.
    (Path(name)/f'summary_{name}.out').write_text(license_message.message)


def input_parameters(root, species, **overrides):
    data = dict(bimol=1, structure=[
        [value for atom, xyz in zip(fragment.atom, fragment.geom)
         for value in (str(atom), *map(float, xyz))]
        for fragment in (species.fragA, species.fragB)],
        charge=[species.fragA.charge, species.fragB.charge],
        mult=[species.fragA.mult, species.fragB.mult, species.mult],
        barrier_threshold=50., high_level=0, rotor_scan=0, conformer_search=0,
        me=0, queuing='local', pes=1, L3_calc=0, sigma=3.5, epsilon=100.,
        l0_profile=dict(calculator='fairchem', model_path='uma-s-1p1', device='cpu'),
        l1_profile=dict(calculator='fairchem', model_path='uma-m-1p1', device='cpu'))
    data.update(overrides)
    source = root/'input.json'
    source.write_text(json.dumps(data))
    return source, Parameters(source).par


def enter_worker(tmp_path, monkeypatch, species, **overrides):
    source, par = input_parameters(tmp_path, species, **overrides)
    ensure_current_run(create=True)
    Path('chemids').write_text('initial_pair\n')
    worker = tmp_path/'initial_pair'
    ensure_current_run(worker, create=True)
    monkeypatch.chdir(worker)
    return source, par


@pytest.mark.parametrize('unit', ['K', 'J/mol', 'cm-1'])
@pytest.mark.parametrize('me', [0, 1])
def test_initial_pair_input_and_restart_keep_fragment_states(tmp_path, monkeypatch, unit, me):
    monkeypatch.chdir(tmp_path)
    source, par = input_parameters(tmp_path, pair('C=C', '[OH]'), me=me, epsilon_unit=unit)
    initial = bimol.prepare_reactants(par)
    assert initial.charge == 0 and initial.mult == 2
    pes.write_bimolecular_input(source, initial, par)
    path = tmp_path/routing_name(initial)/(routing_name(initial)+'.json')
    saved = Parameters(path).par
    assert saved['bimol'] == saved['pes'] == 1
    assert saved['me'] == me
    assert saved['charge'] == [0, 0] and saved['mult'] == [1, 2, 2]
    assert saved['structure'] == par['structure']
    assert saved['epsilon_unit'] == ('cm-1' if me else unit)
    assert saved['epsilon'] == pytest.approx(par['epsilon'])
    restarted = bimol.prepare_reactants(saved)
    assert routing_name(restarted) == routing_name(initial)
    pes.write_bimolecular_input(source, initial, par)
    # Same total charge is insufficient: the input also identifies each ion.
    previous = json.loads(path.read_text())
    previous['charge'] = [1, -1]
    path.write_text(json.dumps(previous))
    with pytest.raises(ValueError):
        pes.write_bimolecular_input(source, initial, par)
    assert json.loads(path.read_text())['charge'] == [1, -1]


@pytest.mark.parametrize('high_level', [0, 1])
def test_adduct_queue_uses_selected_energy_state_and_profiles(tmp_path, monkeypatch, high_level):
    monkeypatch.chdir(tmp_path)
    parent = pair('C=C', '[OH]')
    source, par = enter_worker(tmp_path, monkeypatch, parent,
        high_level=high_level, conformer_search=high_level,
        barrier_threshold_L2=40. if high_level else None)
    parent.energy, parent.zpe = -100., .02
    product = point('[CH2]CO', 2)
    product.energy, product.zpe = -100.05, .025
    assert pes.add_well(source, parent, product, par)
    name = routing_name(product)
    child = Parameters(tmp_path/name/(name+'.json')).par
    relative = (-.05+.005)*constants.AUtoKCAL
    key = 'barrier_threshold_L2' if high_level else 'barrier_threshold'
    assert child[key] == pytest.approx((40. if high_level else 50.)-relative)
    assert child['bimol'] == 0 and child['pes'] == 1
    assert child['charge'] == 0 and child['mult'] == 2
    assert child['l0_profile']['model_path'] == 'uma-s-1p1'
    assert child['l1_profile']['model_path'] == 'uma-m-1p1'
    np.testing.assert_allclose(np.array(child['structure']).reshape(-1, 4)[:, 1:].astype(float), product.geom)
    assert not pes.add_well(source, parent, product, par)
    assert (tmp_path/'chemids').read_text().splitlines() == ['initial_pair', name]


@pytest.mark.parametrize('modes', [(1, 1), (1, 0), (0, 0)])
def test_concurrent_discovery_prepares_only_one_child(tmp_path, monkeypatch, modes):
    monkeypatch.chdir(tmp_path)
    parent = methane_pair()
    source, par = enter_worker(tmp_path, monkeypatch, parent)
    product = parent.bimol_associations[0]['products'][0]
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(lambda mode: pes.add_well(
            source, parent, product, dict(par, bimol=mode)), modes))
    assert sorted(results) == [False, True]
    assert (tmp_path/'chemids').read_text().splitlines().count(routing_name(product)) == 1


@pytest.mark.parametrize('assumed', [False, True])
def test_completed_association_without_any_ts_queues_molecular_search(
        tmp_path, monkeypatch, assumed):
    monkeypatch.chdir(tmp_path)
    parent = methane_pair()
    parent.bimol_associations[0]['declared'] = assumed
    source, par = enter_worker(tmp_path, monkeypatch, parent)
    monkeypatch.setattr(bimol, 'prepare_bimolecular_reactions', lambda *args: None)
    ReactionGenerator(parent, par, SimpleNamespace(), source).generate()
    name = routing_name(parent.bimol_associations[0]['products'][0])
    assert (tmp_path/name/(name+'.json')).is_file()
    assert (tmp_path/'chemids').read_text().splitlines() == ['initial_pair', name]
    assert json.loads(Path('bimol_network.json').read_text())['transitions'] == []


def test_no_pes_mode_does_not_create_continuation_inputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    parent = methane_pair()
    assert not pes.add_well('not_opened.json', parent,
                            parent.bimol_associations[0]['products'][0], {'pes': 0})
    assert list(tmp_path.iterdir()) == []


def test_no_kinbot_restores_prepared_associations_with_their_mirror_reference(
        tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    parent = pair('C=CC', '[OH]')
    source, par = enter_worker(tmp_path, monkeypatch, parent, optical_population='racemic')
    product = point('[CH2][C@H](O)C', 2)
    analytic_data(product, -2.1)
    product.optical_reference = require_supported_identity(product)
    product.optical_population = 'racemic'
    name = routing_name(product)
    product.geom = product.geom * [-1., 1., 1.]
    assert pes.add_well(source, parent, product, par)
    absent = point('OC[CH]C', 2)
    analytic_data(absent, -2.1)
    network = dict(nodes=[dict(id=key, kind='well', stationary_point=_species_data(p))
                          for key, p in (('prepared', product), ('absent', absent))],
                   associations=[dict(product=key) for key in ('prepared', 'absent')])
    Path('bimol_network.json').write_text(json.dumps(network))
    monkeypatch.chdir(tmp_path)
    Path('chemids').write_text('initial_pair\n')
    with caplog.at_level(logging.WARNING):
        pes.get_wells('initial_pair')
        pes.get_wells('initial_pair')
    assert Path('chemids').read_text().splitlines() == ['initial_pair', name]
    assert 'no prepared PES input' in caplog.text
    assert not (tmp_path/routing_name(absent)).exists()


def test_pes_pool_launches_pair_adduct_and_further_molecular_product(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    parent = pair('C=C', '[OH]')
    parent.energy, parent.zpe = -2., 0.
    source, par = input_parameters(tmp_path, parent)
    initial = bimol.prepare_reactants(par)
    first, second = point('[CH2]CO', 2), point('[CH2]OC', 2)
    first.energy, first.zpe = -2.1, 0.
    second.energy, second.zpe = -2.05, 0.
    submitted = []
    def submit(name, parameters):
        submitted.append(name)
        write_empty_summary(name)
        path = tmp_path/name/(name+'.json')
        child_par = Parameters(path).par
        if name == routing_name(initial):
            assert child_par['bimol'] == 1 and child_par['mult'] == [1, 2, 2]
            current_parent, product = parent, first
        elif name == routing_name(first):
            assert child_par['bimol'] == 0 and child_par['mult'] == 2
            current_parent, product = first, second
        else:
            assert name == routing_name(second)
            return len(submitted)
        previous = Path.cwd()
        try:
            os.chdir(tmp_path/name)
            pes.add_well(path, current_parent, product, child_par)
        finally:
            os.chdir(previous)
        return len(submitted)
    postprocess = Mock()
    monkeypatch.setattr(sys, 'argv', ['pes', str(source)])
    monkeypatch.setattr(pes, 'submit_job', submit)
    monkeypatch.setattr(pes, 'check_status', lambda *args: False)
    monkeypatch.setattr(pes, 'postprocess', postprocess)
    monkeypatch.setattr(pes.time, 'sleep', lambda *args: None)
    pes.main()
    assert submitted == [routing_name(initial), routing_name(first), routing_name(second)]
    arguments = postprocess.call_args.args
    assert arguments[1] == submitted[1:]
    assert arguments[0]['bimol'] == 0 and arguments[0]['mult'] == 2
    assert arguments[0]['me'] == par['me']
    assert arguments[0]['run_me'] == par['run_me']


def test_bimolecular_pes_workers_use_the_controller_source(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source, par = input_parameters(tmp_path, methane_pair())
    name = 'test_worker'
    ensure_current_run(name, create=True)
    launched = Mock(return_value=SimpleNamespace(pid=123))
    monkeypatch.setattr(pes.subprocess, 'Popen', launched)
    monkeypatch.setattr(pes.time, 'sleep', lambda *args: None)
    assert pes.submit_job(name, par) == 123
    args, options = launched.call_args
    assert args[0] == [sys.executable, '-m', 'kinbot.kb', name+'.json']
    assert Path(options['env']['PYTHONPATH'].split(os.pathsep)[0]) == Path(pes.kb_path).parent


def test_no_kinbot_refuses_an_absent_initial_pair_without_creating_it(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    ensure_current_run(create=True)
    source, par = input_parameters(tmp_path, pair('C=C', '[OH]'))
    name = routing_name(bimol.prepare_reactants(par))
    monkeypatch.setattr(sys, 'argv', ['pes', str(source), 'no-kinbot'])
    monkeypatch.setattr(pes, 'submit_job', Mock(side_effect=AssertionError('No jobs allowed')))
    with pytest.raises(ValueError, match='does not exist'):
        pes.main()
    assert not (tmp_path/name).exists()


def test_pes_does_not_pass_an_initial_pair_without_adducts_to_well_readers(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source, par = input_parameters(tmp_path, pair('C=C', '[OH]'))
    monkeypatch.setattr(sys, 'argv', ['pes', str(source)])
    def submit(name, par):
        write_empty_summary(name)
        return 123
    submit = Mock(side_effect=submit)
    monkeypatch.setattr(pes, 'submit_job', submit)
    monkeypatch.setattr(pes, 'check_status', lambda *args: False)
    monkeypatch.setattr(pes.time, 'sleep', lambda *args: None)
    postprocess = Mock(side_effect=AssertionError('A pair is not one well'))
    monkeypatch.setattr(pes, 'postprocess', postprocess)
    pes.main()
    assert submit.call_count == 1
    assert not postprocess.called


def test_ordinary_product_dispatch_keeps_its_existing_input_and_energy_roles(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    parent = methane_pair()
    source, par = enter_worker(tmp_path, monkeypatch, parent)
    product = point('[CH2]CO', 2)
    product.energy, product.zpe = -2.1, .01
    original = copy.copy(product)
    original.geom = product.geom + [0.1, 0., 0.]
    par['bimol'] = 0
    # The starting object and selected-energy object are already separate in
    # ordinary PES. Moving its queue code must not change either role.
    write = Mock(side_effect=[OSError('temporary I/O error'), None])
    monkeypatch.setattr(pes, 'write_input', write)
    monkeypatch.setattr(pes.time, 'sleep', Mock())
    assert pes.add_well(source, parent, product, par, input_product=original)
    assert write.call_count == 2
    assert write.call_args.args[1] is original
    relative = (product.energy+product.zpe-parent.energy-parent.zpe)*constants.AUtoKCAL
    assert write.call_args.args[2] == pytest.approx(par['barrier_threshold']-relative)
    pes.time.sleep.assert_called_once_with(1)


@pytest.mark.parametrize('explicit', [False, True])
def test_kept_pair_and_molecular_child_preserve_their_input_type_and_units(tmp_path, monkeypatch, explicit):
    monkeypatch.chdir(tmp_path)
    parent = methane_pair()
    source, par = input_parameters(tmp_path, parent, me=1)
    if not explicit:
        data = json.loads(source.read_text())
        data.pop('l0_profile')
        data.pop('l1_profile')
        source.write_text(json.dumps(data))
        par = Parameters(source).par
    initial = bimol.prepare_reactants(par)
    pes.write_bimolecular_input(source, initial, par)
    initial_dir = tmp_path/routing_name(initial)
    initial_input = initial_dir/(routing_name(initial)+'.json')
    monkeypatch.chdir(initial_dir)
    (tmp_path/'chemids').write_text(routing_name(initial)+'\n')
    product = parent.bimol_associations[0]['products'][0]
    assert pes.add_well(initial_input, parent, product, Parameters(initial_input).par)
    monkeypatch.chdir(tmp_path)
    name = routing_name(product)
    pes.write_input_keep(source, name, str(tmp_path))
    child = Parameters(tmp_path/name/(name+'.json')).par
    assert child['bimol'] == 0 and child['charge'] == 0 and child['mult'] == 1
    assert child['epsilon_unit'] == 'cm-1'
    assert child['epsilon'] == pytest.approx(par['epsilon'])
    from kinbot.theory import resolve_profiles
    assert resolve_profiles(child) == resolve_profiles(par)
    pes.write_input_keep(source, routing_name(initial), str(tmp_path))
    kept = Parameters(initial_input).par
    assert kept['bimol'] == 1 and kept['mult'] == [2, 2, 1]
    assert kept['epsilon'] == pytest.approx(par['epsilon'])


def test_completed_adduct_without_exits_preserves_capture_and_skips_descendant_mess(
        tmp_path, monkeypatch, caplog):
    from ase import Atoms
    from kinbot.qc import QuantumChemistry
    from kinbot import postprocess
    monkeypatch.chdir(tmp_path)
    parent = methane_pair()
    source, par = input_parameters(tmp_path, parent, me=1)
    initial = bimol.prepare_reactants(par)
    pes.write_bimolecular_input(source, initial, par)
    initial_dir = tmp_path/routing_name(initial)
    initial_input = initial_dir/(routing_name(initial)+'.json')
    (tmp_path/'chemids').write_text(routing_name(initial)+'\n')
    (initial_dir/'me').mkdir()
    initial_capture = initial_dir/'me/capture.out'
    initial_capture.write_text('saved bimolecular capture rates\n')
    product = parent.bimol_associations[0]['products'][0]
    monkeypatch.chdir(initial_dir)
    assert pes.add_well(initial_input, parent, product, Parameters(initial_input).par)
    name = routing_name(product)
    child_dir = tmp_path/name
    child_input = child_dir/(name+'.json')
    parameters = Parameters(child_input).par
    monkeypatch.chdir(child_dir)
    qc = QuantumChemistry(parameters)
    qc.db.write(Atoms(product.atom, positions=product.geom), name=name+'_well',
        data=dict(status='normal', energy=product.energy/constants.EVtoHARTREE,
                  zpe=product.zpe, frequencies=product.freq, charge=0, mult=1))
    (child_dir/'xyz').mkdir()
    postprocess.create_summary_file(product, qc, parameters)
    monkeypatch.chdir(tmp_path)
    Path('me').mkdir()
    Path('molpro').mkdir()
    Path('me/old_rates.out').write_text('previous result\n')
    Path('me/mess_networks.json').write_text('[{"stem":"old_rates"}]')
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    monkeypatch.setattr(pes, 'create_mess_input', Mock(side_effect=AssertionError('No descendant reactions')))
    with caplog.at_level(logging.INFO):
        pes.postprocess(parameters, [name], 'all', [], product.mass, bimol_continuation=True)
    assert 'no descendant MESS calculation is needed' in caplog.text
    assert json.loads(Path('me/mess_networks.json').read_text()) == []
    assert Path('me/old_rates.out').read_text() == 'previous result\n'
    assert initial_capture.read_text() == 'saved bimolecular capture rates\n'
    assert Path('pesviewer.inp').is_file()


def test_cation_association_keeps_product_charge_and_multiplicity(tmp_path, monkeypatch):
    from kinbot.stationary_pt import StationaryPoint
    from tests.test_ion_h2_pst import ion_h2_system
    monkeypatch.chdir(tmp_path)
    product, reaction = ion_h2_system(1)
    first, second = reaction.products
    parent = StationaryPoint('ion and H2', 1, 1,
        atom=[*first.atom, *second.atom],
        geom=np.vstack((first.geom, second.geom+[0., 0., 10.])), fragA=first, fragB=second)
    parent.characterize()
    parent.energy, parent.zpe = -.98, 0.
    source, par = enter_worker(tmp_path, monkeypatch, parent)
    assert pes.add_well(source, parent, product, par)
    name = routing_name(product)
    saved = Parameters(tmp_path/name/(name+'.json')).par
    assert saved['charge'] == 1 and saved['mult'] == 1 and saved['bimol'] == 0


def test_kept_adduct_postprocessing_uses_current_pes_conditions(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    ensure_current_run(create=True)
    parent = methane_pair()
    source, par = input_parameters(tmp_path, parent)
    initial = bimol.prepare_reactants(par)
    pes.write_bimolecular_input(source, initial, par)
    initial_dir = tmp_path/routing_name(initial)
    initial_input = initial_dir/(routing_name(initial)+'.json')
    (tmp_path/'chemids').write_text(routing_name(initial)+'\n')
    monkeypatch.chdir(initial_dir)
    product = parent.bimol_associations[0]['products'][0]
    assert pes.add_well(initial_input, parent, product, Parameters(initial_input).par)
    monkeypatch.chdir(tmp_path)
    name = routing_name(product)
    data = json.loads(source.read_text())
    data.update(keep_chemids=[name], TemperatureList=[777.], PressureList=[321.], run_me=0)
    source.write_text(json.dumps(data))
    monkeypatch.setattr(sys, 'argv', ['pes', str(source)])
    monkeypatch.setattr(pes.time, 'sleep', lambda *args: None)
    def submit(job, parameters):
        assert job == name
        write_empty_summary(job)
        assert Parameters(tmp_path/name/(name+'.json')).par['me'] == 2
        return 123
    monkeypatch.setattr(pes, 'submit_job', submit)
    monkeypatch.setattr(pes, 'check_status', lambda *args: False)
    processed = Mock()
    monkeypatch.setattr(pes, 'postprocess', processed)
    pes.main()
    current = processed.call_args.args[0]
    assert current['bimol'] == 0 and current['mult'] == 1
    assert current['TemperatureList'] == [777.] and current['PressureList'] == [321.]
    assert current['me'] == 0 and current['run_me'] == 0


@pytest.mark.parametrize('child_status', ['complete', 'unfinished', 'skipped'])
def test_no_kinbot_uses_current_conditions_without_rewriting_the_saved_child(
        tmp_path, monkeypatch, caplog, child_status):
    from ase import Atoms
    from kinbot.qc import QuantumChemistry
    monkeypatch.chdir(tmp_path)
    ensure_current_run(create=True)
    parent = methane_pair()
    source, par = input_parameters(tmp_path, parent)
    initial = bimol.prepare_reactants(par)
    pes.write_bimolecular_input(source, initial, par)
    initial_dir = tmp_path/routing_name(initial)
    initial_input = initial_dir/(routing_name(initial)+'.json')
    (tmp_path/'chemids').write_text(routing_name(initial)+'\n')
    monkeypatch.chdir(initial_dir)
    QuantumChemistry(Parameters(initial_input).par)
    product = parent.bimol_associations[0]['products'][0]
    assert pes.add_well(initial_input, parent, product, Parameters(initial_input).par)
    Path('bimol_network.json').write_text(json.dumps(dict(
        nodes=[dict(id='adduct', kind='well', stationary_point=_species_data(product))],
        associations=[dict(product='adduct')])))
    monkeypatch.chdir(tmp_path)
    name = routing_name(product)
    child_input = tmp_path/name/(name+'.json')
    old_input = child_input.read_bytes()
    write_empty_summary(routing_name(initial))
    monkeypatch.chdir(child_input.parent)
    qc = QuantumChemistry(Parameters(child_input).par)
    qc.db.write(Atoms(product.atom, positions=product.geom), name=name+'_well',
                data=dict(status='normal', energy=product.energy/constants.EVtoHARTREE,
                          zpe=product.zpe, frequencies=product.freq, charge=0, mult=1))
    monkeypatch.chdir(tmp_path)
    if child_status == 'complete':
        write_empty_summary(name)
    saved_capture = (initial_dir/'bimol_network.json').read_bytes()
    data = json.loads(source.read_text())
    data.update(TemperatureList=[777.], PressureList=[321.], run_me=0)
    if child_status == 'skipped':
        data.update(keep_chemids=[routing_name(initial), name], skip_chemids=[name])
    source.write_text(json.dumps(data))
    monkeypatch.setattr(sys, 'argv', ['pes', str(source), 'no-kinbot'])
    monkeypatch.setattr(pes, 'submit_job', Mock(side_effect=AssertionError('No new jobs')))
    monkeypatch.setattr(pes, 'check_status', lambda *args: False)
    monkeypatch.setattr(pes.time, 'sleep', lambda *args: None)
    processed = Mock()
    monkeypatch.setattr(pes, 'postprocess', processed)
    if child_status == 'skipped':
        pes.main()
        processed.assert_not_called()
        assert (initial_dir/'bimol_network.json').read_bytes() == saved_capture
        return
    if child_status == 'unfinished':
        with pytest.raises(SystemExit) as stop:
            pes.main()
        assert stop.value.code == 1
        assert f'Missing reaction summary for {name}' in caplog.text
        processed.assert_not_called()
        assert (initial_dir/'bimol_network.json').read_bytes() == saved_capture
        assert not (tmp_path/'me/mess_networks.json').exists()
        return
    pes.main()
    current = processed.call_args.args[0]
    assert processed.call_args.args[1] == [name]
    assert current['TemperatureList'] == [777.] and current['PressureList'] == [321.]
    assert current['me'] == 0 and current['run_me'] == 0
    assert child_input.read_bytes() == old_input
