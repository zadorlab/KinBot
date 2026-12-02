"""Controlled association geometry, state routing and restart checks."""
import json
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator

from kinbot import bimol_association as association
from kinbot.bimol import _endpoint_configuration
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.stationary_pt import StationaryPoint


def pair():
    a = StationaryPoint('methyl', 0, 2, atom=['C', 'H', 'H', 'H'],
        geom=np.array([[0., 0., 0.], [1.08, 0., 0.], [-.54, .935, 0.], [-.54, -.935, 0.]]))
    b = StationaryPoint('hydrogen', 0, 2, atom=['H'], geom=np.array([[0., 0., 0.]]))
    a.characterize(); b.characterize()
    species = StationaryPoint('pair', 0, 1, fragA=a, fragB=b,
        atom=np.r_[a.atom, b.atom], geom=np.vstack((a.geom, b.geom+[0., 0., 8.])))
    species.characterize()
    return species


def test_first_contact_uses_all_pairs_including_nonmonotonic_shapes():
    a, b = association.separate([[0., 0., 0.]], [[0., 0., -10.], [0., 0., 10.]], 4.)
    np.testing.assert_allclose(b[:, 2], [4., 24.])
    assert association.minimum_distance(a, b) == pytest.approx(4.)
    b, a = association.separate(b, a, 4., direction=[0., 0., -1.])
    assert association.minimum_distance(a, b) == pytest.approx(4.)


def test_failed_calculator_still_saves_the_failure(tmp_path):
    class Fails(Calculator):
        implemented_properties = ['energy', 'forces']
        def calculate(self, *args, **kwargs):
            raise RuntimeError('Startup failed before a trajectory frame')
    atoms = Atoms('H2', positions=[[0., 0., 0.], [.74, 0., 0.]])
    atoms.info.update(charge=0, spin=1)
    _, result = association.minimize(atoms, Fails(), tmp_path, association.settings({}))
    assert not result['converged']
    assert 'Startup failed' in result['error']
    assert (tmp_path/'minimum.json').is_file()


def test_seeded_geometry_and_extended_budget_reuse_completed_minima(tmp_path, monkeypatch):
    species = pair()
    monkeypatch.setattr(association, '_optimized_fragments', lambda symbols, conformers, *args: conformers)
    starts = []
    def minimum(atoms, calculator, directory, options):
        starts.append(atoms.positions.copy())
        assert association.minimum_distance(atoms.positions[:4], atoms.positions[4:]) == pytest.approx(4.)
        return atoms, dict(converged=True, energy_eV=0., geometry=atoms.positions.tolist(),
            identity=_endpoint_configuration(atoms), association_path_usable=True)
    monkeypatch.setattr(association, 'minimize', minimum)
    args = (species, [species.fragA.geom.tolist()], [species.fragB.geom.tolist()], None, tmp_path)
    first = association.run_search(*args, overrides=dict(max_poses=2))
    first_geometries = [a.copy() for a in starts]
    assert first['status'] == 'finished'
    again = association.run_search(*args, overrides=dict(max_poses=2))
    assert again == json.loads(json.dumps(first))
    assert len(starts) == len(first_geometries)
    association.run_search(*args, overrides=dict(max_poses=4))
    for a, b in zip(first_geometries, starts[len(first_geometries):]):
        np.testing.assert_allclose(a, b)
    with pytest.raises(ValueError, match='settings or conformers changed'):
        association.run_search(*args, overrides=dict(max_poses=4, distance=4.1))


@pytest.mark.parametrize('calculator', ['gaussian', 'qchem', 'orca'])
@pytest.mark.parametrize('level', ['l0', 'l1'])
def test_worker_uses_assigned_level_and_fragment_multiplicities(tmp_path, monkeypatch, calculator, level):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50., bimol_families=['association'],
        l0_profile=dict(calculator=calculator, method='hf', basis='sto-3g'),
        l1_profile=dict(calculator=calculator, method='b3lyp', basis='6-31g(d)'))))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    qc = QuantumChemistry(par).for_level(level)
    species = pair()
    species.reac_obj = []
    qc.check_qc = Mock(return_value=0)
    qc._write_bimol_job = Mock()
    species.fragA.conformer_geom = [species.fragA.geom + .12]
    species.fragB.conformer_geom = [species.fragB.geom - .15]
    previous = dict(conformers_a=[species.fragA.geom.tolist()],
                    conformers_b=[species.fragB.geom.tolist()]) if level == 'l1' else None
    job = qc.qc_barrierless_fragments(species, previous)
    values = qc._write_bimol_job.call_args.args[2]
    np.testing.assert_array_equal(values['payload']['conformers_a'], [species.fragA.geom])
    np.testing.assert_array_equal(values['payload']['conformers_b'], [species.fragB.geom])
    key = 'multiplicity' if calculator == 'qchem' else 'mult'
    assert values['calculator_kwargs'][key] == 1
    assert [kw[key] for kw in values['fragment_kwargs']] == [2, 2]
    assert '/'+level+'/' in job
    method = values['calculator_kwargs'].get('method', values['calculator_kwargs'].get('orcasimpleinput', ''))
    assert ('hf' if level == 'l0' else 'b3lyp') in method.lower()
    from kinbot import kb_path
    source = Path(kb_path, 'tpl', 'ase_bimol_barrierless.tpl.py').read_text().format(**values)
    compile(source, job+'.py', 'exec')


def test_explicit_other_family_submits_no_association():
    qc = Mock()
    association.prepare(NS(), dict(bimol=1, bimol_families=['abstraction']), qc)
    qc.assert_not_called()


def test_worker_failure_preserves_ordinary_search_and_legacy_qc(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    qc = NS(qc_barrierless_fragments=Mock(return_value='bimol/association/l0/search'),
            check_qc=Mock(return_value='error'))
    species = NS()
    association.prepare(species, dict(bimol=1, bimol_families=['association'],
        bimol_association_branching='equal'), qc)
    assert species.bimol_associations == []
    qc.qc_barrierless_fragments.assert_called_once()


def atomic_pair():
    a = StationaryPoint('hydrogen_a', 0, 2, atom=['H'], geom=np.zeros((1, 3)))
    b = StationaryPoint('hydrogen_b', 0, 2, atom=['H'], geom=np.zeros((1, 3)))
    a.characterize(); b.characterize()
    species = StationaryPoint('pair', 0, 1, fragA=a, fragB=b,
        atom=['H', 'H'], geom=np.array([[0., 0., 0.], [0., 0., 4.]]))
    species.characterize()
    return species


def test_real_minimizer_associates_from_far_at_both_levels_with_small_steps(tmp_path):
    # A smooth analytic potential tests the optimizer, not a chemical model.
    from ase.calculators.morse import MorsePotential
    species = atomic_pair()
    calculator = MorsePotential(epsilon=4., rho0=1., r0=.74, rcut1=10., rcut2=12.)
    conformers = [[[0., 0., 0.]]]
    l0 = association.run_search(species, conformers, conformers, calculator,
        tmp_path/'l0', overrides=dict(max_poses=2))
    assert len(l0['poses']) == len(l0['adducts']) == 1
    l1 = association.run_search(species, l0['conformers_a'], l0['conformers_b'], calculator,
        tmp_path/'l1', overrides=dict(max_poses=2), previous=l0)
    assert len(l1['adducts']) == 1
    for report in (l0, l1):
        pose = report['poses'][0]
        assert pose['start_distance_A'] == pytest.approx(4.)
        assert pose['result']['association_path_usable']
        assert pose['result']['optimizer'] == 'Sella'
        assert pose['result']['maximum_atomic_step_A'] <= .03500001
        assert pose['result']['largest_energy_increase_eV'] <= 1.e-5
        geometry = np.asarray(report['adducts'][0]['geometry'])
        assert np.linalg.norm(geometry[1]-geometry[0]) == pytest.approx(.74, abs=1.e-4)
    farther = l1['approach_checks'][0]
    assert farther['farther_start_distance_A'] == 4.5
    assert farther['farther_result']['association_path_usable']
    assert farther['farther_result']['identity'] == l1['adducts'][0]['identity']
    assert farther['changed_bonds'] == [[0, 1]]
    assert [sample['changed_bond_distances_A'][0] for sample in farther['radial_samples']] == pytest.approx([3.9, 4., 4.1])


def test_sella_respects_an_explicit_approach_step_limit(tmp_path):
    from ase.calculators.morse import MorsePotential
    atoms = Atoms('H2', positions=[[0., 0., 0.], [0., 0., 2.]])
    atoms.info.update(charge=0, spin=1)
    _, result = association.minimize(atoms,
        MorsePotential(epsilon=4., rho0=1., r0=.74, rcut1=10., rcut2=12.),
        tmp_path, association.settings(dict(maxstep=.02)))
    assert result['converged'] and result['association_path_usable']
    assert result['optimizer'] == 'Sella'
    assert result['maximum_atomic_step_A'] <= .02000001
    assert 'Sella' in (tmp_path/'opt.log').read_text()


def test_completed_earlier_minimum_is_not_relabelled_as_sella(tmp_path):
    from ase.calculators.morse import MorsePotential
    atoms = Atoms('H2', positions=[[0., 0., 0.], [0., 0., .74]])
    atoms.info.update(charge=0, spin=1)
    options = association.settings({})
    association.minimize(atoms, MorsePotential(), tmp_path, options)
    path = tmp_path/'minimum.json'
    saved = json.loads(path.read_text())
    saved.pop('optimizer')
    path.write_text(json.dumps(saved))
    original = path.read_bytes()
    calculator = Mock()
    _, result = association.minimize(atoms, calculator, tmp_path, options)
    assert result['optimizer'] == 'BFGS'
    assert not calculator.mock_calls
    assert path.read_bytes() == original


def test_sella_can_recover_its_radius_after_a_poor_step(tmp_path):
    # A smooth analytic cluster combines a weak approach with steep repulsion;
    # a smaller radius must not become a permanent limit for every later step.
    from ase.calculators.lj import LennardJones
    atoms = Atoms('C3', positions=[[0., 0., 0.], [1.1, 0., 0.], [.3, 2.8, 0.]])
    atoms.info.update(charge=0, spin=1)
    _, result = association.minimize(atoms, LennardJones(), tmp_path,
                                    association.settings(dict(steps=150)))
    assert result['converged']
    assert result['maximum_atomic_step_A'] <= .03500001
    radii = [float(fields[6]) for line in (tmp_path/'opt.log').read_text().splitlines()
             if (fields := line.split()) and fields[0] == 'Sella']
    smallest = min(range(len(radii)), key=radii.__getitem__)
    assert radii[smallest] < .035
    assert max(radii[smallest:]) > 1.1 * radii[smallest]


def test_uphill_optimizer_iterate_does_not_reject_a_minimum(tmp_path):
    # Morse has a single minimum and no intervening barrier. Sella can still
    # overshoot the stiff stretch before correcting its Hessian estimate.
    from ase.calculators.morse import MorsePotential
    atoms = Atoms('H2', positions=[[0., 0., 0.], [0., 0., .755]])
    atoms.info.update(charge=0, spin=1)
    options = association.settings({})
    _, result = association.minimize(atoms,
        MorsePotential(epsilon=4., rho0=6., r0=.74, rcut1=10., rcut2=12.), tmp_path, options)
    assert result['converged'] and result['association_path_usable']
    assert result['largest_energy_increase_eV'] > 1.e-5
    assert result['maximum_atomic_step_A'] <= .03500001
    path = tmp_path/'minimum.json'
    saved = json.loads(path.read_text())
    saved['association_path_usable'] = False
    path.write_text(json.dumps(saved))
    original = path.read_bytes()
    _, reused = association.minimize(atoms, Mock(), tmp_path, options)
    assert reused['association_path_usable'] and reused['optimizer'] == 'Sella'
    assert path.read_bytes() == original


@pytest.mark.parametrize('change', [dict(converged=False),
                                   dict(maximum_atomic_step_A=.1),
                                   dict(energy_eV=float('nan')),
                                   dict(maximum_force_eV_A=float('nan'))])
def test_refreshing_usable_path_still_requires_a_converged_bounded_result(change):
    result = dict(converged=True, energy_eV=-1., maximum_force_eV_A=.0005,
                  maximum_atomic_step_A=.03, largest_energy_increase_eV=.1)
    result.update(change)
    assert not association._usable_path(result, association.settings({}))


def test_association_free_potential_does_not_certify_an_adduct(tmp_path):
    from ase.calculators.morse import MorsePotential
    species = atomic_pair()
    conformers = [[[0., 0., 0.]]]
    # A finite cutoff before the starting distance leaves separated atoms.
    l0 = association.run_search(species, conformers, conformers, MorsePotential(),
        tmp_path, overrides=dict(max_poses=2))
    assert l0['adducts'] == []
    assert l0['poses'][0]['kind'] == 'encounter'
    l1 = association.run_search(species, conformers, conformers, None,
        tmp_path/'l1', previous=l0, overrides=dict(max_poses=2))
    assert l1['poses'] == [] and l1['adducts'] == []


def configured_worker(tmp_path, monkeypatch, calculator='gaussian', level='l0'):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50.,
        l0_profile=dict(calculator=calculator, method='hf', basis='sto-3g'),
        l1_profile=dict(calculator=calculator, method='b3lyp', basis='6-31g(d)'))))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    qc = QuantumChemistry(par).for_level(level)
    qc.check_qc = Mock(return_value=0)
    qc._write_bimol_job = Mock()
    return qc


def test_budget_extension_checks_calculation_settings_before_reusing_minima(tmp_path, monkeypatch):
    qc = configured_worker(tmp_path, monkeypatch)
    species = pair()
    first = qc.qc_barrierless_fragments(species)
    qc.check_qc.return_value = 'normal'
    qc.par['bimol_barrierless_kwargs'] = dict(max_poses=40)
    second = qc.qc_barrierless_fragments(species)
    assert first == second
    qc.par['calc_kwargs']['integral'] = 'SuperFineGrid'
    with pytest.raises(ValueError, match='calculation settings changed'):
        qc.qc_barrierless_fragments(species)
    qc._write_bimol_job.assert_called_once()


def test_old_finished_worker_does_not_bypass_path_reclassification(tmp_path, monkeypatch):
    qc = configured_worker(tmp_path, monkeypatch)
    old_job = 'bimol/association/l0/association_worker_0032_products'
    qc.check_qc = Mock(side_effect=lambda job: 'normal' if job == old_job else 0)
    report = Path('bimol/association/l0/association.json')
    report.parent.mkdir(parents=True)
    report.write_text(json.dumps(dict(status='finished', options=dict(max_poses=32),
                                     product_policy='complete_product_sets')))
    job = qc.qc_barrierless_fragments(pair())
    assert job != old_job
    qc._write_bimol_job.assert_called_once()


def test_new_force_search_files_do_not_change_association_restart(tmp_path, monkeypatch):
    qc = configured_worker(tmp_path, monkeypatch)
    species = pair()
    first = qc.qc_barrierless_fragments(species)
    values = qc._write_bimol_job.call_args.args[2]
    path = Path('bimol/unrelated/c0001_0001/p000/force/minimum_check/result.json')
    path.parent.mkdir(parents=True)
    path.write_text('{"different_minimum": true}')
    qc.check_qc.return_value = 'normal'
    assert qc.qc_barrierless_fragments(species) == first
    assert qc._write_bimol_job.call_count == 1
    assert 'ordinary_poses' not in values['payload']


def test_worker_characterization_failure_uses_existing_error_result(tmp_path, monkeypatch):
    from kinbot import kb_path
    qc = configured_worker(tmp_path, monkeypatch)
    job = qc.qc_barrierless_fragments(pair())
    values = qc._write_bimol_job.call_args.args[2]
    source = Path(kb_path, 'tpl', 'ase_bimol_barrierless.tpl.py').read_text().format(**values)
    monkeypatch.setattr(StationaryPoint, 'characterize', Mock(side_effect=ValueError('Cannot identify fragment')))
    exec(compile(source, job+'.py', 'exec'), {})
    result = json.loads(Path(job+'_result.json').read_text())
    assert result['status'] == 'error'
    assert 'Cannot identify fragment' in result['error']
    assert Path(job+'.pkl').is_file() and Path(job+'.done').is_file()


@pytest.mark.parametrize('spectrum', [[], [float('nan')], [1000.], [-100.] * 9, [0.] * 9])
def test_incomplete_product_frequencies_cannot_certify_association(spectrum):
    from tests.test_bimol_addition import point
    from kinbot.stereo_identity import canonical_identity
    product = point('C', 1)
    product.energy, product.zpe, product.freq = -1., 0., spectrum
    with pytest.raises(ValueError, match='frequencies'):
        association.check_product(product, canonical_identity(product)['id'], 50.)


@pytest.mark.parametrize('high_level', [0, 1])
def test_product_uses_selected_level_reference_and_source_job(tmp_path, monkeypatch, high_level):
    from ase.db import connect
    from kinbot import constants
    from kinbot import bimol, optimize
    from kinbot.species_routing import routing_name
    species = atomic_pair()
    species.energy, species.zpe = -2., .01
    geometry = [[0., 0., 0.], [0., 0., .74]]
    atoms = Atoms('H2', positions=geometry)
    atoms.info.update(charge=0, spin=1)
    identity = _endpoint_configuration(atoms)
    point = StationaryPoint('product', 0, 1, atom=['H', 'H'], geom=np.array(geometry))
    point.characterize()
    job = routing_name(point)+'_well'
    database = connect(tmp_path/'kinbot.db')
    database.write(atoms, name=job, data=dict(energy=-2.1/constants.EVtoHARTREE,
        zpe=.02, frequencies=[1000.], status='normal'))
    backend = NS(db=database, qc='gauss', check_qc=Mock(return_value='normal'),
                 get_qc_geom=Mock(), qc_opt=Mock())
    qc = NS(for_level=Mock(return_value=backend))
    class OrdinaryOptimize:
        def __init__(self, point, par, qc, wait):
            self.species, self.par, self.shigh = point, par, 1
        def do_optimization(self):
            pass
    def selected(optimization, qc):
        point = optimization.species
        point.energy = -2.2 if high_level else -2.1
        point.source_job = job+'_high' if high_level else job
    monkeypatch.setattr(optimize, 'Optimize', OrdinaryOptimize)
    monkeypatch.setattr(bimol, 'load_selected_species_properties', selected)
    candidate = dict(identity=identity, geometry=geometry, pose=0)
    report = dict(poses=[dict(pose=0)], approach_checks=[])
    result = association.prepare_product(species, candidate, report,
        dict(high_level=high_level), qc, association.settings({}))
    expected_energy = -2.2 if high_level else -2.1
    assert result['source_job'] == (job+'_high' if high_level else job)
    assert result['level'] == ('L2' if high_level else 'L1')
    assert result['reaction_energy_kcal'] == pytest.approx(
        (expected_energy+.02-species.energy-species.zpe)*constants.AUtoKCAL)
    assert result['farther_approach_confirmed'] is False
    qc.for_level.assert_called_once_with('l1')


def test_one_failed_product_does_not_abort_other_products(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    reports = dict(l0=dict(adducts=[dict(identity=dict(id='first')),
                                  dict(identity=dict(id='second'))]), l1=dict(adducts=[dict(identity=dict(id='first')),
                                                          dict(identity=dict(id='second'))]))
    def worker(species, previous):
        level = 'l1' if previous else 'l0'
        Path(level + '_result.json').write_text(json.dumps(dict(status='normal')))
        return level
    monkeypatch.setattr(association, 'run_search', lambda *args, **kwargs:
                        reports[args[4].name])
    backend = NS(qc_barrierless_fragments=worker, check_qc=Mock(return_value='normal'))
    qc = NS(for_level=Mock(return_value=backend))
    monkeypatch.setattr(association, 'prepare_product',
        Mock(side_effect=[ValueError('Missing frequencies'), dict(product='valid')]))
    monkeypatch.setattr(association, 'skip_covered_reactions', Mock())
    species = pair()
    for report in reports.values():
        report.update(conformers_a=[species.fragA.geom], conformers_b=[species.fragB.geom])
    association.prepare(species, dict(bimol=1, bimol_families=['association'],
        bimol_association_branching='equal'), qc)
    assert species.bimol_associations == [dict(product='valid')]
    assert qc.for_level.call_args_list[0].args == ('l0',)
    assert qc.for_level.call_args_list[1].args == ('l1',)


@pytest.mark.parametrize('calculator', ['gaussian', 'qchem', 'orca'])
def test_profile_overrides_do_not_change_fragment_or_pair_spin(tmp_path, monkeypatch, calculator):
    qc = configured_worker(tmp_path, monkeypatch, calculator)
    key = 'multiplicity' if calculator == 'qchem' else 'mult'
    qc.par['calc_kwargs'].update(charge=1, **{key: 3})
    qc.qc_barrierless_fragments(pair())
    values = qc._write_bimol_job.call_args.args[2]
    assert values['calculator_kwargs']['charge'] == 0
    assert values['calculator_kwargs'][key] == 1
    assert [kw['charge'] for kw in values['fragment_kwargs']] == [0, 0]
    assert [kw[key] for kw in values['fragment_kwargs']] == [2, 2]


def test_interrupted_pose_is_preserved_without_blocking_larger_search(tmp_path):
    from ase.calculators.morse import MorsePotential
    from ase.io import write
    species = atomic_pair()
    saved = tmp_path/'p0000'
    saved.mkdir()
    partial = Atoms('H2', positions=[[0., 0., .1], [0., 0., 3.9]])
    write(saved/'opt.traj', partial)
    calculator = MorsePotential(epsilon=4., rho0=1., r0=.74, rcut1=10., rcut2=12.)
    report = association.run_search(species, [[[0., 0., 0.]]], [[[0., 0., 0.]]],
        calculator, tmp_path, overrides=dict(max_poses=2))
    assert report['status'] == 'finished'
    result = report['poses'][0]['result']
    assert result['interrupted'] and not result['converged']
    assert result['optimizer'] == 'unknown'
    assert report['adducts'] == []
    np.testing.assert_array_equal(result['geometry'], partial.positions)
    assert (saved/'opt.traj').exists()
    initial = Atoms(species.atom, positions=result['input']['geometry'])
    initial.info.update(charge=species.charge, spin=species.mult)
    _, cached = association.minimize(initial, Mock(), saved, association.settings({}))
    assert cached['optimizer'] == 'unknown'


@pytest.mark.parametrize('level', ['l0', 'l1'])
@pytest.mark.parametrize('second_product', ['[CH2]CO', 'CC[O]'])
def test_success_does_not_skip_other_orientations(tmp_path, monkeypatch, level, second_product):
    from scipy.spatial.transform import Rotation
    from tests.test_bimol_addition import pair as addition_pair, point
    species = addition_pair('C=C', '[OH]')
    products = []
    for smiles in ['[CH2]CO', second_product]:
        product = point(smiles, 2)
        # Preserve the input atom order for the saved calculation geometry.
        available = {symbol: list(np.flatnonzero(np.asarray(product.atom) == symbol))
                     for symbol in set(product.atom)}
        order = [available[symbol].pop(0) for symbol in species.atom]
        atoms = Atoms(species.atom, positions=product.geom[order])
        atoms.info.update(charge=0, spin=2)
        products.append(atoms)
    shared_l0_product = _endpoint_configuration(products[0])
    rng = np.random.default_rng(37)
    previous = dict(input_sha256='same_l0_calculation', adducts=[dict(identity=shared_l0_product)],
        poses=[dict(kind='adduct', seed=dict(conformers=[0, 0],
                    rotation_a=Rotation.random(random_state=rng).as_matrix().tolist(),
                    rotation_b=Rotation.random(random_state=rng).as_matrix().tolist()),
                    result=dict(association_path_usable=True, identity=shared_l0_product))
               for _ in range(2)])
    calls = []
    def minimum(atoms, calculator, directory, options):
        calls.append(str(directory))
        product = products[len(calls)-1]
        return product, dict(converged=True, association_path_usable=True,
            geometry=product.positions.tolist(), energy_eV=-10.,
            identity=_endpoint_configuration(product))
    monkeypatch.setattr(association, '_optimized_fragments', lambda symbols, conformers, *args: conformers)
    monkeypatch.setattr(association, '_approach_checks', lambda *args: [])
    monkeypatch.setattr(association, 'minimize', minimum)
    report = association.run_search(species, [species.fragA.geom.tolist()],
        [species.fragB.geom.tolist()], None, tmp_path, overrides=dict(max_poses=2),
        previous=previous if level == 'l1' else None)
    assert len(calls) == len(report['poses']) == 2
    assert len(report['adducts']) == (1 if second_product == '[CH2]CO' else 2)


def test_older_l1_worker_cannot_claim_all_orientations_were_tried(tmp_path, monkeypatch):
    qc = configured_worker(tmp_path, monkeypatch, level='l1')
    report = Path('bimol/association/l1/association.json')
    report.parent.mkdir(parents=True)
    report.write_text(json.dumps(dict(status='finished', options=dict(max_poses=32))))
    qc.check_qc.return_value = 'normal'
    with pytest.raises(ValueError, match='may have skipped orientations'):
        qc.qc_barrierless_fragments(pair(), previous=dict(from_l0=True))
    assert not qc.check_qc.called
    assert not qc._write_bimol_job.called


@pytest.mark.parametrize('status', ['normal', 'error'])
def test_no_eligible_l0_adduct_does_not_create_an_l1_worker(
        tmp_path, monkeypatch, status):
    monkeypatch.chdir(tmp_path)
    levels = []

    class QC:
        def for_level(self, level):
            levels.append(level)
            assert level == 'l0', 'An empty or failed L0 search needs no L1 calculator.'
            return self

        def qc_barrierless_fragments(self, species, previous):
            assert previous is None
            Path('association_l0_result.json').write_text(json.dumps(dict(status='normal')))
            return 'association_l0'

        def check_qc(self, job):
            return status

    species = pair()
    monkeypatch.setattr(association, 'run_search', lambda *a, **k: dict(adducts=[]))
    association.prepare(species,
        dict(bimol=1, bimol_families=['association'], bimol_association_branching='equal'), QC())
    assert levels == ['l0']
    assert species.bimol_associations == []


def test_rotating_methane_can_move_deuterium_towards_oh():
    from scipy.spatial.transform import Rotation
    methane = np.array([[0., 0., 0.], [1., 1., 1.], [1., -1., -1.],
                        [-1., 1., -1.], [-1., -1., 1.]]) * .63
    first = Atoms('CH4OH', positions=np.vstack([methane, [4., 1., 2.], [4.3, 1.8, 2.3]]))
    first.info.update(charge=0, spin=2)
    second = first.copy()
    rotation = Rotation.from_rotvec(np.deg2rad(120.) * methane[2] / np.linalg.norm(methane[2]))
    second.positions[:5] = rotation.apply(methane)
    assert association.equivalent(first, second)
    for atoms in (first, second):
        atoms.info['isotopes'] = [0, 2, 0, 0, 0, 0, 0]
    assert not association.equivalent(first, second)


def test_orca_association_minimum_can_request_forces(tmp_path, monkeypatch):
    from ase.calculators.morse import MorsePotential
    from kinbot.ase_modules.calculators.orca import ORCA, OrcaProfile
    calc = ORCA(profile=OrcaProfile(command='orca'), directory=tmp_path)
    potential = MorsePotential(r0=.74)
    def calculate(atoms, properties, system_changes):
        potential.calculate(atoms, properties, system_changes)
        calc.results = potential.results.copy()
    monkeypatch.setattr(calc, 'calculate', calculate)
    atoms = Atoms('H2', positions=[[0., 0., 0.], [0., 0., .76]])
    atoms.info.update(charge=0, spin=1)
    _, result = association.minimize(atoms, calc, tmp_path, association.settings({}))
    assert result['converged']
    assert np.isfinite(result['energy_eV'])
