"""Reverse additions use real L1 records and the ordinary scission procedure."""
import ast
import copy
import json
import pickle
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.db import connect
from ase.calculators.emt import EMT
from ase.io import write

from kinbot import bimol, bimol_scission, reac_family
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reactions.reac_R_Addition_MultipleBond import RAdditionMultipleBond
from kinbot.reactions.reac_r12_cycloaddition import R12Cycloaddition
from tests.test_bimol_addition import enumerate_sites, pair, point


def setup_search(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair('C=C', '[OH]')
    finder = enumerate_sites(species)
    par = dict(finder.par, bimol_addition_search='scission')
    backend = SimpleNamespace(db=connect('kinbot.db'), qc_command='')
    backend.for_level = Mock(return_value=backend)
    submitted = set()
    def status(job):
        if job in submitted:
            submitted.remove(job)
            return 'running'
        return 'normal' if list(backend.db.select(name=job)) else 0
    backend.check_qc = Mock(side_effect=status)
    def optimize(point, geom, ext, initial_product):
        from kinbot.species_routing import routing_name
        assert initial_product
        backend.db.write(Atoms(point.atom, positions=geom), name=routing_name(point) + ext,
            data=dict(status='normal', energy=-100., zpe=.01,
                      frequencies=[100.] * (3 * point.natom - 6)))
        submitted.add(routing_name(point) + ext)
    backend.qc_opt = Mock(side_effect=optimize)
    backend.get_qc_freq = lambda job, natom: (0, list(backend.db.get(name=job).data['frequencies']))
    backend.get_qc_geom = lambda job, natom: (0, backend.db.get(name=job).positions)
    bimol_scission.initialize_product_searches(species, par, backend)
    return species, par, backend


def test_product_pipeline_uses_l1_and_actual_scission_files(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    assert len(species.bimol_product_searches) == 2
    assert not qc.qc_opt.called
    bimol._initialize_pose_searches(species, par)
    assert not species.bimol_pose_searches
    assert bimol_scission.advance_product_searches(species, par, qc)
    def scission(reaction, step, command, bimol):
        assert bimol == 0
        assert reaction.search_from_product
        qc.db.write(Atoms(reaction.species.atom, positions=reaction.species.geom),
            name=reaction.instance_name, data=dict(status='normal', energy=-99.,
                zpe=.01, frequencies=[-500.] + [100.] * (3 * species.natom - 7)))
        return reaction.max_step + 1
    monkeypatch.setattr(reac_family, 'carry_out_reaction', scission)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    promoted = [r for r in species.reac_obj if hasattr(r, 'product_search_result')]
    assert promoted
    for reaction in promoted:
        assert reaction.species is species
        assert not hasattr(reaction, 'l0_validation')
        assert not hasattr(reaction, 'search_candidate')
        assert bimol._l0_endpoint_identities(reaction) is None
        ts = bimol.build_bimolecular_ts(reaction, qc)
        assert ts.source_job == reaction.instance_name
        assert ts.freq[0] == -500.
        assert len(ts.ts_endpoint_graphs) == 2
        bimol.update_bimol_status(reaction, final_status='final_irc_valid')
        assert json.loads(Path(reaction.product_search_result).read_text())['final_status'] == 'final_irc_valid'
    assert all(call.args[0] == 'l1' for call in qc.for_level.call_args_list)


def test_failed_product_does_not_stop_other_products(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    qc.check_qc = Mock(side_effect=lambda job: 'error')
    assert not bimol_scission.advance_product_searches(species, par, qc)
    records = [json.loads(state['result_file'].read_text()) for state in species.bimol_product_searches]
    assert all(record['phase'] == 'product_failed' for record in records)
    assert not qc.qc_opt.called


def test_restart_reads_scission_step_and_inputs(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    paths = [state['result_file'] for state in species.bimol_product_searches]
    for path in paths:
        data = json.loads(path.read_text())
        data.update(scission_step=7, phase='scission')
        path.write_text(json.dumps(data))
    # Recreate the controller from the same reactants, as an actual restart does.
    fresh = pair('C=C', '[OH]')
    enumerate_sites(fresh)
    bimol_scission.initialize_product_searches(fresh, par, qc)
    assert all(state['step'] == 7 for state in fresh.bimol_product_searches)
    assert [state['result_file'] for state in fresh.bimol_product_searches] == paths


@pytest.mark.parametrize('calculator', ['gauss', 'qchem', 'orca', 'fc'])
def test_ordinary_scission_writes_constraints_at_l1(tmp_path, monkeypatch, calculator):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=100.,
        qc='gauss', method='hf', basis='sto-3g', scan_method='b3lyp',
        queuing='local', error_missing_local=0, high_level=0)))
    par = Parameters('input.json', show_warnings=False).par
    par.update(qc=calculator, bimol=1, fc_model_path='test-model')
    qc = QuantumChemistry(par, profile_backend=True)
    qc.submit_qc = Mock(return_value=1)
    qc.check_qc = Mock(return_value=0)
    qc.is_in_database = Mock(return_value=False)
    species = pair('C=C', '[OH]')
    enumerate_sites(species)
    from kinbot.bimol_adducts import enumerate_adducts
    seed = enumerate_adducts(species.reac_obj[0], [species.fragA.geom],
                             [species.fragB.geom])[0]
    from kinbot.stationary_pt import StationaryPoint
    adduct = StationaryPoint('adduct', 0, 2, atom=species.atom, geom=seed['geom'])
    adduct.characterize()
    reaction = RAdditionMultipleBond(adduct, qc, qc.par, seed['instance'], 'pi_scission_test')
    reaction.search_from_product = True
    monkeypatch.setattr(reac_family.modify_geom, 'modify_coordinates',
                        lambda *args, **kwargs: (True, seed['geom']))
    assert reac_family.carry_out_reaction(reaction, 0, '', bimol=0) == (12 if calculator == 'fc' else 1)
    script = Path('pi_scission_test.py').read_text()
    ast.parse(script)
    assignments = {node.targets[0].id: node.value for node in ast.parse(script).body
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)}
    kwargs = ast.literal_eval(assignments['kwargs'])
    if calculator == 'gauss':
        assert kwargs['method'] == 'hf'
        assert 'ModRedun' in kwargs['opt']
        assert kwargs['addsec']
        later = qc.get_qc_arguments('pi_scission_test', 2, 0, adduct.nel,
            ts=1, step=1, max_step=12, search_from_product=True)
        assert later['opt'] == 'ModRedun,Loose,CalcFC'
        assert later['method'] == 'hf'
    elif calculator == 'qchem':
        assert 'CONSTRAINT' in kwargs['addsec']
        assert kwargs['method'] == 'hf'
    elif calculator == 'orca':
        assert 'const.fix_bond' in script
    else:
        assert ast.literal_eval(assignments['reverse'])['instance'] == list(seed['instance'])
        assert 'constrained_ts_step(mol,' in script
    qc.submit_qc.reset_mock()
    next_step = 12 if calculator == 'fc' else 1
    qc.check_qc.return_value = 'running'
    assert reac_family.carry_out_reaction(reaction, next_step, '') == next_step
    qc.get_qc_geom = Mock(side_effect=AssertionError('Missing worker geometry was read'))
    for status in (0, 'error'):
        qc.check_qc.return_value = status
        assert reac_family.carry_out_reaction(reaction, next_step, '') == -1
    qc.submit_qc.assert_not_called()


@pytest.mark.parametrize('reaction_class,smiles,reverse,fail_step', [
    (R12Cycloaddition, 'C1CO1', True, 1),          # One epoxide opening step per worker.
    (RAdditionMultipleBond, '[CH2]CO', True, 2),   # Several beta-scission steps per worker.
    (RAdditionMultipleBond, '[CH2]CO', False, 1),  # Ordinary hydroxyethyl beta scission.
    (R12Cycloaddition, 'C1CO1', False, 1),         # Ordinary unimolecular ring opening.
])
def test_fairchem_reverse_worker_records_sella_exception(
        tmp_path, monkeypatch, reaction_class, smiles, reverse, fail_step):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=100., queuing='local')))
    par = Parameters('input.json').par
    par.update(qc='fc', bimol=int(reverse), fc_model_path='test-model')
    qc = QuantumChemistry(par, profile_backend=True)
    qc.submit_qc = Mock(return_value=1)
    species = point(smiles, 1 if reaction_class is R12Cycloaddition else 2)
    reaction = reaction_class(species, qc, par, list(np.arange(3)), 'opening')
    reaction.search_from_product = reverse
    monkeypatch.setattr(reac_family.modify_geom, 'modify_coordinates',
                        lambda *args, **kwargs: (True, species.geom))
    reac_family.carry_out_reaction(reaction, 0, '')

    monkeypatch.setitem(sys.modules, 'fairchem.core', SimpleNamespace(
        FAIRChemCalculator=lambda *args, **kwargs: EMT()))
    monkeypatch.setattr('kinbot.fairchem_utils.load_predictor', lambda *args, **kwargs: None)
    calls = []
    class Optimizer:
        def __init__(self, atoms, trajectory, **kwargs):
            self.atoms, self.trajectory = atoms, trajectory

        def run(self, **kwargs):
            self.atoms.get_forces()
            write(self.trajectory, self.atoms)
            calls.append(self.trajectory)
            if len(calls) == fail_step:
                raise RuntimeError('Interrupted after writing a geometry.')
            return True

    monkeypatch.setattr('sella.Sella', Optimizer)
    runpy.run_path('opening.py')
    with Path('opening.pkl').open('rb') as handle:
        data = pickle.load(handle)['data']
    assert len(calls) == fail_step and Path('opening.traj').exists()
    if reverse:
        assert data['status'] == 'error'
        assert data['reason'] == 'Interrupted after writing a geometry.'
        assert 'energy' not in data
    else:
        assert data['status'] == 'normal' and np.isfinite(data['energy'])


def test_force_option_and_unimolecular_behavior_stay_separate(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['bimol_addition_search'] = 'force'
    for reaction in species.reac_obj:
        del reaction.product_search_template
    bimol_scission.initialize_product_searches(species, par, qc)
    assert species.bimol_product_searches == []
    bimol._initialize_pose_searches(species, par)
    assert len(species.bimol_pose_searches) == 2


def test_failed_scission_is_not_relaunched_after_restart(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    for state in species.bimol_product_searches:
        data = json.loads(state['result_file'].read_text())
        data.update(phase='scission_failed', scission_step=-1)
        state['result_file'].write_text(json.dumps(data))
    fresh = pair('C=C', '[OH]')
    enumerate_sites(fresh)
    bimol_scission.initialize_product_searches(fresh, par, qc)
    carry = Mock(side_effect=AssertionError('Failed search was relaunched.'))
    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(fresh, par, qc)
    assert not carry.called


@pytest.mark.parametrize('spectrum', [[], [100.], [-100., 100.], [float('nan'), 100.]])
def test_incomplete_or_unstable_product_is_not_used_for_scission(tmp_path, monkeypatch, spectrum):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    assert bimol_scission.advance_product_searches(species, par, qc)
    for job in {state['job'] for state in species.bimol_product_searches}:
        row = qc.db.get(name=job)
        data = dict(row.data, frequencies=spectrum)
        qc.db.write(row.toatoms(), name=job, data=data)
    carry = Mock(side_effect=AssertionError('An invalid minimum started scission.'))
    monkeypatch.setattr(reac_family, 'carry_out_reaction', carry)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert not carry.called
    for state in species.bimol_product_searches:
        assert json.loads(state['result_file'].read_text())['phase'] == 'product_failed'
        assert (state['result_file'].parent / 'optimized.xyz').exists()


def test_product_summary_reports_duplicates_and_failures_without_false_failed_searches(tmp_path, monkeypatch):
    from kinbot import postprocess
    from kinbot.species_routing import routing_key
    species, par, qc = setup_search(tmp_path, monkeypatch)
    for state in species.bimol_product_searches:
        data = json.loads(state['result_file'].read_text())
        data['phase'] = 'duplicate_minimum' if state['reaction'].addition_face else 'scission_failed'
        state['result_file'].write_text(json.dumps(data))
    postprocess.create_summary_file(species, qc, par)
    summary = Path(f'summary_{routing_key(species)}.out').read_text()
    assert 'duplicate_minimum: 1' in summary
    assert 'scission_failed: 1' in summary
    assert not any(line.startswith('FAILED') for line in summary.splitlines())

def test_product_minimum_uses_request_threshold_and_checks_explicit_convergence(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    state = species.bimol_product_searches[0]
    frequencies = [-65.] + [100.] * (3 * species.natom - 7)
    atoms = Atoms(species.atom, positions=state['point'].geom)
    data = dict(status='normal', energy=-100., zpe=.01, frequencies=frequencies)
    qc.db.write(atoms, name=state['job'], data=data)
    with pytest.raises(ValueError, match='frequencies'):
        bimol_scission._minimum(state, species, qc)
    assert bimol_scission._minimum(state, species, qc, imagfreq_threshold=75.).freq == frequencies
    qc.db.write(atoms, name=state['job'], data=dict(data, converged=False))
    with pytest.raises(ValueError, match='did not converge'):
        bimol_scission._minimum(state, species, qc, imagfreq_threshold=75.)


def test_product_stereo_requires_only_the_configurations_assigned_in_the_seed():
    from kinbot.stereo_identity import endpoint_configuration_allowed
    from tests.test_bimol_addition import point
    chiral = point('F[C@](Cl)(Br)I', 1)
    flat = chiral.geom.copy()
    flat[:, 2] = 0.
    # Hold the bond graph fixed. A planar seed may relax to either hand,
    # whereas a specified hand cannot be lost or inverted during preparation.
    mirror = chiral.geom * [-1., 1., 1.]
    options = dict(definite_only=True, require_assigned=True)
    reference = copy.copy(chiral)
    reference.geom = flat
    for xyz in (chiral.geom, mirror):
        assert endpoint_configuration_allowed(reference, flat, xyz, **options)
    assert not endpoint_configuration_allowed(chiral, chiral.geom, flat, **options)
    assert not endpoint_configuration_allowed(chiral, chiral.geom, mirror, **options)
