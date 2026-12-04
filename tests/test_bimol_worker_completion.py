"""Interrupted bimolecular workers must finish as failures without new jobs."""
import json
import pickle
import subprocess
from pathlib import Path
from types import MethodType, SimpleNamespace as NS
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.db import connect

from kinbot import bimol, reac_family
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from tests.test_bimol_addition import enumerate_sites, pair


SEARCH = bimol.search_job('ethyl_pair', sequential=True)
WORKERS = [SEARCH, bimol.search_job('ethyl_pair'),
           bimol.validation_job('bimol/unique_candidates/candidate_1'),
           'product_spin/ethylidene_m1', 'pi_scission_0123456789abcdef0123',
           '12345_pi_adduct_0123456789abcdef0123']


def stopped_worker(tmp_path, monkeypatch, job=SEARCH, queue='slurm', bimolecular=True):
    monkeypatch.chdir(tmp_path)
    qc = QuantumChemistry.__new__(QuantumChemistry)
    qc.qc, qc.queuing, qc.theory_level = 'gauss', queue, None
    qc.par = {'bimol': bimolecular}
    qc.db = connect('kinbot.db')
    qc.job_ids = {job: '123'}
    qc.qc_bimol_search = Mock()
    process = Mock()
    process.communicate.return_value = (b'JOBID NAME\n', b'')
    monkeypatch.setattr('kinbot.qc.subprocess.Popen', Mock(return_value=process))
    monkeypatch.setattr('kinbot.qc.subprocess.check_output', Mock(return_value=''))
    clock = [0.]
    monkeypatch.setattr('kinbot.qc.time.monotonic', lambda: clock[0])
    return qc, clock


@pytest.mark.parametrize('queue', ['slurm', 'pbs'])
def test_interrupted_pose_search_does_not_restart(tmp_path, monkeypatch, caplog, queue):
    qc, clock = stopped_worker(tmp_path, monkeypatch, queue=queue)
    partial = Path(SEARCH).parent / 'search.json'
    partial.parent.mkdir(parents=True)
    partial.write_text('{"observations": [], "attempts": [{"pose": 0}]}\n')
    saved = partial.read_bytes()
    state = dict(reaction=NS(instance_name='ethyl_pair'), done=False,
                 active=None, attempt=0, cursor=None)
    species = NS(bimol_pose_searches=[state])
    assert bimol.advance_pose_searches(species, {}, qc)
    clock[0] = 59.
    assert bimol.advance_pose_searches(species, {}, qc)
    clock[0] = 61.
    assert not bimol.advance_pose_searches(species, {}, qc)
    assert state['done']
    clock[0] = 3600.
    assert not bimol.advance_pose_searches(species, {}, qc)
    qc.qc_bimol_search.assert_not_called()
    assert partial.read_bytes() == saved
    assert 'this run will not submit the job again' in caplog.text


@pytest.mark.parametrize('job', WORKERS)
def test_missing_bimol_result_stays_failed_after_grace(tmp_path, monkeypatch, job):
    qc, clock = stopped_worker(tmp_path, monkeypatch, job)
    assert qc.check_qc(job) == 'running'
    clock[0] = 61.
    assert qc.check_qc(job) == 'error'
    clock[0] = 3600.
    assert qc.check_qc(job) == 'error'
    assert list(qc.db.select()) == []


@pytest.mark.parametrize('arrival', [59., 61.])
def test_complete_result_wins_over_missing_result_deadline(tmp_path, monkeypatch, arrival):
    qc, clock = stopped_worker(tmp_path, monkeypatch)
    assert qc.check_qc(SEARCH) == 'running'
    Path(SEARCH).parent.mkdir(parents=True)
    atoms = Atoms('C2H5')
    with open(SEARCH + '.pkl', 'wb') as handle:
        pickle.dump(dict(sym=atoms.symbols, pos=atoms.positions,
                         name=SEARCH, data={'status': 'normal'}), handle)
    Path(SEARCH + '.done').write_text('done\n')
    clock[0] = arrival
    assert qc.check_qc(SEARCH) == 'normal'
    assert qc.db.get(name=SEARCH).data['status'] == 'normal'


@pytest.mark.parametrize('queue', ['pbs', 'slurm'])
def test_scheduler_outage_does_not_expire_submitted_worker(tmp_path, monkeypatch, queue):
    qc, clock = stopped_worker(tmp_path, monkeypatch, queue=queue)
    listing = Mock(return_value='')
    monkeypatch.setattr('kinbot.qc.subprocess.check_output', listing)
    assert qc.check_qc(SEARCH) == 'running'

    clock[0] = 61.
    listing.side_effect = subprocess.CalledProcessError(1, 'scheduler')
    assert qc.check_qc(SEARCH) == 'running'
    clock[0] = 180.
    assert qc.check_qc(SEARCH) == 'running'

    # A complete result is usable even before the scheduler responds again.
    Path(SEARCH).parent.mkdir(parents=True)
    qc.db.write(Atoms('C2H5'), name=SEARCH, data={'status': 'normal'})
    Path(SEARCH + '.done').write_text('done\n')
    assert qc.check_qc(SEARCH) == 'normal'


@pytest.mark.parametrize('queue', ['pbs', 'slurm'])
def test_grace_starts_after_scheduler_recovers(tmp_path, monkeypatch, queue):
    qc, clock = stopped_worker(tmp_path, monkeypatch, queue=queue)
    listing = Mock(side_effect=OSError('scheduler unavailable'))
    monkeypatch.setattr('kinbot.qc.subprocess.check_output', listing)
    assert qc.check_qc(SEARCH) == 'running'
    clock[0] = 120.
    listing.side_effect = None
    listing.return_value = ''
    assert qc.check_qc(SEARCH) == 'running'
    clock[0] = 179.
    assert qc.check_qc(SEARCH) == 'running'
    clock[0] = 181.
    assert qc.check_qc(SEARCH) == 'error'


@pytest.mark.parametrize('job,bimolecular', [(SEARCH, False),
    ('pi_scission_0123456789abcdef0123', False),
    ('12345_pi_adduct_0123456789abcdef0123', False),
    ('ethyl_pair_l0_ts_1', True), ('ethyl_well', False), ('hir/ethyl_hir_0_0', True)])
def test_existing_non_bimol_worker_status_is_unchanged(tmp_path, monkeypatch, job, bimolecular):
    qc, clock = stopped_worker(tmp_path, monkeypatch, job, bimolecular=bimolecular)
    assert qc.check_qc(job) == 'running'
    clock[0] = 61.
    assert qc.check_qc(job) == 0


@pytest.mark.parametrize('queue', ['slurm', 'pbs'])
def test_stopped_unimolecular_ts_step_ends_the_search(tmp_path, monkeypatch, queue):
    name = 'hydroxyethyl_radditionmultiplebond_1_2_3'
    qc, clock = stopped_worker(tmp_path, monkeypatch, name, queue, bimolecular=False)
    qc.qc_command = ''
    reaction = NS(instance_name=name, qc=qc)
    # An unavailable scheduler cannot start the 60 s wait for result files.
    with monkeypatch.context() as context:
        context.setattr('kinbot.qc.subprocess.check_output', Mock(side_effect=OSError))
        assert reac_family.carry_out_reaction(reaction, 1, '') == 1
        clock[0] = 90.
        assert reac_family.carry_out_reaction(reaction, 1, '') == 1
    assert reac_family.carry_out_reaction(reaction, 1, '') == 1
    clock[0] = 149.
    assert reac_family.carry_out_reaction(reaction, 1, '') == 1
    clock[0] = 151.
    assert reac_family.carry_out_reaction(reaction, 1, '') == -1


def test_failed_bond_scan_does_not_read_an_earlier_energy(tmp_path, monkeypatch):
    from kinbot.reaction_generator import ReactionGenerator
    from kinbot.reactions.reac_r12_cycloaddition import R12Cycloaddition
    from tests.test_bimol_addition import point

    name = 'oxirane_r12_cycloaddition_1_2_3'
    qc, clock = stopped_worker(tmp_path, monkeypatch, name, bimolecular=False)
    Path('input.json').write_text('{"barrier_threshold":100}')
    par = Parameters('input.json').par
    parent = point('C1CO1', 1)
    rxn = R12Cycloaddition(parent, qc, par, [0, 1, 2], name)
    parent.reac_obj = [rxn]
    parent.reac_inst = [rxn.instance]
    parent.reac_type = [rxn.family_name]
    parent.reac_ts_done = [0]
    parent.reac_step = [1]
    parent.reac_scan_energy = [[-152.]]
    qc.get_qc_energy = Mock(side_effect=AssertionError('Missing scan step has no energy'))
    def advance_clock(_):
        clock[0] += 61.
        assert clock[0] <= 122., 'The failed scan is still being polled'
    monkeypatch.setattr('kinbot.reaction_generator.time.sleep', advance_clock)
    ReactionGenerator(parent, par, qc, 'input.json').generate()
    assert parent.reac_ts_done == [-999]
    assert parent.reac_scan_energy == [[-152.]]
    qc.get_qc_energy.assert_not_called()


def test_unsubmitted_search_can_still_start(tmp_path, monkeypatch):
    qc, clock = stopped_worker(tmp_path, monkeypatch)
    qc.job_ids = {}
    state = dict(reaction=NS(instance_name='ethyl_pair'), done=False,
                 active=None, attempt=0, cursor=None)
    assert bimol.advance_pose_searches(NS(bimol_pose_searches=[state]), {}, qc)
    qc.qc_bimol_search.assert_called_once_with(state['reaction'], attempt=0, start_after=None, sequential=True)


@pytest.mark.parametrize('job,level', [(SEARCH, 'l0'), (WORKERS[2], 'l0'),
                                     (WORKERS[3], 'l1')])
def test_restart_recognizes_the_interrupted_submission(tmp_path, monkeypatch, job, level):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(
        barrier_threshold=50, profiled_theory=1, queuing='slurm')))
    par = Parameters('input.json').par
    par['bimol'] = 1
    original = QuantumChemistry(par)
    original._record(job, level, '123')
    restarted = QuantumChemistry(par)
    assert restarted.for_level(level).job_ids[job] == '123'
    # The queue and result files are absent after the interrupted submission.
    monkeypatch.setattr(QuantumChemistry, '_check_qc', lambda *args: 0)
    monkeypatch.setattr('kinbot.qc.subprocess.check_output', Mock(return_value=''))
    clock = [0.]
    monkeypatch.setattr('kinbot.qc.time.monotonic', lambda: clock[0])
    assert restarted.check_qc(job) == 'running'
    clock[0] = 61.
    assert restarted.check_qc(job) == 'error'


def completed_search_writer(tmp_path, sequential=False):
    species = pair('C=C', '[OH]')
    finder = enumerate_sites(species)
    par = dict(finder.par, bimol_addition_search='auto',
               bimol_search_kwargs={'sequential': sequential})
    database = connect(str(tmp_path / 'kinbot.db'))
    submissions = []

    def completed(job, template, values, submitted_species):
        submissions.append((job, values))
        database.write(Atoms(species.atom, positions=species.geom), name=job,
            data=dict(status='normal', search=dict(candidates=[], exhausted=True, calculation_failed=False)))
        return job

    def status(job):
        rows = list(database.select(name=job))
        return rows[-1].data['status'] if rows else 0

    qc = NS(db=database, par=par, check_qc=status,
        _bimol_template_values=lambda *args: {'search_kwargs': {'sequential': sequential}},
        _write_bimol_job=completed)
    qc.qc_bimol_search = MethodType(QuantumChemistry.qc_bimol_search, qc)
    return species, par, qc, submissions


def test_explicit_retry_policy_reaches_name_and_worker_without_changing_input(tmp_path):
    species, par, qc, submissions = completed_search_writer(tmp_path, sequential=False)
    reaction = species.reac_obj[0]
    qc.qc_bimol_search(reaction, sequential=True)
    job, values = submissions[0]
    assert job == bimol.search_job(reaction.instance_name, sequential=True)
    assert values['search_kwargs']['sequential'] is True
    assert par['bimol_search_kwargs']['sequential'] is False


def test_default_writer_keeps_explicit_exhaustive_input_policy(tmp_path):
    species, par, qc, submissions = completed_search_writer(tmp_path, sequential=False)
    reaction = species.reac_obj[0]
    qc.qc_bimol_search(reaction)
    job, values = submissions[0]
    assert job == bimol.search_job(reaction.instance_name, sequential=False)
    assert values['search_kwargs']['sequential'] is False
    assert par['bimol_search_kwargs']['sequential'] is False


def test_automatic_retry_reads_the_completed_worker_with_exhaustive_input(tmp_path):
    species, par, qc, submissions = completed_search_writer(tmp_path, sequential=False)
    species.bimol_pose_searches = []
    species.reac_obj[0].addition_fallback = True
    bimol.add_pose_search(species, 0)
    assert bimol.advance_pose_searches(species, par, qc)
    assert not bimol.advance_pose_searches(species, par, qc)
    assert len(submissions) == 1
    assert submissions[0][1]['search_kwargs']['sequential'] is True
    assert species.bimol_pose_searches[0]['done']
    assert species.bimol_pose_searches[0]['outcome'] == 'pose budget exhausted'


@pytest.mark.parametrize('sequential', [True, False])
def test_reverse_search_fallback_runs_the_requested_worker(tmp_path, monkeypatch, sequential):
    from kinbot.bimol_scission import advance_addition_fallbacks
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(bimol.time, 'sleep', lambda _: None)
    species, par, qc, submissions = completed_search_writer(tmp_path, sequential=sequential)
    parent = species.reac_obj[0]
    parent.product_search_template = True
    qc.for_level = lambda _: qc
    # Return an L0 saddle for all-poses mode so the actual controller must
    # preserve the parent indices, initialize the product search and wait for L1.
    if not sequential:
        original_write = qc._write_bimol_job

        def write(job, template, values, point):
            original_write(job, template, values, point)
            candidate = dict(directory='one/candidate', geometry=point.geom.tolist(),
                             result=dict(energy=-10.))
            qc.db.write(Atoms(point.atom, positions=point.geom), name=job,
                data=dict(status='normal', search=dict(candidates=[candidate],
                    sampling_complete=True, calculation_failed=False)))
            return job

        qc._write_bimol_job = write

        def validate(reaction, entry):
            qc.db.write(Atoms(species.atom, positions=species.geom),
                name=bimol.validation_job(entry['validation_directory']),
                data=dict(status='normal', validation=dict(valid=True,
                    initial_reactant_connected=False, endpoints=[])))

        qc.qc_bimol_irc = validate
    originals = list(species.reac_obj)
    assert advance_addition_fallbacks(species, par, qc)
    if sequential:
        bimol.advance_pose_searches(species, par, qc)
    job, values = submissions[0]
    assert job == bimol.search_job(parent.instance_name, sequential=sequential)
    assert values['search_kwargs']['sequential'] is sequential
    if not sequential:
        assert values['pose_directory'].endswith('/all_poses')
        assert species.reac_obj[:len(originals)] == originals
        variant = species.reac_obj[-1]
        assert variant.search_parent == parent.instance_name
        assert (variant.prod_done, variant.valid_prod) == (0, [])
        assert advance_addition_fallbacks(species, par, qc)
        assert not getattr(species, 'bimol_associations', [])


@pytest.mark.parametrize('queue', ['slurm', 'pbs'])
@pytest.mark.parametrize('arrives', [True, False])
def test_irc_waits_for_its_product_geometry(tmp_path, monkeypatch, queue, arrives):
    job = 'abstraction_final_l1_abc_IRC_R'
    qc, clock = stopped_worker(tmp_path, monkeypatch, job, queue=queue)
    atoms = Atoms('OH', positions=[[0., 0., 0.], [0., 0., .97]])
    qc.db.write(atoms, name=job, data={'status': 'normal'})
    Path(job + '.log').write_text('done\n')
    product = job + '_prod'
    # An old row can already exist when a new calculation uses the same name.
    qc.db.write(atoms, name=product, data={'status': 'normal'})
    qc._rows_at_submit = {product: 1}
    Path(product + '.log').write_text('done\n')
    assert qc.check_qc(job) == 'running'
    clock[0] = 59.
    assert qc.check_qc(job) == 'running'
    if arrives:
        qc.db.write(atoms, name=product, data={'status': 'normal'})
    clock[0] = 61.
    assert qc.check_qc(job) == ('normal' if arrives else 'error')
