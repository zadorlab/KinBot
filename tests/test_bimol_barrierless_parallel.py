"""Exercise the scheduler handoff, chemical grouping and saved orientations."""
import json
import runpy
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.morse import MorsePotential
from ase.db import connect

from kinbot import bimol, bimol_association as barrierless
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from tests.test_bimol_association import pair


def test_parallel_orientations_share_one_capture_and_restart(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50,
        l0_profile=dict(calculator='fairchem', model_path='uma-s-1p1'),
        l1_profile=dict(calculator='fairchem', model_path='uma-m-1p1'))))
    par = Parameters('input.json', show_warnings=False).par
    par.update(bimol=1, bimol_families=['barrierless'], bimol_barrierless_kwargs=dict(max_poses=2))
    qc = QuantumChemistry(par)
    species = pair()  # Two distinct approaches of H to CH3, both yielding methane.
    species.reac_obj = []
    clocks = {level: threading.Barrier(2, timeout=15) for level in ('l0', 'l1')}
    second_finished = {level: threading.Event() for level in clocks}
    calls = []
    product = np.array([[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) * .63

    def minimum(atoms, calc, directory, options):
        pose_name = directory.name
        final = atoms.copy()
        if len(atoms) == 5:
            final.positions = product
        if pose_name.startswith('p'):
            level = directory.parent.name
            calls.append((level, pose_name))
            if pose_name in ('p0000', 'p0001'):
                clocks[level].wait()
                if pose_name == 'p0001':
                    second_finished[level].set()
                else:
                    assert second_finished[level].wait(timeout=15)
        energy = -2. if pose_name == 'p0001' else -1.
        return final, dict(converged=True, geometry=final.positions.tolist(), energy_eV=energy,
            identity=bimol._endpoint_configuration(final), association_path_usable=True,
            maximum_force_eV_A=.0001, maximum_atomic_step_A=.02)

    def calculator(*args, compile_model):
        assert compile_model is False
        return MorsePotential()

    monkeypatch.setattr(barrierless, 'minimize', minimum)
    monkeypatch.setattr(bimol, 'create_calculator', calculator)
    accepted = []
    def accept(species, candidate, report, *args, **kwargs):
        accepted.append((candidate, report))
        return dict(product=candidate)
    monkeypatch.setattr(barrierless, 'prepare_product', accept)
    monkeypatch.setattr(barrierless, 'skip_covered_reactions', lambda _: None)
    futures = {}

    duplicates = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        def submit(job, *args):
            assert job not in futures
            futures[job] = pool.submit(runpy.run_path, job + '.py')
            if job.endswith('l0/p0000/barrierless_pose'):
                duplicates.append(pool.submit(runpy.run_path, job + '.py'))

        def status(job):
            if job not in futures:
                return 0
            if not futures[job].done():
                return 'running'
            futures[job].result()
            return json.loads(Path(job + '_result.json').read_text())['status']

        for level in clocks:
            backend = qc.for_level(level)
            monkeypatch.setattr(backend, 'submit_qc', submit)
            monkeypatch.setattr(backend, 'check_qc', status)
        barrierless.prepare(species, par, qc)
        for duplicate in duplicates:
            duplicate.result()
        assert len(duplicates) == 1
        assert sorted(calls) == [(level, pose) for level in clocks for pose in ('p0000', 'p0001')]
        assert len(accepted) == 1
        candidate, report = accepted[0]
        assert candidate['pose'] == 1
        assert [r['pose'] for r in report['poses']] == [0, 1]
        assert len(report['minima']) == len(report['approach_checks']) == 1
        check, = report['approach_checks']
        assert check['farther_result']['identity']['id'] == candidate['identity']['id']
        assert sum('barrierless_farther' in job for job in futures) == 1
        before = set(futures)
        barrierless.prepare(species, par, qc)
        assert set(futures) == before
        par['bimol_barrierless_kwargs']['max_poses'] = 3
        barrierless.prepare(species, par, qc)
        assert sum(p == 'p0002' for _, p in calls) == 2
        assert sum(p == 'p0000' for _, p in calls) == 2
        assert len(species.bimol_associations) == 1


def test_file_calculators_keep_distinct_workspaces(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species = pair()
    for calculator in ('qchem', 'orca', 'gaussian'):
        Path('input.json').write_text(json.dumps(dict(barrier_threshold=10, qc={
            'qchem': 'qchem', 'orca': 'orca', 'gaussian': 'gauss'}[calculator])))
        qc = QuantumChemistry(Parameters('input.json', show_warnings=False).par)
        kw = [qc._barrierless_calculator_kwargs(str(tmp_path / run / f'p{i:04d}/barrierless_pose'), species)
              for run in ('a','b') for i in range(2)]
        if calculator == 'qchem':
            assert len({Path(k['label']).name for k in kw}) == 4
        elif calculator == 'orca':
            assert len({k['directory'] for k in kw}) == 4
        else:
            assert len({str(Path(k['label']).parent / k['chk']) for k in kw}) == 4


def test_interrupted_serial_pose_runs_again_without_overwriting_trajectory(tmp_path):
    species = pair()
    level = tmp_path/'association/l0'
    pose = level/'p0000'
    pose.mkdir(parents=True)
    old_trajectory = pose/'opt.traj'
    old_trajectory.write_bytes(b'partial trajectory')
    prepared = dict(conformers_a=[species.fragA.geom.tolist()],
                    conformers_b=[species.fragB.geom.tolist()])
    jobs = []

    def submit(species, job, payload):
        jobs.append((job, payload))
        if job.endswith('p0000/barrierless_pose'):
            return  # Simulate a worker that exits before publishing a result.
        atoms = barrierless._pose(species, prepared['conformers_a'], prepared['conformers_b'],
                                  payload['seed'], payload['overrides']['distance'])
        result = dict(converged=True, geometry=atoms.positions.tolist(), energy_eV=-1.,
                      association_path_usable=True)
        Path(job).parent.mkdir(parents=True)
        Path(job + '_result.json').write_text(json.dumps(dict(status='normal', result=result)))

    backend = SimpleNamespace(qc_barrierless_orientation=submit,
                              check_qc=lambda job: 'normal' if Path(job + '_result.json').exists() else 'error')
    report = barrierless.run_search(species, prepared['conformers_a'], prepared['conformers_b'],
                                    None, level, dict(max_poses=2), prepared=prepared, backend=backend)
    assert len(jobs) == 2
    assert jobs[0][1]['directory'] == str(pose/'parallel')
    assert jobs[0][1]['seed'] == report['poses'][0]['seed']
    assert old_trajectory.read_bytes() == b'partial trajectory'
    assert [row['kind'] for row in report['poses']] == ['failed', 'encounter']


def test_concurrent_controller_stops_before_submitting_jobs(tmp_path, monkeypatch):
    import fcntl
    monkeypatch.chdir(tmp_path)
    directory = Path('bimol/barrierless')
    directory.mkdir(parents=True)
    with (directory/'controller.lock').open('a') as first:
        fcntl.flock(first, fcntl.LOCK_EX)
        with pytest.raises(RuntimeError, match='already running'):
            barrierless.prepare(pair(), dict(bimol=1, bimol_families=['barrierless']), None)


def test_missing_worker_json_uses_saved_database_result(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    db = connect('kinbot.db')
    job = 'bimol/barrierless/l0/p0000/barrierless_pose'
    db.write(Atoms('H'), name=job, data=dict(status='normal', result=dict(energy_eV=-7.)))
    backend = SimpleNamespace(check_qc=lambda _: 'normal', db=db)
    assert barrierless._wait_worker(backend, job)['result']['energy_eV'] == -7.


@pytest.mark.parametrize('compile_model', [False, True])
def test_fragment_predictors_follow_global_compile_setting(tmp_path, monkeypatch, compile_model):
    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=50, fc_compile=compile_model,
        l0_profile=dict(calculator='fairchem', model_path='uma-s-1p1'))))
    par = Parameters('input.json', show_warnings=False).par
    par['bimol'] = 1
    backend = QuantumChemistry(par).for_level('l0')
    used = []
    created = []

    def load(*args, **kwargs):
        assert kwargs['compile_model'] is compile_model
        created.append(object())
        return created[-1]

    def fragment(symbols, conformers, charge, spin, calculator, *args):
        used.append(calculator)
        return conformers

    monkeypatch.setattr(bimol, 'create_calculator', load)
    monkeypatch.setattr(barrierless, '_optimized_fragments', fragment)
    monkeypatch.setattr(backend, 'check_qc', lambda job: 0)
    monkeypatch.setattr(backend, 'submit_qc', lambda job, *args: runpy.run_path(job+'.py'))
    job = backend.qc_barrierless_fragments(pair())
    assert json.loads(Path(job+'_result.json').read_text())['status'] == 'normal'
    assert len(used) == 2
    assert used == (created if compile_model else [created[0], created[0]])
    assert len(created) == (2 if compile_model else 1)
