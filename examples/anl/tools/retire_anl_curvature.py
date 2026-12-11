"""One-time migration of a running pre-removal ANL geometry worker.

This explicitly authorized utility waits for a verified converged snapshot,
retires only the duplicate curvature phase, retains all existing files, and
hands the graph back to the ordinary dispatcher. It performs no native QC.
"""
import argparse
from copy import deepcopy
import fcntl
import json
from pathlib import Path
import shutil
import time

import numpy as np
from ase.io import read
from ase.units import Hartree
from kinbot.execution import atomic_json, file_sha256
from kinbot.anl.native_minimum import matching_harmonics

QUEUE = '.native_minimum_handoff'


def candidate(directory, task):
    """Verify the legacy optimizer's snapshot written only after convergence."""
    from kinbot.anl.optimization_progress import physical_checkpoint
    point = read(directory/'minimum_candidate_0.xyz')
    record = json.loads((directory/'task.json').read_text())
    if record['task'] != task or point.get_chemical_symbols() != record['molecule']['symbols']:
        raise ValueError('Converged candidate task or atom identity differs.')
    options = task['optimizer']
    if task['kind'] != 'ase_optimize' or options.get('order', 0) or options.get('constraints'):
        raise ValueError('Legacy handoff requires an unconstrained minimum optimization.')
    rows = [s.split() for s in (directory/'minimum_candidate_0_optimization.log').read_text().splitlines()
            if s.startswith(('Sella ', 'BFGS:'))]
    if not rows:
        raise ValueError('Converged candidate has no optimizer log.')
    row = rows[-1]
    index = int(row[-1]) if row[0] == 'Sella' and len(row) == 9 else -1
    last = physical_checkpoint(read(directory/'minimum_candidate_0_optimization.traj', index=index),
                               point.get_chemical_symbols())
    energy = point.get_potential_energy()
    forces = point.get_forces()
    fmax = float(np.linalg.norm(forces, axis=1).max())
    threshold = options.get('fmax', .03)
    if (not np.isfinite(point.positions).all() or not np.isfinite(energy)
            or not np.isfinite(forces).all() or fmax > threshold
            or float(row[4]) > threshold + 5.1e-5
            or not np.allclose(last.positions, point.positions, atol=5.1e-9, rtol=0)
            or not np.allclose(last.get_forces(), forces, atol=5.1e-9, rtol=0)
            or abs(last.get_potential_energy()-energy) > 1.e-9
            or abs(float(row[3])-energy) > 2.e-6):
        raise ValueError('Candidate is not the recorded force-converged optimizer point.')
    names = ['task.json', 'geometry.xyz', 'minimum_candidate_0.xyz',
             'minimum_candidate_0_optimization.log', 'minimum_candidate_0_optimization.traj']
    return point, dict(energy_ev=float(energy), fmax_ev_angstrom=fmax,
                      artifacts={n: file_sha256(directory/n) for n in names})


def verify_handoff(directory, task, entry, execution):
    """Recheck the preserved candidate whenever its geometry is consumed."""
    proof = execution['details']['native_minimum_handoff']
    point, actual = candidate(directory, task)
    if (actual != proof['candidate'] or str(entry.get('job_id')) != proof['source_job_id']
            or not np.array_equal(read(directory/'final.xyz').positions, point.positions)):
        raise ValueError('Native minimum handoff provenance changed.')


def arm(graph, ident):
    """Publish a generation-bound request; only the graph owner applies it."""
    from kinbot.anl import dispatch
    graph, spec, state = dispatch._load(graph)
    task = next(t for t in spec['tasks'] if t['id'] == ident)
    native = matching_harmonics(spec).get(ident)
    entry = state['tasks'][ident]
    path = graph/QUEUE/(ident+'.json')
    if path.exists():
        previous = json.loads(path.read_text())
        if previous['expected_task_sha256'] != entry.get('task_sha256'):
            raise ValueError('A different geometry generation already has a handoff request.')
        return previous
    if (not native or entry['status'] != 'submitted' or not entry.get('job_id')
            or not task.get('optimizer', {}).get('minimum_recovery', {}).get('attempts', 2)):
        raise ValueError('Handoff needs a running legacy geometry and a matching native Hessian.')
    dispatch._verify_stage_files(graph, task, entry)
    record = dict(schema=1, id=ident, task=ident, status='pending', phase='waiting_for_convergence',
                  expected_task_sha256=entry['task_sha256'], source_job_id=str(entry['job_id']),
                  harmonic=native, cancel_running=True, pending_only=False, kind='native_minimum',
                  reason='Remove redundant force-difference Hessian; preserve converged geometry and use native frequencies.')
    atomic_json(path, record)
    return record


def process_handoff(graph):
    """Called under drive.lock; stop only a verified post-convergence phase."""
    from kinbot.anl import dispatch, live_control
    graph = Path(graph)
    for path in sorted((graph/QUEUE).glob('*.json')):
        request = json.loads(path.read_text())
        if request['status'] in ('applied', 'retained', 'rejected'):
            continue
        _, spec, state = dispatch._load(graph)
        ident = request['task']
        task = next(t for t in spec['tasks'] if t['id'] == ident)
        entry = state['tasks'][ident]
        directory = graph/'tasks'/ident
        if (entry.get('task_sha256') != request['expected_task_sha256']
                or str(entry.get('job_id')) != request['source_job_id']):
            raise ValueError('Legacy handoff generation changed; no job was stopped.')
        dispatch._verify_stage_files(graph, task, entry)
        outcome = directory/'execution.json'
        if outcome.exists() and json.loads(outcome.read_text()).get('status') == 'executed':
            request.update(status='retained', phase='worker_finished')
            atomic_json(path, request)
            continue
        # No change to the live task contract. This adds an assembly gate only;
        # native frequencies and all electronic jobs remain geometry siblings.
        pairs = matching_harmonics(spec)
        if pairs.get(ident) != request['harmonic']:
            raise ValueError('Matching native Hessian changed after the request.')
        mapping = spec.get('intent', {}).get('native_minimum_validation', {})
        if mapping.get(ident) != request['harmonic']:
            updated = deepcopy(spec)
            updated.setdefault('intent', {}).setdefault('native_minimum_validation', {})[ident] = request['harmonic']
            live_control.commit(graph, updated, state, set(), {})
            _, spec, state = dispatch._load(graph)
            entry = state['tasks'][ident]
        names = ['minimum_candidate_0.xyz', 'minimum_candidate_0_optimization.log',
                 'minimum_candidate_0_optimization.traj']
        if not all((directory/n).is_file() for n in names):
            continue
        # Snapshot writing can overlap one owner poll. It is safe to wait for
        # complete, internally consistent files; no scheduler mutation yet.
        try:
            point, proof = candidate(directory, task)
        except (OSError, ValueError, EOFError, IndexError):
            continue
        if request.get('candidate') and request['candidate'] != proof:
            raise ValueError('Converged snapshot changed during handoff.')
        request.update(candidate=proof, phase='retiring_duplicate_curvature')
        atomic_json(path, request)
        if not live_control.stop_attempt(directory, entry['job_id'], path, request, allow_completed=True):
            continue
        if dispatch._job_active(str(entry['job_id'])):
            continue
        # Recheck after the allocation is terminal and cannot change files.
        point, proof_after = candidate(directory, task)
        if proof != proof_after:
            raise ValueError('Converged snapshot changed before allocation termination.')
        if outcome.exists():
            previous = json.loads(outcome.read_text())
            if previous.get('status') == 'executed':
                request.update(status='retained', phase='worker_finished')
                atomic_json(path, request)
                continue
            saved = directory/'execution.before_native_handoff.json'
            if saved.exists() and saved.read_bytes() != outcome.read_bytes():
                raise ValueError('Previous execution archive already differs.')
            if not saved.exists():
                shutil.copy2(outcome, saved)
        shutil.copy2(directory/'minimum_candidate_0.xyz', directory/'final.xyz')
        # Retain every complete native force step. Interrupted probe files also
        # stay in place; they are never parsed as successful electronic data.
        generated = list(names)
        for inp in sorted(directory.glob(ident+'_step_*.inp')):
            files = [inp.with_suffix(s) for s in ('.inp', '.out', '.log', '.xyz')]
            if all(p.is_file() for p in files):
                generated.extend(p.name for p in files)
        artifacts = set(generated) | {'task.json', 'geometry.xyz', 'final.xyz', 'optimization.log'}
        digest = dispatch._geometry_hash(read(directory/'final.xyz'))
        execution = dict(schema=1, task_id=ident, slurm_job_id=str(entry['job_id']),
                         status='executed', geometry_sha256=entry['geometry_sha256'],
                         details=dict(optimizer=task['profile']['optimizer'], order=0,
                             energy_ev=proof['energy_ev'], energy_hartree=proof['energy_ev']/Hartree,
                             final_geometry_sha256=digest, generated_files=generated,
                             native_minimum_handoff=dict(candidate=proof, source_job_id=str(entry['job_id']),
                                 frequency_task=request['harmonic'], curvature_status='removed',
                                 native_frequency_status='required_before_assembly')),
                         artifacts={n: file_sha256(directory/n) for n in sorted(artifacts)})
        verify_handoff(directory, task, entry, execution)
        dispatch._verify_execution(graph, task, entry, execution)
        atomic_json(outcome, execution)
        entry.update(status='complete', execution='executed', final_geometry_sha256=digest)
        atomic_json(graph/'state.json', state)
        request.update(status='applied', phase='geometry_reused', final_geometry_sha256=digest)
        atomic_json(path, request)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('graph', type=Path)
    parser.add_argument('task')
    parser.add_argument('--drive', action='store_true')
    args = parser.parse_args()
    graph = args.graph.resolve(strict=True)
    print(json.dumps(arm(graph, args.task), indent=2), flush=True)
    if not args.drive:
        return
    from kinbot.anl import dispatch, live_control
    with (graph/'drive.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        while True:
            live_control.process(graph)
            process_handoff(graph)
            request = json.loads((graph/QUEUE/(args.task+'.json')).read_text())
            if request['status'] in ('applied', 'retained'):
                print(json.dumps(request), flush=True)
                break
            dispatch.advance(graph, submit=True)
            print('Waiting for the existing optimizer to converge; native jobs retained.', flush=True)
            time.sleep(20)
    dispatch.drive_run(graph)


if __name__ == '__main__':
    main()
