"""Native frequency validation replaces the removed ANL duplicate Hessian."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import read, write
from kinbot.anl import dispatch, native_minimum as nm
from kinbot.execution import atomic_json, file_sha256
from tests.anl_fixture import dispatch_spec
from examples.anl.tools import retire_anl_curvature as upgrade


class Stationary(Calculator):
    implemented_properties = ['energy', 'forces']
    calls = 0
    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.calls += 1
        self.results = dict(energy=-1., forces=np.zeros((len(atoms), 3)))


def test_removed_curvature_cannot_run_even_with_legacy_controls(tmp_path, monkeypatch):
    import kinbot.minimum_recovery as recovery
    assert not hasattr(recovery, 'projected_force_modes')
    assert not hasattr(recovery, 'optimize_anl_minimum')
    atoms = Atoms('HH', positions=[[0, 0, 0], [0, 0, .75]])
    write(tmp_path/'geometry.xyz', atoms)
    calc = Stationary()
    monkeypatch.setattr('kinbot.ase_modules.calculators.factory.build_calculator', lambda *a, **k: calc)
    record = dict(molecule=dict(symbols=['H', 'H'], charge=0, multiplicity=1), task=dict(
        id='opt', profile=dict(calculator='gaussian', method='HF', basis='sto-3g', command='g16', optimizer='sella'),
        resources=dict(cores=1, memory_mb=2000),
        optimizer=dict(fmax=1.e-5, steps=10, minimum_recovery=dict(attempts=2))))
    result = dispatch._run_ase_optimize(tmp_path, record)
    assert calc.calls == 1
    assert (tmp_path/'final.xyz').exists()
    assert not list(tmp_path.glob('minimum_curvature*'))
    assert result['energy_ev'] == -1.


@pytest.fixture
def graph(tmp_path):
    spec = dispatch_spec()
    spec['tasks'] = [t for t in spec['tasks'] if t['id'] in ('l3_geometry', 'harmonic', 'f12_tz')]
    task = spec['tasks'][0]
    task['geometry_from'] = 'initial'
    task['optimizer'] = dict(fmax=1.e-4, steps=100, minimum_recovery=dict(attempts=2))
    g = dispatch.prepare(spec, tmp_path/'graph')
    _, spec, state = dispatch._load(g)
    entry = state['tasks']['l3_geometry']
    entry.update(status='submitted', job_id='123')
    atomic_json(g/'state.json', state)
    return g


def make_candidate(g, force=0.):
    d = g/'tasks/l3_geometry'
    atoms = read(d/'geometry.xyz')
    atoms.calc = SinglePointCalculator(atoms, energy=-10., forces=np.full((len(atoms), 3), force))
    write(d/'minimum_candidate_0.xyz', atoms)
    write(d/'minimum_candidate_0_optimization.traj', atoms)
    text = 'BFGS: 0 01:02:03 -10.000000 0.0000\n'
    (d/'minimum_candidate_0_optimization.log').write_text(text)
    (d/'optimization.log').write_text(text)
    for ext in ('.inp', '.out', '.log', '.xyz'):
        (d/('l3_geometry_step_0001'+ext)).write_text('retained native fixture\n')
    return d


def test_handoff_waits_for_actual_convergence_and_preserves_generation(graph, monkeypatch):
    calls=[]
    monkeypatch.setattr('kinbot.anl.live_control.stop_attempt', lambda *a, **k: calls.append(a) or True)
    upgrade.arm(graph, 'l3_geometry')
    upgrade.process_handoff(graph)
    assert calls == []
    _, spec, state = dispatch._load(graph)
    assert state['tasks']['l3_geometry']['job_id'] == '123'
    assert spec['intent']['native_minimum_validation'] == {'l3_geometry': 'harmonic'}
    assert dispatch._task_dependencies(spec['tasks'][1], state) == {'l3_geometry'}
    assert dispatch._task_dependencies(spec['tasks'][2], state) == {'l3_geometry'}
    make_candidate(graph, .01)
    upgrade.process_handoff(graph)
    assert calls == []


def test_handoff_reuses_native_point_and_repeated_invocation_is_inert(graph, monkeypatch):
    calls=[]
    monkeypatch.setattr('kinbot.anl.live_control.stop_attempt', lambda *a, **k: calls.append(a) or True)
    monkeypatch.setattr(dispatch, '_job_active', lambda job: False)
    d=make_candidate(graph)
    hashes={p.name:file_sha256(p) for p in d.iterdir() if p.is_file()}
    upgrade.arm(graph, 'l3_geometry')
    upgrade.process_handoff(graph)
    _, spec, state = dispatch._load(graph)
    entry=state['tasks']['l3_geometry']
    assert entry['status'] == 'complete'
    result=json.loads((d/'execution.json').read_text())
    assert result['details']['energy_ev'] == -10.
    assert result['details']['native_minimum_handoff']['curvature_status'] == 'removed'
    dispatch._verify_stage_files(graph, spec['tasks'][0], entry)
    dispatch._verify_execution(graph, spec['tasks'][0], entry, result)
    assert all(file_sha256(d/n)==h for n,h in hashes.items())
    upgrade.process_handoff(graph)
    assert upgrade.arm(graph, 'l3_geometry')['status']=='applied'
    assert len(calls)==1
    # Native frequencies and electronic single points stage from the same point.
    for task in spec['tasks'][1:]:
        dispatch._stage_task(graph,spec,state,task)
        assert state['tasks'][task['id']]['geometry_sha256']==entry['final_geometry_sha256']


def test_waits_for_scheduler_terminal_state(graph, monkeypatch):
    make_candidate(graph)
    upgrade.arm(graph,'l3_geometry')
    monkeypatch.setattr('kinbot.anl.live_control.stop_attempt',lambda *a,**k:False)
    upgrade.process_handoff(graph)
    assert not (graph/'tasks/l3_geometry/final.xyz').exists()
    assert dispatch._load(graph)[2]['tasks']['l3_geometry']['status']=='submitted'


def test_changed_generation_never_stops_replacement(graph, monkeypatch):
    upgrade.arm(graph,'l3_geometry')
    _,spec,state=dispatch._load(graph)
    state['tasks']['l3_geometry']['job_id']='456'
    atomic_json(graph/'state.json',state)
    with pytest.raises(ValueError,match='generation changed'):
        upgrade.process_handoff(graph)


def test_running_sibling_is_preserved_byte_for_byte(graph, monkeypatch):
    _,spec,state=dispatch._load(graph)
    # A separate independent live job is unaffected by the geometry handoff.
    extra=deepcopy(spec['tasks'][2]);extra['id']='independent';extra['geometry_from']='initial'
    spec['tasks'].append(extra)
    atomic_json(graph/'workflow.json',spec);state['spec_sha256']=file_sha256(graph/'workflow.json')
    dispatch._stage_task(graph,spec,state,extra)
    state['tasks']['independent'].update(status='submitted',job_id='777')
    atomic_json(graph/'state.json',state)
    before={p.name:p.read_bytes() for p in (graph/'tasks/independent').iterdir()}
    make_candidate(graph);upgrade.arm(graph,'l3_geometry')
    monkeypatch.setattr('kinbot.anl.live_control.stop_attempt',lambda d,job,*a,**k: job=='123')
    monkeypatch.setattr(dispatch,'_job_active',lambda job:False)
    upgrade.process_handoff(graph)
    assert dispatch._load(graph)[2]['tasks']['independent']['job_id']=='777'
    assert {p.name:p.read_bytes() for p in (graph/'tasks/independent').iterdir()}==before


def test_native_frequency_gate_blocks_missing_rejected_or_mismatched_result(graph,monkeypatch):
    _,spec,state=dispatch._load(graph)
    spec['intent']={'native_minimum_validation':{'l3_geometry':'harmonic'}}
    state['tasks']['l3_geometry']['final_geometry_sha256']='a'*64
    atomic_json(graph/'workflow.json',spec);state['spec_sha256']=file_sha256(graph/'workflow.json')
    atomic_json(graph/'state.json',state)
    with pytest.raises(ValueError,match='not complete'):
        nm.require_validated(graph,spec)
    value=dict(stationary_point='minimum',imaginary_wavenumbers_cm_inverse=[],review_required=False)
    execution=dict(geometry_sha256='a'*64)
    monkeypatch.setattr('kinbot.anl.workflow._verified_task_result',lambda *a:(graph,spec,spec['tasks'][1],execution,None,value))
    nm.require_validated(graph,spec)
    value['imaginary_wavenumbers_cm_inverse']=[-25.]
    with pytest.raises(ValueError,match='not accepted'):nm.require_validated(graph,spec)
    value['imaginary_wavenumbers_cm_inverse']=[]
    execution['geometry_sha256']='b'*64
    with pytest.raises(ValueError,match='not accepted'):nm.require_validated(graph,spec)


def test_dispatch_submits_frequency_and_single_point_in_same_pass(graph,monkeypatch):
    from types import SimpleNamespace
    make_candidate(graph);upgrade.arm(graph,'l3_geometry')
    monkeypatch.setattr('kinbot.anl.live_control.stop_attempt',lambda *a,**k:True)
    monkeypatch.setattr(dispatch,'_job_active',lambda job:False)
    upgrade.process_handoff(graph)
    submitted=[]
    def submit(*a,**k):
        submitted.append(k['cwd'].name)
        k['before_submit']()
        return SimpleNamespace(returncode=0,stdout=str(200+len(submitted)),stderr='')
    monkeypatch.setattr('kinbot.run_policy.submit',submit)
    state=dispatch.advance(graph,submit=True)
    assert submitted==['harmonic','f12_tz']
    assert state['tasks']['harmonic']['status']=='submitted'
    assert state['tasks']['f12_tz']['status']=='submitted'


def test_partial_candidate_snapshot_does_not_stop_optimizer(graph,monkeypatch):
    upgrade.arm(graph,'l3_geometry');make_candidate(graph)
    (graph/'tasks/l3_geometry/minimum_candidate_0.xyz').write_text('5\npartial')
    stopped=[]
    monkeypatch.setattr('kinbot.anl.live_control.stop_attempt',lambda *a,**k:stopped.append(1))
    upgrade.process_handoff(graph)
    assert stopped==[]


def test_obsolete_controls_do_not_force_protocol_reoptimization():
    from kinbot.anl.protocol import _meaning
    old=dispatch_spec()['tasks'][1]
    old['optimizer']['minimum_recovery']={'attempts':2}
    new=deepcopy(old);new['optimizer'].pop('minimum_recovery')
    assert _meaning(old)==_meaning(new)
