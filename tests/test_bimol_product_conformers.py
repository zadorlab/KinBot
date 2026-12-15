"""Reverse additions start from the L1 minimum selected for each product."""

import copy
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms

from kinbot import bimol_scission, optimize, reac_family
from kinbot.conformers import Conformers
from kinbot.species_routing import conformer_name, routing_name
from tests.test_bimol_scission import setup_search
from tests.test_bimol_cycloaddition import setup_search as cyclo_search


def sampling_setup(tmp_path, monkeypatch, family, sampled_wins):
    if family == 'pi':
        species, par, qc = setup_search(tmp_path, monkeypatch)
    else:
        species, par, qc = cyclo_search(tmp_path, monkeypatch)
    par.update(conformer_search=1, multi_conf_tst=1, optical_population='racemic')
    bimol_scission.initialize_product_searches(species, par, qc)

    def publish(row, target):
        return qc.db.write(row.toatoms(), name=target, data=dict(row.data))

    qc.publish_result = Mock(side_effect=publish)
    created = []

    class ProductConformers:
        def __init__(self, point, parameters, calculator, *, conformers_only):
            assert conformers_only and calculator is qc
            assert parameters['optical_population'] == 'specified'
            assert parameters['multi_conf_tst'] == 0
            assert parameters['multi_conf_tst_temp'] is None
            self.species, self.par = point, parameters
            self.shigh, self.sconf, self.polls = -1, 0, 0
            self.original = point.geom.copy()
            self.job = 'conf/' + point.bimol_product_job + '_0000'
            created.append(self)

        def do_optimization(self):
            self.polls += 1
            if self.polls == 1:
                return
            geometry = self.original.copy()
            geometry[-1] += [0., 0., .15]
            # Different frequencies and ZPE reveal any mixing of the two records.
            qc.db.write(Atoms(self.species.atom, positions=geometry), name=self.job,
                data=dict(status='normal', energy=-101. if sampled_wins else -99., zpe=.025,
                          frequencies=[200.] * (3 * self.species.natom - 6)))
            self.species.geom = geometry
            self.species.confs = SimpleNamespace(
                selected_job=self.job if sampled_wins else self.species.bimol_product_job + '_well')
            self.sconf = 1

    monkeypatch.setattr(optimize, 'Optimize', ProductConformers)
    return species, par, qc, created


@pytest.mark.parametrize('family', ['pi', 'DA'])
@pytest.mark.parametrize('sampled_wins', [False, True])
def test_only_selected_product_conformer_starts_each_reverse_search(
        tmp_path, monkeypatch, family, sampled_wins):
    species, par, qc, sampling = sampling_setup(tmp_path, monkeypatch, family, sampled_wins)
    states = list(species.bimol_product_searches)
    starts = []

    def reverse(reaction, step, command, bimol):
        state = next(s for s in states if s.get('scission') is reaction)
        job = state['job']
        assert job == (f"conf/{state['initial_job']}_0000" if sampled_wins else state['initial_job'])
        row = qc.db.get(name=job)
        np.testing.assert_array_equal(reaction.species.geom, row.positions)
        np.testing.assert_array_equal(reaction.species.freq, row.data.frequencies)
        assert reaction.species.zpe == row.data.zpe
        assert reaction.search_from_product and bimol == 0
        starts.append(state['digest'])
        return -1

    monkeypatch.setattr(reac_family, 'carry_out_reaction', reverse)
    for _ in range(6):
        if not bimol_scission.advance_product_searches(species, par, qc):
            break
    assert len(sampling) == len({s['initial_job'] for s in states})
    expected = {(s['initial_job'], tuple(s['seed']['instance'])) for s in states}
    assert len(starts) == len(expected)
    for s in states:
        if s['digest'] not in starts:
            record = json.loads(s['result_file'].read_text())
            assert record['phase'] == 'duplicate_minimum' and record['represented_by'] in starts
    assert len(species.bimol_product_searches) == len(states)
    assert all(call.args[0] == 'l1' for call in qc.for_level.call_args_list)

    bimol_scission.initialize_product_searches(species, par, qc)
    restored = species.bimol_product_searches
    assert [s['job'] for s in restored] == [s['job'] for s in states]
    assert all(s['done'] for s in restored)
    assert not bimol_scission.advance_product_searches(species, par, qc)


def test_restart_does_not_submit_missing_selected_conformer_as_initial_product(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    par['conformer_search'] = 1
    bimol_scission.initialize_product_searches(species, par, qc)
    for state in species.bimol_product_searches:
        bimol_scission._record(state, selected_product_job='conf/missing_0000')
    bimol_scission.initialize_product_searches(species, par, qc)
    assert not bimol_scission.advance_product_searches(species, par, qc)
    assert not qc.qc_opt.called
    for state in species.bimol_product_searches:
        assert json.loads(state['result_file'].read_text())['phase'] == 'product_failed'


def test_enabling_conformers_does_not_reuse_a_failed_no_sampling_search(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    old = {s['digest'] for s in species.bimol_product_searches}
    for state in species.bimol_product_searches:
        bimol_scission._record(state, phase='scission_failed', scission_step=-1)
    par['conformer_search'] = 1
    bimol_scission.initialize_product_searches(species, par, qc)
    assert old.isdisjoint(s['digest'] for s in species.bimol_product_searches)
    assert all(not s['done'] for s in species.bimol_product_searches)


def test_scission_only_ignores_old_forward_force_inputs(tmp_path, monkeypatch):
    from kinbot import bimol

    species, par, qc = setup_search(tmp_path, monkeypatch)
    reaction = species.reac_obj[0]
    old_worker = Path(bimol.search_job(reaction.instance_name) + '.py')
    old_worker.parent.mkdir(parents=True)
    old_worker.write_text('conformers_a = np.array([])\n')
    bimol.prepare_bimolecular_reactions(species, par, qc)
    assert species.bimol_product_searches and not species.bimol_pose_searches


def test_product_conformer_names_apply_only_to_bimolecular_jobs(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    point = species.bimol_product_searches[0]['point']
    point.bimol_product_job = 'product_with_its_own_atom_numbers'
    assert conformer_name(point, True) == point.bimol_product_job
    assert conformer_name(point, False) == routing_name(point)
    ordinary = Conformers(point, dict(par, bimol=0), qc)
    assert str(ordinary.get_name()) == routing_name(point)


def test_conformers_only_stops_before_l2_and_rotors(tmp_path, monkeypatch):
    species, par, qc = setup_search(tmp_path, monkeypatch)
    point = copy.deepcopy(species.bimol_product_searches[0]['point'])
    point.bimol_product_job = 'generated_product'
    par.update(conformer_search=0, high_level=1, rotor_scan=1)
    search = optimize.Optimize(point, par, qc, conformers_only=True)
    search.do_optimization()
    assert search.sconf == 1
    assert search.shigh == -1 and search.shir == -1
    assert not qc.qc_opt.called


@pytest.mark.parametrize('calculator', ['gauss', 'qchem', 'orca', 'fc'])
def test_product_ring_and_torsion_jobs_use_one_atom_order_namespace(
        tmp_path, monkeypatch, calculator):
    from kinbot.qc import QuantumChemistry

    species, par, _ = cyclo_search(tmp_path, monkeypatch)
    par.update(qc=calculator, fc_model_path='test-model',
               use_sella=int(calculator == 'qchem'))
    qc = QuantumChemistry(par, profile_backend=True)
    qc.submit_qc = Mock(return_value=1)
    point = species.bimol_product_searches[0]['point']
    point.bimol_product_job = 'cyclo_product_atom_order'
    Path('conf').mkdir(exist_ok=True)
    confs = Conformers(point, par, qc)
    qc.qc_conf(point, point.geom, 0)
    assert Path(confs.get_job_name(0) + '.py').exists()
    confs.cyc_conf_index = [0]
    ring = point.cycle_chain[0]
    qc.qc_ring_conf(point, point.geom,
        [[ring[0] + 1, ring[1] + 1]], [], 0, 0)
    assert Path(confs.get_job_name(0, cyc=1) + '.py').exists()
    assert {call.args[0] for call in qc.submit_qc.call_args_list} == {
        confs.get_job_name(0), confs.get_job_name(0, cyc=1)}


def test_removed_product_limit_is_not_an_input_option(tmp_path, monkeypatch):
    from kinbot.parameters import Parameters

    monkeypatch.chdir(tmp_path)
    Path('input.json').write_text(json.dumps(dict(barrier_threshold=100.,
        bimol_adduct_conformers=1)))
    with pytest.raises(IOError, match='does not recognize option'):
        Parameters('input.json', show_warnings=False)
