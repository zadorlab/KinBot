"""Fragment spins stay coupled to the IRC, including after product relaxation."""
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.build import molecule
from ase.db import connect

from kinbot import constants
from kinbot.bimol_products import (ProductSpinSelection, check_product_spins,
                                   multiplicities, spin_allowed, spin_copy)
from kinbot.calculation import load_calculation_record
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from kinbot.reaction_generator import ReactionGenerator
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint


def point(formula, mult=1, charge=0):
    atoms = molecule(formula)
    result = StationaryPoint(formula, charge, mult,
        atom=atoms.get_chemical_symbols(), geom=atoms.positions)
    result.characterize()
    result.calc_chemid()
    return result


def endpoint(*fragments, mult, charge=0):
    atoms = np.concatenate([p.atom for p in fragments])
    geom = np.concatenate([p.geom + [8. * i, 0., 0.]
                           for i, p in enumerate(fragments)])
    result = StationaryPoint('endpoint', charge, mult, atom=atoms, geom=geom)
    result.characterize()
    return result


@pytest.mark.parametrize('spins,total,allowed', [
    ([2, 2], 1, True), ([2, 2], 3, True), ([2, 2], 2, False),
    ([1, 1], 3, False), ([1, 3], 3, True), ([2, 3], 2, True),
    ([2, 3], 4, True), ([2, 2, 2], 2, True), ([2, 2, 2], 4, True),
    ([2, 2, 2], 6, False), ([3, 3, 3], 1, True)])
def test_angular_momentum_coupling(spins, total, allowed):
    assert spin_allowed(spins, total) == allowed


@pytest.mark.parametrize('formula,mult,charge,expected', [
    ('C2H4', 1, 0, [1]), ('C2H6', 1, 0, [1]), ('CH3', 2, 0, [2]),
    ('O2', 3, 0, [1, 3]), ('O', 3, 0, [1, 3]), ('O', 2, 1, [2, 4]),
    ('N', 2, 0, [2, 4]), ('NH', 1, 0, [1, 3]), ('NH3', 1, 0, [1]),
    ('S', 3, 0, [1, 3])])
def test_candidate_electron_parity_and_valence(formula, mult, charge, expected):
    assert multiplicities(point(formula, mult, charge)) == expected


@pytest.mark.parametrize('total,needed,expected', [
    (1, False, [1, 1]), (3, True, [1, 3])])
def test_ethyl_disproportionation_preserves_total_spin(total, needed, expected):
    products = endpoint(point('C2H6'), point('C2H4'), mult=total)
    original = products.geom.copy(), products.bond.copy(), products.mult
    search = ProductSpinSelection(products)
    assert search.needed == needed
    assert [[search.states[i].mult for i in comb]
            for comb in search.combinations] == [expected]
    assert search.evidence['multiple_bond_excitation_added'] == needed
    np.testing.assert_array_equal(products.geom, original[0])
    np.testing.assert_array_equal(products.bond, original[1])
    assert products.mult == original[2]


def test_ordinary_doublet_and_connected_products_need_no_comparison():
    assert not ProductSpinSelection(endpoint(point('CH3', 2), point('H2'), mult=2)).needed
    assert not ProductSpinSelection(point('C2H4', 3)).needed


def test_charged_variants_keep_one_state_per_physical_fragment():
    search = ProductSpinSelection(endpoint(point('O', 3), point('H', 2), mult=1, charge=1))
    assert len(search.maps) == 2
    for comb in search.combinations:
        chosen = [search.states[i] for i in comb]
        assert sum(p.charge for p in chosen) == 1
        assert sorted(a for p in chosen for a in p.atom) == ['H', 'O']
        assert spin_allowed([p.mult for p in chosen], 1)


def test_unique_allowed_charged_combination_cannot_use_ordinary_charge_selection():
    search = ProductSpinSelection(endpoint(point('H', 2), point('CH4'), mult=3, charge=1))
    assert search.needed
    assert len(search.combinations) == 1
    selected = [search.states[i] for i in search.combinations[0]]
    assert [(p.charge, p.mult) for p in selected] == [(0, 2), (1, 2)]


def test_charge_variants_with_same_ordinary_job_name_refuse_reuse():
    with pytest.raises(ValueError, match='same ordinary job name'):
        ProductSpinSelection(endpoint(point('CO'), point('H2'), mult=1, charge=2))


def test_final_validation_rejects_incompatible_or_changed_products():
    reference = endpoint(point('C2H6'), point('C2H4'), mult=3)
    with pytest.raises(ValueError, match='multiplicity 3'):
        check_product_spins([point('C2H6'), point('C2H4')], reference)
    check_product_spins([point('C2H6'), point('C2H4', 3)], reference)
    broken = point('H2')
    broken.geom[1] += [8., 0., 0.]
    with pytest.raises(ValueError, match='connectivity'):
        ProductSpinSelection._check_product(point('H2'), broken)


class CompletedQC:
    """Completed energy records; never launch an electronic-structure program."""
    qc = 'gauss'

    def __init__(self, path, high_level=0):
        self.db = connect(path / 'kinbot.db')
        self.par = dict(bimol=1, high_level=high_level, calc_kwargs={},
                        multi_conf_tst=0, rotor_scan=0, conformer_search=0)
        self.sp_calls, self.opt_calls = [], []
        self.failed = set()
        self.pending = set()

    def for_level(self, level):
        return self

    def write(self, species, job, energy, zpe=0.):
        self.db.write(Atoms(species.atom, positions=species.geom), name=job,
            data=dict(status='normal', energy=energy / constants.EVtoHARTREE,
                      zpe=zpe, frequencies=[]))

    def qc_product_spin(self, species, geom):
        from kinbot.calculation import array_fingerprint
        job = f'product_spin/{routing_name(species)}_{array_fingerprint(geom)}_l1'
        self.sp_calls.append(job)
        if not list(self.db.select(name=job)):
            self.write(species, job, -20. if species.mult == 1 else -10.)
        return job

    def qc_opt(self, species, geom):
        job = routing_name(species) + '_well'
        if not list(self.db.select(name=job)):
            self.opt_calls.append(job)
            self.write(species, job, -10. - species.mult)

    def check_qc(self, job):
        return 'error' if job in self.failed else 'running' if job in self.pending else 'normal'

    def get_qc_energy(self, job):
        return 0, list(self.db.select(name=job))[-1].data.energy * constants.EVtoHARTREE


class CompletedOptimization:
    def __init__(self, species, par, qc):
        self.species, self.par, self.qc = species, par, qc
        self.shigh = self.shir = 1
        self.just_high = self.defer_hir = False
        self.selected_job = routing_name(species) + ('_high' if par['high_level'] else '_well')
        # L2 deliberately reverses L1: the decision must use the requested final level.
        energy = (-10. + species.mult) if par['high_level'] else (-10. - species.mult)
        qc.write(species, self.selected_job, energy)
        load_calculation_record(species, qc, self.selected_job)
        self.calls = 0

    def do_optimization(self):
        self.calls += 1


@pytest.mark.parametrize('high_level,expected', [(0, 3), (1, 1)])
@pytest.mark.parametrize('backend', ['gauss', 'fc'])
def test_relaxed_energies_select_states_without_single_point_cutoff(
        tmp_path, monkeypatch, high_level, expected, backend):
    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    qc = CompletedQC(tmp_path, high_level)
    qc.qc = backend
    search = ProductSpinSelection(endpoint(point('OH', 2), point('O', 3), mult=2))
    assert search.advance(qc, qc.par)
    products = [opt.species for opt in search.selected_optimizations()]
    assert [p.mult for p in products] == [2, expected]
    assert not qc.sp_calls
    assert len(qc.opt_calls) == 3
    assert search.evidence['level'] == ('l2' if high_level else 'l1')
    assert len(search.evidence['allowed_combinations']) == 2
    calls = list(qc.sp_calls), list(qc.opt_calls)
    assert search.advance(qc, qc.par)
    assert (qc.sp_calls, qc.opt_calls) == calls
    json.dumps(search.evidence, allow_nan=False)


def test_duplicate_fragments_keep_both_slots_and_reuse_optimizations(tmp_path, monkeypatch):
    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    qc = CompletedQC(tmp_path)
    search = ProductSpinSelection(endpoint(point('O', 3), point('O', 3), mult=1))
    assert search.advance(qc, qc.par)
    selected = search.selected_optimizations()
    assert len(selected) == 2 and selected[0] is selected[1]
    assert len(qc.opt_calls) == 2
    assert len(search.combinations) == 2


@pytest.mark.parametrize('failure', ['optimization', 'refinement'])
def test_failed_candidate_does_not_select_from_incomplete_comparison(tmp_path, monkeypatch, failure):
    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    qc = CompletedQC(tmp_path)
    search = ProductSpinSelection(endpoint(point('OH', 2), point('O', 3), mult=2))
    target = next(i for i in search.active if search.states[i].mult == 3)
    if failure == 'optimization':
        qc.failed.add(routing_name(search.states[target]) + '_well')
    else:
        def failed(*args):
            opt = CompletedOptimization(*args)
            if opt.species.mult == 3:
                opt.shigh = -999
            return opt
        monkeypatch.setattr('kinbot.bimol_products.Optimize', failed)
    with pytest.raises(ValueError, match='unresolved'):
        search.advance(qc, qc.par)
    assert search.selected is None


def test_pending_jobs_resume_and_reuse_completed_product_models(tmp_path, monkeypatch):
    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    qc = CompletedQC(tmp_path)
    products = endpoint(point('OH', 2), point('O', 3), mult=2)
    search = ProductSpinSelection(products)
    job = routing_name(search.states[0]) + '_well'
    qc.pending.add(job)
    assert not search.advance(qc, qc.par)
    assert search.selected is None
    assert not qc.sp_calls
    qc.pending.clear()
    assert search.advance(qc, qc.par)
    completed_calls = [opt.calls for opt in search.optimizations.values()]
    repeat = ProductSpinSelection(products)
    assert repeat.advance(qc, qc.par, search.optimizations.values())
    assert repeat.selected_optimizations() == search.selected_optimizations()
    assert len(qc.opt_calls) == 3
    assert [opt.calls for opt in search.optimizations.values()] == completed_calls


@pytest.mark.parametrize('backend', ['gauss', 'fc'])
@pytest.mark.parametrize('key', ['mult', 'multiplicity', 'charge'])
def test_overridden_product_state_fails_before_jobs(tmp_path, backend, key):
    qc = CompletedQC(tmp_path)
    qc.qc = backend
    qc.par['calc_kwargs'] = {key: 1}
    search = ProductSpinSelection(endpoint(point('OH', 2), point('O', 3), mult=2))
    with pytest.raises(ValueError):
        search.advance(qc, qc.par)
    assert not qc.sp_calls


def test_reaction_generator_keeps_selected_optimization_and_failure_status(tmp_path, monkeypatch):
    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    qc = CompletedQC(tmp_path)
    reaction = SimpleNamespace(irc_prod=endpoint(point('C2H6'), point('C2H4'), mult=3),
                               instance_name='ethyl_pair', final_irc_processed=True)
    generator = ReactionGenerator.__new__(ReactionGenerator)
    generator.qc, generator.par = qc, qc.par
    generator.species = SimpleNamespace(reac_obj=[reaction], reac_ts_done=[2])
    generator._record_bimol_status = Mock()
    assert generator._advance_product_spins(0, reaction)
    assert generator.species.reac_ts_done == [4]
    assert reaction.products == [opt.species for opt in reaction.prod_opt]
    assert reaction.prod_opt == reaction.product_spin_search.selected_optimizations()
    assert reaction.product_spin_selection['selected_combination']
    # A separate unresolved channel retains its completed IRC and is omitted.
    reaction2 = SimpleNamespace(irc_prod=reaction.irc_prod, instance_name='other',
                                final_irc_processed=True)
    qc.failed.add(routing_name(reaction.product_spin_search.states[0]) + '_well')
    generator.species.reac_obj = [reaction2]
    generator.species.reac_ts_done = [2]
    assert generator._advance_product_spins(0, reaction2)
    assert generator.species.reac_ts_done == [-999]
    assert reaction2.final_irc_processed
    assert generator._record_bimol_status.call_args.kwargs['final_status'] == 'product_spin_unresolved'


def real_qc(tmp_path, monkeypatch, backend='gaussian', fc_compile=False):
    monkeypatch.chdir(tmp_path)
    l0 = dict(calculator='gaussian', method='AM1')
    l1 = dict(calculator=backend, method='CAM-B3LYP', basis='6-31G*')
    if backend == 'fairchem':
        l0 = dict(calculator=backend, model_path='uma-s-1p1', device='cpu')
        l1 = dict(calculator=backend, model_path='uma-m-1p1', device='cpu', task_name='omol')
    Path('input.json').write_text(json.dumps(dict(
        barrier_threshold=100., bimol=1, structure=[[], []],
        queuing='local', error_missing_local=1, fc_compile=fc_compile,
        l0_profile=l0, l1_profile=l1)))
    monkeypatch.setattr(QuantumChemistry, 'submit_qc', Mock(return_value=1))
    return QuantumChemistry(Parameters('input.json', show_warnings=False).par)


def test_real_product_optimizer_completes_and_retains_selected_properties(tmp_path, monkeypatch):
    qc = real_qc(tmp_path, monkeypatch)
    search = ProductSpinSelection(endpoint(point('OH', 2), point('O', 3), mult=2))

    def write(species, job, energy, zpe):
        qc.db.write(Atoms(species.atom, positions=species.geom), name=job,
            data=dict(status='normal', energy=energy / constants.EVtoHARTREE,
                      zpe=zpe, frequencies=[3600.] if species.natom > 1 else []))

    def optimize(species, geom):
        job = routing_name(species) + '_well'
        # Triplet O is lower in electronic energy, but its artificial test ZPE
        # reverses the sum; the comparison must read both saved quantities.
        write(species, job, -10. - species.mult,
              3. if species.mult == 3 else 0.)
        Path(job + '.log').write_text('done\n')

    monkeypatch.setattr(qc.l1, 'qc_opt', optimize)
    assert search.advance(qc, qc.par)
    selected = search.selected_optimizations()
    assert [opt.species.mult for opt in selected] == [2, 1]
    assert all(opt.shigh == opt.shir == 1 for opt in selected)
    assert all(opt.selected_job == opt.species.source_job for opt in selected)
    assert selected[0].species.freq == [3600.]


def test_product_state_ranking_waits_for_a_reused_pending_l2_optimizer(monkeypatch):
    search = ProductSpinSelection(endpoint(point('C2H6'), point('C2H4'), mult=3))
    par = dict(high_level=1, calc_kwargs={})
    backend = SimpleNamespace(par=par)
    qc = SimpleNamespace(for_level=lambda level: backend)
    optimizations = []
    for index in search.active:
        product = search.states[index]
        product.energy, product.zpe = -100. - index, .01
        # Optimize(just_high=True) has finished rotor handling before its L2
        # job finishes. That does not make the L2 result ready to compare.
        optimizations.append(SimpleNamespace(species=product, shir=1, shigh=0,
            selected_job=routing_name(product) + '_well_high',
            do_optimization=Mock()))
    load = Mock()
    monkeypatch.setattr('kinbot.bimol_products.load_selected_species_properties', load)
    assert not search.advance(qc, par, optimizations)
    load.assert_not_called()
    assert all(opt.do_optimization.call_count == 1 for opt in optimizations)
    for opt in optimizations:
        opt.shigh = 1
    assert search.advance(qc, par, optimizations)
    assert load.call_count == len(optimizations)


@pytest.mark.parametrize('high_level, expected', [(0, [2, 3]), (1, [2, 1])])
def test_all_relaxed_states_are_compared_without_a_preliminary_single_point(
        tmp_path, monkeypatch, high_level, expected):
    class CompletedQC:
        def __init__(self):
            self.db = connect(tmp_path / 'kinbot.db')
            self.par = dict(bimol=1, high_level=high_level, calc_kwargs={},
                conformer_search=0, multi_conf_tst=0, rotor_scan=0)
            self.optimized = []

        def for_level(self, level):
            return self

        def write(self, point, job, energy):
            modes = max(0, 3 * point.natom - (5 if point.natom == 2 else 6))
            self.db.write(Atoms(point.atom, positions=point.geom), name=job,
                data=dict(status='normal', energy=energy / constants.EVtoHARTREE,
                    zpe=0., frequencies=[1000.] * modes,
                    charge=point.charge, multiplicity=point.mult))

        def qc_opt(self, point, geometry):
            self.optimized.append((routing_name(point), point.mult))
            self.write(point, routing_name(point) + '_well', -10. - point.mult)

        def qc_product_spin(self, *args, **kwargs):
            raise AssertionError('A preliminary single point cannot affect the relaxed-state ranking.')

        def check_qc(self, job):
            return 'normal' if list(self.db.select(name=job)) else 0

    class CompletedOptimization:
        def __init__(self, point, par, qc):
            self.species, self.par = point, par
            self.shigh = self.shir = 1
            self.just_high = self.defer_hir = False
            self.selected_job = routing_name(point) + ('_well_high' if high_level else '_well')
            # L2 reverses the L1 ordering, so selection must read the final level.
            energy = -10. + point.mult if high_level else -10. - point.mult
            qc.write(point, self.selected_job, energy)
            load_calculation_record(point, qc, self.selected_job)

        def do_optimization(self):
            raise AssertionError('Completed product minima must be reused.')

    monkeypatch.setattr('kinbot.bimol_products.Optimize', CompletedOptimization)
    qc = CompletedQC()
    search = ProductSpinSelection(endpoint(
        point('OH', 2), point('O', 3), mult=2))
    assert search.advance(qc, qc.par)
    selected = search.selected_optimizations()
    assert [optimization.species.mult for optimization in selected] == expected
    assert len(qc.optimized) == 3
    assert {mult for _, mult in qc.optimized} == {1, 2, 3}
    assert len(search.evidence['allowed_combinations']) == 2
    before = list(qc.optimized)
    assert search.advance(qc, qc.par)
    assert qc.optimized == before
    assert all('single_point_job' not in state for state in search.evidence['states'])
