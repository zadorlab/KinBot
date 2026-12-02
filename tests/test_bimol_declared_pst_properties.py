"""Assumed capture uses the final ordinary product calculation and identity."""
import copy
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest

from kinbot import bimol, bimol_scission, optimize, species_routing
from kinbot.stereo_identity import canonical_identity
from tests.test_bimol_addition import pair, point
from tests.test_bimol_addition_mess import analytic_data


def preparation(monkeypatch, high_level=0):
    species = pair('C=C', '[OH]')
    product = point('[CH2]CO', 2)
    analytic_data(product, -2.1)
    expected = canonical_identity(product)['id']
    state = dict(point=copy.copy(product), minimum=product, job='adduct_initial')
    backend = SimpleNamespace()
    qc = SimpleNamespace(for_level=Mock(return_value=backend))
    registration = Mock(side_effect=lambda backend, initial, result, job: result)
    monkeypatch.setattr(species_routing, 'register_optimized_product', registration)
    instances = []

    class OrdinaryOptimize:
        def __init__(self, product, par, qc):
            self.species, self.par, self.qc = product, par, qc
            self.shigh = self.shir = 1
            self.do_optimization = Mock()
            instances.append(self)

    monkeypatch.setattr(optimize, 'Optimize', OrdinaryOptimize)

    def selected(optimization, requested_qc):
        assert requested_qc is qc
        current = optimization.species
        current.energy = -2.2 if high_level else -2.1
        current.zpe = .02
        current.hess = np.eye(3 * current.natom).tolist()
        current.source_job = 'selected_high' if high_level else 'selected_conformer'
        current.source_row_id = 23 if high_level else 17

    loading = Mock(side_effect=selected)
    monkeypatch.setattr(bimol, 'load_selected_species_properties', loading)
    par = dict(high_level=high_level, imagfreq_threshold=50.)
    return species, product, expected, state, qc, par, registration, loading, instances


@pytest.mark.parametrize('high_level', [0, 1])
def test_declared_product_keeps_selected_level_energy_zpe_hessian_and_source(
        monkeypatch, high_level):
    species, product, expected, state, qc, par, registration, loading, instances = preparation(
        monkeypatch, high_level)
    final = bimol_scission._prepare_declared_product(state, species, par, qc, expected)
    assert final.energy == (-2.2 if high_level else -2.1)
    assert final.zpe == .02
    assert final.source_job == ('selected_high' if high_level else 'selected_conformer')
    assert final.source_row_id == (23 if high_level else 17)
    np.testing.assert_array_equal(final.hess, np.eye(3 * final.natom))
    qc.for_level.assert_called_once_with('l1')
    assert registration.call_args.args[3] == 'adduct_initial'
    assert len(instances) == loading.call_count == 1


def test_waiting_for_ordinary_product_refinement_reuses_the_same_optimization(monkeypatch):
    species, product, expected, state, qc, par, registration, loading, instances = preparation(monkeypatch)
    original = optimize.Optimize

    def pending(*args):
        instance = original(*args)
        instance.shir = 0
        return instance

    monkeypatch.setattr(optimize, 'Optimize', pending)
    assert bimol_scission._prepare_declared_product(state, species, par, qc, expected) is None
    loading.assert_not_called()
    instances[0].shir = 1
    assert bimol_scission._prepare_declared_product(state, species, par, qc, expected) is not None
    assert registration.call_count == len(instances) == 1
    assert instances[0].do_optimization.call_count == 2


def test_changed_product_identity_after_conformer_or_l2_selection_is_rejected(monkeypatch):
    species, product, expected, state, qc, par, registration, loading, instances = preparation(monkeypatch)
    changed = point('CC[O]', 2)
    analytic_data(changed, -2.3)
    assert canonical_identity(changed)['id'] != expected

    def changed_result(optimization, qc):
        optimization.species = changed

    loading.side_effect = changed_result
    with pytest.raises(ValueError, match='configured association product'):
        bimol_scission._prepare_declared_product(state, species, par, qc, expected)


@pytest.mark.parametrize('spectrum', [[], [float('nan')], [0.] * 18, [-100.] * 18])
def test_unusable_final_product_frequencies_cannot_receive_declared_pst(monkeypatch, spectrum):
    species, product, expected, state, qc, par, registration, loading, instances = preparation(monkeypatch)

    def unusable(optimization, qc):
        optimization.species.freq = spectrum

    loading.side_effect = unusable
    with pytest.raises(ValueError, match='frequencies'):
        bimol_scission._prepare_declared_product(state, species, par, qc, expected)
