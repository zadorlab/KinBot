"""Model-loading options without requiring a FairChem installation."""

import sys
from types import ModuleType, SimpleNamespace
from unittest.mock import Mock

import pytest

from kinbot.fairchem_utils import load_predictor


@pytest.fixture
def fairchem(tmp_path, monkeypatch):
    monkeypatch.setenv('HF_HUB_CACHE', str(tmp_path))
    modules = {}
    for name in ('fairchem', 'fairchem.core', 'fairchem.core.units',
                 'fairchem.core.units.mlip_unit', 'fairchem.core.units.mlip_unit.api',
                 'fairchem.core.units.mlip_unit.api.inference',
                 'fairchem.core.pretrained_mlip'):
        modules[name] = ModuleType(name)
        monkeypatch.setitem(sys.modules, name, modules[name])
        parent, _, child = name.rpartition('.')
        if parent:
            setattr(modules[parent], child, modules[name])
    local_loader = Mock()
    named_loader = Mock()
    modules['fairchem.core.units.mlip_unit'].load_predict_unit = local_loader
    modules['fairchem.core.pretrained_mlip'].get_predict_unit = named_loader
    return modules['fairchem.core.units.mlip_unit.api.inference'], local_loader, named_loader


@pytest.mark.parametrize('local', [False, True])
@pytest.mark.parametrize('enabled', [None, False, True])
@pytest.mark.parametrize('default_merge', [False, True])
def test_compile_settings_for_old_and_new_fairchem_defaults(
        tmp_path, fairchem, local, enabled, default_merge):
    inference, local_loader, named_loader = fairchem
    defaults = dict(compile=True, merge_mole=default_merge, activation_checkpointing=False)
    inference.inference_settings_default = lambda: SimpleNamespace(**defaults)
    checkpoint = tmp_path / 'model.pt'
    checkpoint.touch()
    model = str(checkpoint) if local else 'uma-s-1p1'
    options = {} if enabled is None else {'compile_model': enabled}
    result = load_predictor(model, 'cuda:1', **options)
    chosen, unused = (local_loader, named_loader) if local else (named_loader, local_loader)
    chosen.assert_called_once()
    unused.assert_not_called()
    assert result is chosen.return_value
    assert chosen.call_args.args == (model,)
    assert chosen.call_args.kwargs['device'] == 'cuda:1'
    assert set(chosen.call_args.kwargs) == {'device', 'inference_settings'}
    settings = chosen.call_args.kwargs['inference_settings']
    assert vars(settings) == dict(defaults, compile=bool(enabled),
                                 merge_mole=True if enabled else default_merge)
    assert defaults['compile'] is True


def test_cached_uma_uses_matching_atomic_and_formation_references(tmp_path, monkeypatch, fairchem):
    inference, local, named = fairchem
    inference.inference_settings_single_point = SimpleNamespace
    snapshot = tmp_path / 'models--facebook--UMA/snapshots/revision'
    weights = snapshot / 'checkpoints/uma-s-1p1.pt'
    weights.parent.mkdir(parents=True)
    weights.touch()
    refs = snapshot / 'references'
    refs.mkdir()
    atoms = refs / 'iso_atom_elem_refs.yaml'
    atoms.touch()
    load_predictor('uma-s-1p1', 'cpu')
    named.assert_called_once()
    local.assert_not_called()

    elements = refs / 'form_elem_refs.yaml'
    elements.touch()
    tables = {atoms: {'omol': {1: {0: -1.}, 8: {0: -2.}, 9: {0: -3.}}}, elements: {'refs': {1: -4.}}}
    config = SimpleNamespace(load=tables.__getitem__)
    monkeypatch.setitem(sys.modules, 'omegaconf', SimpleNamespace(OmegaConf=config))
    load_predictor('uma-s-1p1', 'cpu')
    local.assert_called_once_with(str(weights), device='cpu', atom_refs=tables[atoms],
                                  form_elem_refs=tables[elements]['refs'],
                                  inference_settings=SimpleNamespace(compile=False))
    named.assert_called_once()


def test_cache_rejects_ambiguous_or_missing_pins(tmp_path, monkeypatch):
    from kinbot.fairchem_utils import checkpoint

    monkeypatch.setenv('HF_HUB_CACHE', str(tmp_path))
    repo = tmp_path / 'models--facebook--UMA'
    for rev in 'ab':
        filepath = repo / 'snapshots' / (rev * 40) / 'checkpoints/uma-test.pt'
        filepath.parent.mkdir(parents=True)
        filepath.touch()
        assert checkpoint('uma-test') == (str(filepath) if rev == 'a' else None)
    (repo / 'refs').mkdir()
    (repo / 'refs/main').write_text('b' * 40)
    assert checkpoint('uma-test') == str(filepath)
    (repo / 'refs/main').write_text('c' * 40)
    assert checkpoint('uma-test') is None
