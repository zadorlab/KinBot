"""Load FairChem models with KinBot's compilation setting."""

import os
import re
from pathlib import Path


def checkpoint(model):
    """Prefer an explicit file, then a pinned or unambiguous local UMA snapshot."""
    path = Path(model).expanduser()
    if path.is_file():
        return str(path)
    if not re.fullmatch(r'uma-[\w.-]+', str(model)):
        return None
    cache = Path(os.environ.get('XDG_CACHE_HOME', '~/.cache'))
    home = Path(os.environ.get('HF_HOME', cache / 'huggingface'))
    hub = Path(os.environ.get('HF_HUB_CACHE', home / 'hub')).expanduser()
    repo = hub / 'models--facebook--UMA'
    pinned = repo / 'refs/main'
    if pinned.is_file():
        revision = pinned.read_text().strip()
        if re.fullmatch('[0-9a-f]{40}', revision):
            candidate = repo / 'snapshots' / revision / 'checkpoints' / f'{model}.pt'
            if candidate.is_file():
                return str(candidate)
        return None
    paths = [p for p in repo.glob(f'snapshots/*/checkpoints/{model}.pt') if p.is_file()]
    return str(paths[0]) if len(paths) == 1 else None


def load_predictor(model, device, *, compile_model=False):
    """Load a local checkpoint or a named pretrained model."""
    from fairchem.core.units.mlip_unit.api import inference

    # FairChem 2.22 enabled compilation by default. Short KinBot jobs often
    # finish before faster force evaluations repay that startup cost.
    settings = (inference.inference_settings_default()
                if hasattr(inference, 'inference_settings_default')
                else inference.inference_settings_single_point())
    settings.compile = compile_model
    if compile_model:
        # FairChem 2.14 can fail in compiled UMA force evaluations without
        # precomputed composition weights. A KinBot job keeps its composition,
        # charge and spin fixed, as required by this preparation.
        settings.merge_mole = True
    path = checkpoint(model)
    options = dict(device=device, inference_settings=settings)
    if path is not None:
        from fairchem.core.units.mlip_unit import load_predict_unit
        if Path(model).expanduser().is_file():
            return load_predict_unit(path, **options)
        # A named UMA checkpoint needs both tables from the same snapshot.
        # Let FairChem resolve the complete model if the local cache is partial.
        refs = Path(path).parents[1] / 'references'
        atoms, elements = refs / 'iso_atom_elem_refs.yaml', refs / 'form_elem_refs.yaml'
        if atoms.is_file() and elements.is_file():
            from omegaconf import OmegaConf
            return load_predict_unit(path, atom_refs=OmegaConf.load(atoms),
                                     form_elem_refs=OmegaConf.load(elements)['refs'], **options)
    from fairchem.core import pretrained_mlip
    return pretrained_mlip.get_predict_unit(model, **options)


def uma_model(model, calculator=None):
    """Recognize named UMA models and local checkpoints by their backbone."""
    predictor = getattr(calculator, 'predictor', None)
    module = getattr(getattr(predictor, 'model', None), 'module', None)
    backbone = getattr(module, 'backbone', None)
    if backbone is not None:
        return type(backbone).__module__.startswith('fairchem.core.models.uma.')
    # Only names passed to the pretrained-model registry identify the model
    # family. Users can give a local checkpoint any filename.
    return (not os.path.isfile(model) and os.path.basename(str(model)) == str(model)
            and str(model).lower().startswith('uma-'))


def h2_cation_reference(mol, model):
    """Return the isolated H2+ minimum at the electronic-structure level used for UMA."""
    if (mol.get_chemical_symbols() != ['H', 'H']
            or mol.info.get('charge') != 1 or mol.info.get('spin') != 2
            or getattr(mol.calc, 'task_name', None) != 'omol'
            or not uma_model(model, mol.calc)):
        return None

    import numpy as np
    from kinbot import constants

    # ORCA 6.0.1, wB97M-V/def2-TZVPD, DEFGRID3, TightSCF, TightOpt, NumFreq.
    energy_hartree = -0.593275358580
    distance = 1.136652
    stretch_cm = 1865.24
    zpe_hartree = 0.00424932
    axis = mol.positions[1] - mol.positions[0]
    axis /= np.linalg.norm(axis)
    center = mol.positions.mean(axis=0)
    mol.positions = center + np.array([-.5, .5])[:, None] * distance * axis
    # One longitudinal stretch and five zero rigid motions. Units match
    # calc_vibrations: unweighted Hessian in Hartree/bohr^2, ZPE in Hartree.
    conversion = 2. * np.pi * constants.SPEEDofLIGHT * constants.BOHRtoCM
    force_constant = .5 * constants.exact_mass['H'] * constants.MEtoAMU * (conversion * stretch_cm)**2
    block = force_constant * np.outer(axis, axis)
    mol.calc = None
    return {'status': 'normal', 'charge': 1, 'multiplicity': 2,
            'energy': energy_hartree / constants.EVtoHARTREE,
            'frequencies': np.array([stretch_cm]), 'zpe': zpe_hartree,
            'hess': np.block([[block, -block], [-block, block]])}
