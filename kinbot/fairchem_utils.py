"""Load FairChem models with KinBot's compilation setting."""

import os


def load_predictor(model, device, *, compile_model=False):
    """Load a local checkpoint or a named pretrained model."""
    from fairchem.core.units.mlip_unit.api.inference import inference_settings_default

    # FairChem 2.22 enabled compilation by default. Short KinBot jobs often
    # finish before faster force evaluations repay that startup cost.
    settings = inference_settings_default()
    settings.compile = compile_model
    if compile_model:
        # FairChem 2.14 can fail in compiled UMA force evaluations without
        # precomputed composition weights. A KinBot job keeps its composition,
        # charge and spin fixed, as required by this preparation.
        settings.merge_mole = True
    if os.path.isfile(model):
        from fairchem.core.units.mlip_unit import load_predict_unit
        return load_predict_unit(model, device=device, inference_settings=settings)
    from fairchem.core import pretrained_mlip
    return pretrained_mlip.get_predict_unit(model, device=device,
                                          inference_settings=settings)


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


def constrained_ts_step(mol, fixed, label, sella_kwargs, *, propagate_errors=False):
    """Relax the trial geometry with the reaction family's specified constraints."""
    from ase.io import read, write
    from sella import Constraints, Sella
    from kinbot.utils import too_far
    start = mol.positions.copy()
    constraints = Constraints(mol)
    for indices in fixed:
        indices = [index - 1 for index in indices]
        if len(indices) == 2:
            constraints.fix_bond(indices)
        elif len(indices) == 3:
            constraints.fix_angle(indices)
        elif len(indices) == 4:
            constraints.fix_dihedral(indices)
        else:
            raise ValueError(f'Unexpected constraint: {indices}')
    opt = Sella(mol, order=0, constraints=constraints, trajectory=label+'.traj',
                logfile=label+'_sella.log', **sella_kwargs)
    try:
        opt.run(fmax=0.1, steps=100)
    except Exception:
        if propagate_errors:
            raise
    write(label+'.xyz', read(label+'.traj', index=':'), format='xyz')
    energy = mol.get_potential_energy()
    del mol.calc.results['forces']
    if not mol.positions.any() or too_far(mol.positions):
        mol.positions = start
    return energy


def remaining_reverse_steps(mol, reverse, label, sella_kwargs):
    """Use the same fixed-composition calculator for the rest of this bond cut."""
    import numpy as np
    from kinbot.reac_family import prepare_constraints
    from kinbot.reactions.reac_R_Addition_MultipleBond import RAdditionMultipleBond
    from kinbot.stationary_pt import StationaryPoint
    from kinbot.utils import get_unique_list_of_lists

    product = StationaryPoint(label, mol.info['charge'], mol.info['spin'],
        atom=mol.get_chemical_symbols(), geom=np.asarray(reverse['product_geom']))
    product.characterize()
    product.bond = np.asarray(reverse['bond'])
    if reverse.get('family') == 'r12insertion':
        from kinbot.reactions.reac_r12_insertion_R import R12Insertion
        reaction = R12Insertion(product, None, {}, reverse['instance'], label)
        if 'insertion_distances' in reverse:
            reaction.insertion_distances = reverse['insertion_distances']
    else:
        reaction = RAdditionMultipleBond(product, None, {}, reverse['instance'], label)
    reaction.reactant_bond = np.asarray(reverse['fixed_bonds'])
    for step in range(1, reaction.max_step):
        _, geom, fix, _, _ = prepare_constraints(reaction, step, mol.positions.copy())
        mol.positions = geom
        mol.calc.reset()
        energy = constrained_ts_step(mol, get_unique_list_of_lists(fix),
            label, sella_kwargs, propagate_errors=True)
    return energy
