"""Extend a spent ASE step budget without resetting its optimizer or Hessian."""
from collections import deque
import logging
import os
from pathlib import Path

import numpy as np

logger = logging.getLogger('KinBot')


def _monitor(opt, fmax):
    """Detect sustained Cartesian minimum oscillation using evaluated gradients only."""
    from sella import Sella
    from sella.peswrapper import PES

    if (not isinstance(Sella, type) or not isinstance(opt, Sella) or getattr(opt, 'ord', None) != 0
            or type(opt.pes) is not PES or opt.atoms.constraints
            or getattr(opt, 'user_constraints', None) is not None
            or any(opt.pes.cons.internals.get(k) for k in ('bonds', 'angles', 'dihedrals', 'other'))):
        return
    history = deque(maxlen=12)
    changes = 0
    last = None

    def check():
        nonlocal changes, last
        grad = opt.pes.curr.get('g')
        if last == opt.nsteps or grad is None or opt.rho is None:
            return
        last = opt.nsteps
        force = np.linalg.norm(np.asarray(grad).reshape(-1, 3), axis=1).max()
        if not np.isfinite(force) or force <= fmax or opt.delta > 1.01 * opt.delta_min:
            history.clear()
            return
        history.append((np.ravel(grad).copy(), force, opt.rho))
        if len(history) < history.maxlen or not _cycle(history):
            return
        if changes >= 2:
            raise RuntimeError('Sella minimum still cycling at its trust-radius floor')
        logger.warning('Repeated Cartesian reversals at step %d, reducing floor %g by 10',
                       last, opt.delta_min)
        history.clear()
        changes += 1
        opt.delta_min /= 10
        opt.delta = min(opt.delta, opt.delta_min)
    opt.attach(check)


def _cycle(history):
    gradients, forces, ratios = zip(*history)
    g = np.stack(gradients)
    norms = np.linalg.norm(g, axis=1)
    return (min(forces[6:]) >= .9 * min(forces[:6]) and sum(r < 0 for r in ratios) >= 3
            and np.sum((g[:-1] * g[1:]).sum(axis=1) < -.8 * norms[:-1] * norms[1:]) >= 3
            and any(np.all(np.linalg.norm(g[p:] - g[:-p], axis=1) <= .05 * norms[p:])
                    for p in (2, 3, 4)))


def optimize(opt, *, fmax, steps):
    """Continue only a clean iteration limit. Preserve exceptions and force tolerance."""
    retries = int(os.environ.get('KINBOT_OPTIMIZATION_STEP_RETRIES', 1))
    if not 0 <= retries <= 2 or steps < 1:
        raise ValueError('Expected positive steps and zero to two step extensions')
    _monitor(opt, fmax)
    for attempt in range(retries + 1):
        start = getattr(opt, 'nsteps', 0)
        if opt.run(fmax=fmax, steps=steps):
            return True
        if getattr(opt, 'nsteps', 0) - start != steps or attempt == retries:
            return False
        logger.warning('Step limit %d reached at step %d. Continuing at fmax=%g',
                       steps, start + steps, fmax)


def calculator(cls, kwargs):
    """Configure the profile for energy and gradient evaluation in one call."""
    from kinbot.ase_modules.calculators import gaussian
    if cls.__name__ == 'ORCA':
        from kinbot.ase_modules.calculators.orca import OrcaProfile
        kwargs = dict(kwargs, profile=OrcaProfile(command=kwargs['profile']))
    calc = cls(**kwargs)
    if cls is gaussian.Gaussian:
        calc.optimizer_forces = True
    return calc


def checked_energy(mol):
    """Reject unusable coordinates before requesting the final energy."""
    from kinbot.modify_geom import valid_geometry

    if not valid_geometry(mol.positions, len(mol), .3):
        raise ValueError('Invalid optimizer geometry')
    energy = mol.get_potential_energy()
    if not np.isfinite(energy):
        raise ValueError('Nonfinite optimizer energy')
    return energy


def constrained(db, mol, label, cls, kwargs, settings, fixed, *, changes=(), order=0,
                fmax=.1, steps=100, partial=False, export=False):
    """A constrained TS guess may be partial. A measured rotor or scan must converge."""
    from ase.io import read, write
    from sella import Constraints, Sella

    log = label + '_sella.log'
    try:
        mol.calc = calculator(cls, kwargs)
        mol.calc.label = label
        const = Constraints(mol)
        apply = {2: const.fix_bond, 3: const.fix_angle, 4: const.fix_dihedral}
        for indices in fixed:
            apply[len(indices)](indices)
        for *indices, target in changes:
            const.fix_dihedral([i - 1 for i in indices], target=target)
        if len(mol) < 5:
            settings['internal'] = False
        opt = Sella(mol, order=order, constraints=const,
                    trajectory=label + '.traj', logfile=log, **settings)
        if partial:
            converged = opt.run(fmax=fmax, steps=steps)
        else:
            converged = optimize(opt, fmax=fmax, steps=steps)
        if export and Path(label + '.traj').is_file():
            write(label + '.xyz', read(label + '.traj', index=':'))
        if not converged and not partial:
            raise RuntimeError('Constrained optimization failed at step limit')
        data = dict(status='normal', energy=checked_energy(mol), converged=bool(converged))
    except Exception as error:
        data = dict(status='error', reason=str(error))
    db.write(mol, name=label, data=data)
    with open(log, 'a') as handle:
        handle.write('done\n')
