"""Shared calculator and constrained optimization setup for Sella workers."""
from contextlib import contextmanager
import logging
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

logger = logging.getLogger('KinBot')


def file_label(cls, job, workdir):
    """Staged ORCA scripts write local files while the database keeps the full job name."""
    if cls.__name__ == 'ORCA' and Path.cwd() != Path(workdir).resolve():
        return Path(job).name
    return job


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


@contextmanager
def attach(mol, cls, kwargs):
    """Keep the fixed-name ORCA files private to this worker."""
    if cls.__name__ == 'ORCA':
        with TemporaryDirectory(dir=Path.cwd(), prefix='orca-') as directory:
            mol.calc = calculator(cls, dict(kwargs, directory=directory))
            yield
    else:
        mol.calc = calculator(cls, kwargs)
        yield


def checked_energy(mol):
    """Reject unusable coordinates before requesting the final energy."""
    from kinbot.modify_geom import valid_geometry

    if not valid_geometry(mol.positions, len(mol), .3):
        raise ValueError('Invalid optimizer geometry')
    energy = mol.get_potential_energy()
    if not np.isfinite(energy):
        raise ValueError('Nonfinite optimizer energy')
    return energy


def run_sella(mol, label, settings, *, fmax, steps, order=0, constraints=None, retry=False):
    """Rebuild the optimizer in the other coordinates once for rings and IRC products."""
    from sella import Sella
    from kinbot.ase_modules.io.gaussian import SCFFailure

    settings = settings.copy()
    internal = settings.pop('internal', False) and len(mol) >= 5
    for attempt in range(1 + retry):
        try:
            opt = Sella(mol, order=order, constraints=constraints, internal=internal,
                        trajectory=label + '.traj', logfile=label + '_sella.log', **settings)
            if opt.run(fmax=fmax, steps=steps):
                return True
        except SCFFailure:
            raise
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            if not retry or attempt:
                raise
        if retry and not attempt:
            internal = not internal
            logger.warning('%s: retrying in %s coordinates', label,
                           'internal' if internal else 'Cartesian')
    return False


def constrained(db, mol, job, cls, kwargs, settings, fixed, *, changes=(), order=0,
                fmax=.1, steps=100, partial=False, export=False, retry=False, workdir='.'):
    """Intermediate scan and TS guesses may be partial. Measured rotors must converge."""
    from ase.io import read, write
    from sella import Constraints

    label = file_label(cls, job, workdir)
    try:
        with attach(mol, cls, kwargs):
            mol.calc.label = label
            const = Constraints(mol)
            apply = {2: const.fix_bond, 3: const.fix_angle, 4: const.fix_dihedral}
            for indices in fixed:
                apply[len(indices)](indices)
            for *indices, target in changes:
                const.fix_dihedral([i - 1 for i in indices], target=target)
            converged = run_sella(mol, label, settings, order=order, constraints=const,
                                  fmax=fmax, steps=steps, retry=retry)
            if export and Path(label + '.traj').is_file():
                write(label + '.xyz', read(label + '.traj', index=':'))
            if not converged and not partial:
                raise RuntimeError('Constrained optimization failed at step limit')
            data = dict(status='normal', energy=checked_energy(mol), converged=converged)
    except Exception as error:
        data = dict(status='error', reason=str(error))
    db.write(mol, name=job, data=data)
    with open(label + '_sella.log', 'a') as handle:
        handle.write('done\n')
