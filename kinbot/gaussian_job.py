"""Shared Gaussian well, saddle, scan and IRC worker."""
from contextlib import ExitStack
from pathlib import Path
from shutil import copy2
from tempfile import TemporaryDirectory

import numpy as np

from kinbot import reader_gauss as native
from kinbot.ase_modules.calculators import gaussian
from kinbot.ase_modules.io.gaussian import SCFFailure
from kinbot.modify_geom import valid_geometry
from kinbot import utils


def _evaluate(mol, label, params, path, frequencies, endpoint, ts_checkpoint):
    logfile = label + '.log'
    for attempt in (1, 2):
        mol.calc = gaussian.Gaussian(**params)
        if ts_checkpoint is not None:
            mol.calc.irc_checkpoint = ts_checkpoint
            if attempt > 1:
                copy2(ts_checkpoint, gaussian.checkpoint_path(Path(logfile), params))
        before = gaussian.log_stamp(Path(logfile))
        failure = None
        try:
            energy = mol.get_potential_energy()
        except (RuntimeError, ValueError, IndexError, OSError) as error:
            if not path and not isinstance(error, RuntimeError):
                raise
            failure = error
            energy = None
        saved = mol.calc.scf_failed_log if path else None
        if gaussian.log_stamp(Path(logfile)) in (None, before):
            if not saved:
                raise RuntimeError('Gaussian produced no new output')
            logfile, saved, energy = saved, None, None
        else:
            utils.iowait(logfile, 'gauss')
        if energy is not None and (not np.isfinite(energy)
                                   or not utils.gaussian_normal_termination(logfile)):
            energy = None
        if path:
            _, points, _, _ = native.read_all_irc_geoms(logfile)
            # A failed SCF rerun may have advanced along a different path.
            if saved and (energy is None or points is None):
                _, first, _, _ = native.read_all_irc_geoms(saved)
                if first is not None:
                    logfile, points, energy = saved, first, None
            if points is not None:
                if not valid_geometry(points[-1], len(mol), .3):
                    raise ValueError('Invalid IRC endpoint')
                mol.positions = points[-1]
                native.write_irc_trajectory(logfile, label + '.xyz')
                result = dict(irc_completed=energy is not None, irc_accepted_points=len(points))
                if energy is not None:
                    result['energy'] = energy
                else:
                    mol.calc = None
                return result
            if isinstance(failure, SCFFailure):
                raise failure
            ending = utils.tail(logfile, 20).lower()
            if 'corrector' not in ending or 'invalid step size' in ending:
                raise ValueError('No accepted IRC point')
            next_params = native.irc_retry_kwargs(params)
        elif energy is not None:
            mol.positions, final = native.read_geom(
                logfile, mol, max2frag=endpoint, keep_input=endpoint, with_status=True,
                charge=params.get('charge'), mult=params.get('mult'))
            if not valid_geometry(mol.positions, len(mol), .3):
                raise ValueError('Missing Gaussian geometry')
            if endpoint and not final:
                raise ValueError('Recovered geometry for fragment identification only')
            data = dict(energy=energy)
            if frequencies and len(mol) == 1:
                data.update(frequencies=np.array([]), zpe=0.)
            elif frequencies:
                zpe = native.read_zpe(logfile)
                freq = np.asarray(native.read_freq(logfile, mol.symbols))
                data.update(frequencies=freq, zpe=zpe)
            return data
        else:
            restart = native.read_geom(logfile, mol, max2frag=endpoint, keep_input=True,
                                        charge=params.get('charge'), mult=params.get('mult'))
            if valid_geometry(restart, len(mol), .3):
                mol.positions = restart
            if isinstance(failure, SCFFailure):
                raise failure
            next_params = native.correct_kwargs(logfile, params)

        if attempt == 2 or next_params == params:
            break
        archive = label + ('.irc_attempt1' if path else '.opt_attempt1')
        suffixes = ('.log', '.com', '.chk')
        if any(Path(archive + suffix).exists() for suffix in suffixes):
            break
        for suffix in suffixes:
            if Path(label + suffix).is_file():
                copy2(label + suffix, archive + suffix)
        params = next_params
    raise RuntimeError('No accepted IRC point' if path else 'Gaussian optimization failed')


def run(db, mol, label, params, *, path=False, frequencies=True, endpoint=False):
    try:
        with ExitStack() as stack:
            ts_checkpoint = None
            if path:
                checkpoint = gaussian.checkpoint_path(Path(label + '.log'), params)
                if checkpoint.is_file():
                    folder = stack.enter_context(TemporaryDirectory(dir=checkpoint.parent))
                    ts_checkpoint = copy2(checkpoint, folder)
            data = _evaluate(mol, label, params, path, frequencies, endpoint, ts_checkpoint)
        if not all(np.isfinite(value).all() for value in data.values()):
            raise ValueError('Nonfinite Gaussian output')
        data['status'] = 'normal'
    except (RuntimeError, ValueError, IndexError, OSError) as error:
        mol.calc = None  # ASE must not persist results from a rejected geometry.
        data = dict(status='error', reason=str(error))
        if path:
            data.update(irc_completed=False, irc_accepted_points=0)
    db.write(mol, name=label, data=data)
    with open(label + '.log', 'a') as handle:
        handle.write('\ndone\n')
    return data['status'] == 'normal'
