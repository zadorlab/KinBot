from pathlib import Path

from ase import Atoms
from ase.db import connect
from ase.io import read, write
from sella import IRC

from kinbot.ase_modules.calculators.{code} import {Code}
from kinbot.frequencies import profile_vibrations
from kinbot.modify_geom import valid_geometry
from kinbot.optimization import attach, checked_energy, file_label, run_sella

db = connect('{working_dir}/kinbot.db')
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
prod_kwargs = {prod_kwargs}
label = file_label({Code}, '{label}', '{working_dir}')
direction = {{'F': 'forward', 'R': 'reverse'}}[label[-1]]


def save(suffix, **data):
    db.write(mol, name='{label}' + suffix, data=data)
    with open(label + suffix + '_sella.log', 'a') as handle:
        handle.write('done\n')


try:
    with attach(mol, {Code}, kwargs):
        irc = IRC(mol, trajectory=label + '.traj', dx=.1, eta=1e-4, gamma=0,
                  logfile=label + '_sella.log', keep_going=True)
        data = dict(irc_completed=False, irc_accepted_points=0)
        try:
            # ASE yields the initial saddle too. Only completed steps are endpoints.
            for completed in irc.irun(fmax=.01, steps={irc_maxpoints}, direction=direction):
                if not irc.nsteps:
                    continue
                if not valid_geometry(mol.positions, len(mol), .3):
                    raise ValueError('Invalid IRC geometry')
                last = mol.get_positions()
                data.update(irc_completed=bool(completed), irc_accepted_points=irc.nsteps)
        except (RuntimeError, ValueError) as error:
            if not data['irc_accepted_points']:
                raise
            data.update(irc_completed=False, reason=str(error))
        if not data['irc_accepted_points']:
            raise ValueError('IRC produced no usable step')
        mol.positions = last
        if Path(label + '.traj').is_file():
            write(label + '.xyz', read(label + '.traj', index=':'))
        if data['irc_completed']:
            data['energy'] = checked_energy(mol)
except Exception as error:
    save('', status='error', reason=str(error), irc_completed=False, irc_accepted_points=0)
else:
    save('', status='normal', **data)
    name = label + '_prod'
    try:
        with attach(mol, {Code}, prod_kwargs):
            if not run_sella(mol, name, {sella_kwargs}, fmax={fmax}, steps={steps}, retry=True):
                raise RuntimeError('Endpoint optimization reached step limit')
            data = dict(energy=checked_energy(mol))
            if {bimol}:
                freq, zpe, hess = profile_vibrations(mol, name, '{frequency_mode}')
                if freq is None:
                    raise ValueError('Frequency calculation failed')
                data.update(frequencies=freq, zpe=zpe, hess=hess)
            if Path(name + '.traj').is_file():
                write(name + '.xyz', read(name + '.traj', index=':'))
    except Exception as error:
        save('_prod', status='error', reason=str(error))
    else:
        save('_prod', status='normal', **data)
