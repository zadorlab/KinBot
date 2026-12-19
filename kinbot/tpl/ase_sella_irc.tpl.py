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


def save(name, **data):
    db.write(mol, name='{label}' + name[len(label):], data=data)
    with open(name + '_sella.log', 'a') as handle:
        handle.write('done\n')


try:
    with attach(mol, {Code}, kwargs):
        irc = IRC(mol, trajectory=label + '.traj', dx=.1, eta=1e-4, gamma=0,
                  logfile=label + '_sella.log', keep_going=True)
        completed = irc.run(fmax=.01, steps={irc_maxpoints}, direction=direction)
        if irc.nsteps < 1 or not valid_geometry(mol.positions, len(mol), .3):
            raise ValueError('IRC produced no usable step')
        if Path(label + '.traj').is_file():
            write(label + '.xyz', read(label + '.traj', index=':'))
        data = dict(irc_completed=bool(completed), irc_accepted_points=irc.nsteps)
        if completed:
            data['energy'] = checked_energy(mol)
except Exception as error:
    save(label, status='error', reason=str(error))
else:
    save(label, status='normal', **data)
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
        save(name, status='error', reason=str(error))
    else:
        save(name, status='normal', **data)
