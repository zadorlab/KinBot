from pathlib import Path

from ase import Atoms
from ase.db import connect
from ase.io import read, write

from kinbot.ase_modules.calculators.{code} import {Code}
from kinbot.frequencies import profile_vibrations
from kinbot.optimization import attach, checked_energy, file_label, follow_irc, run_sella

db = connect('{working_dir}/kinbot.db')
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
prod_kwargs = {prod_kwargs}
label = file_label({Code}, '{label}', '{working_dir}')


def save(suffix, **data):
    db.write(mol, name='{label}' + suffix, data=data)
    with open(label + suffix + '_sella.log', 'a') as handle:
        handle.write('done\n')


try:
    with attach(mol, {Code}, kwargs):
        data = follow_irc(mol, label, {irc_maxpoints})
except Exception as error:
    save('', status='error', reason=str(error) or type(error).__name__,
         irc_completed=False, irc_accepted_points=0)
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
