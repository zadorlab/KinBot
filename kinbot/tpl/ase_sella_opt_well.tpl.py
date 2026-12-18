import sys
from pathlib import Path
from shutil import copy2

import numpy as np
from ase import Atoms
from ase.db import connect
from ase.io import read, write
from ase.optimize import BFGS
from sella import Sella

from kinbot.ase_modules.calculators.{code} import {Code}
from kinbot.frequencies import checked_frequencies, profile_vibrations
from kinbot.optimization import calculator, checked_energy, optimize

db = connect('{working_dir}/kinbot.db')
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
label = '{label}'
log = label + '_sella.log'
order = {order}
try:
    mol.calc = calculator({Code}, kwargs)
    if len(mol) == 1:
        data = dict(energy=checked_energy(mol), frequencies=[], zpe=0.,
                    hess=np.zeros((3, 3)), status='normal')
    else:
        mol.calc.label = label
        if '{Code}' == 'Gaussian' and kwargs.get('chk'):
            mol.get_forces()
        settings = {sella_kwargs}
        if len(mol) < 5:
            settings['internal'] = False
        if order == 0 and (len(mol) == 2 or '{optimizer}' == 'bfgs'):
            opt = BFGS(mol, trajectory=label + '.traj', logfile=log)
        else:
            opt = Sella(mol, order=order, trajectory=label + '.traj', logfile=log, **settings)
        if not optimize(opt, fmax={fmax}, steps={steps}):
            raise RuntimeError('Optimizer reached step limit')
        energy = checked_energy(mol)
        if Path(label + '.traj').is_file():
            write(label + '.xyz', read(label + '.traj', index=':'))
        freq, zpe, hess = profile_vibrations(mol, label, '{frequency_mode}')
        values = checked_frequencies(len(mol), freq, zpe)
        if (not order <= np.count_nonzero(values < 0) <= order + 1
                or np.count_nonzero(values < -50) > order):
            raise ValueError('Unusable spectrum for stationary point')
        modes = Path(label + '_vib/vib.xyz')
        if '{frequency_mode}' != 'native_hessian' and modes.is_file():
            copy2(modes, label + '_vib.xyz')
        data = dict(energy=energy, frequencies=values, zpe=zpe, hess=hess, status='normal')
except Exception as error:
    print(f'{{label}}: {{error}}', file=sys.stderr)
    data = dict(status='error', reason=str(error))

db.write(mol, name=label, data=data)
with open(log, 'a') as handle:
    if len(mol) == 1:
        handle.write('Sella optimization is not needed for atoms.\n')
    handle.write('done\n')
