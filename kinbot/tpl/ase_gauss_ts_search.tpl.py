from ase import Atoms
from ase.db import connect
import numpy as np

from kinbot.ase_modules.calculators.gaussian import Gaussian
from kinbot import reader_gauss
from kinbot.utils import gaussian_normal_termination, iowait

db = connect('{working_dir}/kinbot.db')
label = '{label}'
logfile = '{label}.log'

scan = {scan}
mol = Atoms(symbols={atom}, positions={geom})

kwargs = {kwargs}
Gaussian.command = '{qc_command} < PREFIX.com > PREFIX.log'
calc = Gaussian(**kwargs)
mol.calc = calc

try:
    e = mol.get_potential_energy()
    iowait(logfile, 'gauss')
    if scan and not gaussian_normal_termination(logfile):
        raise ValueError('Gaussian did not finish the constrained optimization.')
    geom = reader_gauss.read_geom(logfile, mol, keep_input=not scan)
    if not np.isfinite(e) or not np.all(np.isfinite(geom)) or (
            len(mol) > 1 and np.all(geom == geom[0])):
        raise ValueError('Missing scan geometry or energy.')
except (RuntimeError, OSError, IndexError, ValueError):
    if scan:
        db.write(mol, name=label, data={{'status': 'error'}})
    else:
        # The next constrained guess can use the last geometry without an energy.
        mol.positions = reader_gauss.read_geom(logfile, mol, keep_input=True)
        db.write(mol, name=label, data={{'status': 'normal'}})
else:
    mol.positions = geom
    db.write(mol, name=label, data={{'energy': e, 'status': 'normal'}})

with open(logfile, 'a') as f:
    f.write('done\n')
