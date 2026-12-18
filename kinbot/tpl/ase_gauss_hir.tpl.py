from ase import Atoms
from ase.db import connect
from kinbot.ase_modules.calculators.gaussian import Gaussian
from kinbot.gaussian_job import run

db = connect('{working_dir}/kinbot.db')
mol = Atoms(symbols={atom}, positions={geom})
Gaussian.command = '{qc_command} < PREFIX.com > PREFIX.log'
kwargs = {kwargs}
run(db, mol, '{label}', kwargs, frequencies=False)
