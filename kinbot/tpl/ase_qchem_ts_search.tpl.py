import os
from pathlib import Path

from ase import Atoms
from kinbot.ase_modules.calculators.qchem import QChem, scratch_id
from ase.db import connect

from kinbot import reader_qchem
from kinbot.utils import iowait

db = connect('{working_dir}/kinbot.db')
label = '{label}'
logfile = '{label}.out'

scan = {scan}
mol = Atoms(symbols={atom}, positions={geom})

kwargs = {kwargs}
scratch = scratch_id(label) + '.sv'
# A run started before path-specific scratch names has no orbitals here yet.
if {auto_read_guess} and kwargs.get('scf_guess') == 'read':
    if not any(Path(root, scratch).is_dir() for root in
               (os.environ.get('QCSCRATCH'), os.environ.get('QCLOCALSCR')) if root):
        kwargs.pop('scf_guess')
command = f'{qc_command} -nt {ppn} -save PREFIX.inp PREFIX.out {{scratch}}'
mol.calc = QChem(**kwargs)
mol.calc.command = command
try:
    try:
        energy = mol.get_potential_energy()
        iowait(logfile, 'qchem')
        mol.positions = reader_qchem.read_geom(logfile, mol)
    except RuntimeError:
        if scan:
            raise
        # An intermediate guess can advance from a partial optimization geometry.
        mol.positions = reader_qchem.read_geom(logfile, mol)
        kwargs['jobtype'] = 'sp'
        mol.calc = QChem(**kwargs)
        mol.calc.command = command
        energy = mol.get_potential_energy()
        iowait(logfile, 'qchem')
    data = {{'status': 'normal', 'energy': energy}}
except (RuntimeError, OSError, ValueError, IndexError) as error:
    print(f'{{label}}: {{error}}')
    data = {{'status': 'error'}}
db.write(mol, name=label, data=data)
with open(logfile, 'a') as f:
    f.write('done\n')
