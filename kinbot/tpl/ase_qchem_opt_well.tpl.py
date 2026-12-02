import numpy as np
from ase import Atoms
from ase.db import connect

from kinbot.ase_modules.calculators.qchem import QChem, scratch_id
from kinbot import reader_qchem
from kinbot.utils import iowait

db = connect('{working_dir}/kinbot.db')
label = '{label}'
logfile = label + '.out'
scratch = scratch_id(label) + '.sv'
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
if len(mol) == 1:
    kwargs['jobtype'] = 'sp'
mol.calc = QChem(**kwargs)
mol.calc.command = f'{qc_command} -nt {ppn} -save PREFIX.inp PREFIX.out {{scratch}}'

try:
    try:
        energy = mol.get_potential_energy()
    except RuntimeError:
        mol.positions = reader_qchem.read_geom(logfile, mol)
        energy = mol.get_potential_energy()
    iowait(logfile, 'qchem')

    if len(mol) == 1:
        frequencies, zpe = np.array([]), 0.
    else:
        mol.positions = reader_qchem.read_geom(logfile, mol)
        kwargs['jobtype'] = 'freq'
        kwargs['xc_grid'] = '3'
        kwargs['label'] = label + '_freq'
        mol.calc = QChem(**kwargs)
        mol.calc.command = f'{qc_command} -nt {ppn} PREFIX.inp PREFIX.out {{scratch}}'
        mol.get_potential_energy()
        freq_file = label + '_freq.out'
        iowait(freq_file, 'qchem')
        frequencies, zpe = reader_qchem.read_harmonics(freq_file, mol)
        with open(freq_file, 'a') as handle:
            handle.write('done\n')
    data = {{'status': 'normal', 'energy': energy, 'frequencies': frequencies, 'zpe': zpe}}
except (RuntimeError, OSError, ValueError, IndexError) as error:
    print(f'{{label}}: {{error}}')
    data = {{'status': 'error'}}
db.write(mol, name=label, data=data)
with open(logfile, 'a') as handle:
    handle.write('done\n')
