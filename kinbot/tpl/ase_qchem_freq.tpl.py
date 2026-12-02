"""Frequency-only recovery at the selected geometry; no optimization."""
from ase import Atoms
from kinbot.ase_modules.calculators.qchem import QChem
from ase.db import connect
from kinbot import reader_qchem
from kinbot.utils import iowait

db = connect('{working_dir}/kinbot.db')
label = '{label}'
mol = Atoms(symbols={atom}, positions={geom})
calc = QChem(**{kwargs})
calc.command = '{qc_command} -nt {ppn} PREFIX.inp PREFIX.out'
mol.calc = calc
try:
    energy = mol.get_potential_energy()
    iowait(label + '_freq.out', 'qchem')
    freq, zpe = reader_qchem.read_harmonics(label + '_freq.out', mol)
    data = {{'energy': energy, 'frequencies': freq,
             'zpe': zpe, 'status': 'normal'}}
except (RuntimeError, OSError, ValueError, IndexError) as error:
    print(f'{{label}}: {{error}}')
    data = {{'status': 'error'}}
db.write(mol, name=label, data=data)
with open(label + '.out', 'a') as handle:
    handle.write('done\n')
