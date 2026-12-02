from ase import Atoms
from ase.db import connect

from kinbot.ase_modules.calculators.qchem import QChem
from kinbot import reader_qchem
from kinbot.utils import iowait

db = connect('{working_dir}/kinbot.db')
label = '{label}'
logfile = label + '.out'
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
command = '{qc_command} -nt {ppn} PREFIX.inp PREFIX.out'
mol.calc = QChem(**kwargs)
mol.calc.command = command

try:
    try:
        energy = mol.get_potential_energy()
    except RuntimeError:
        mol.positions = reader_qchem.read_geom(logfile, mol)
        energy = mol.get_potential_energy()
    iowait(logfile, 'qchem')
    mol.positions = reader_qchem.read_geom(logfile, mol)

    kwargs['jobtype'] = 'freq'
    kwargs['xc_grid'] = '3'
    kwargs['label'] = label + '_freq'
    mol.calc = QChem(**kwargs)
    mol.calc.command = command
    try:
        mol.get_potential_energy()
    except RuntimeError:
        mol.get_potential_energy()
    freq_file = label + '_freq.out'
    iowait(freq_file, 'qchem')
    frequencies, zpe = reader_qchem.read_harmonics(freq_file, mol)
    data = {{'status': 'normal', 'energy': energy, 'frequencies': frequencies, 'zpe': zpe}}
    with open(freq_file, 'a') as handle:
        handle.write('done\n')
except (RuntimeError, OSError, ValueError, IndexError) as error:
    print(f'{{label}}: {{error}}')
    data = {{'status': 'error'}}
db.write(mol, name=label, data=data)
with open(logfile, 'a') as handle:
    handle.write('done\n')
