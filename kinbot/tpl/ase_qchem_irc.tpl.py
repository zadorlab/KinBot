import traceback
from pathlib import Path
from ase import Atoms
from kinbot.ase_modules.calculators.qchem import QChem, scratch_id
from ase.db import connect
from kinbot import reader_qchem
from kinbot.utils import iowait
from kinbot.molecular_symmetry import proper_rmsd

db = connect('{working_dir}/kinbot.db')
label = '{label}'
logfile = '{label}.out'

mol = Atoms(symbols={atom}, positions={geom})

kwargs = {kwargs}
calc = QChem(**dict(kwargs, label=label + '_freq'))
mol.calc = calc
scratch = scratch_id(label) + '.sv'
calc.command = f'{qc_command} -nt {ppn} -save PREFIX.inp PREFIX.out {{scratch}}'

success = False
try:
    mol.get_potential_energy()  # Compute the Hessian at the saddle.
    kwargs['jobtype'] = 'rpath'
    mol.calc = QChem(**kwargs)
    mol.calc.command = f'{qc_command} -nt {ppn} PREFIX.inp PREFIX.out {{scratch}}'
    # A failed launch must not recover coordinates from an earlier IRC.
    Path(logfile).unlink(missing_ok=True)
    data = {{'status': 'normal'}}
    try:
        e = mol.get_potential_energy()
        iowait(logfile, 'qchem')
    except RuntimeError:
        # A stopped IRC can still have moved far enough to identify this side.
        pass
    else:
        # The last energy can belong to the other side. Bimolecular rates use
        # the energy calculated below for each relaxed structure.
        if not {bimol}:
            data['energy'] = e
    path_geom = reader_qchem.read_geom(logfile, mol, irc=True, stop_at_irc_limit={bimol})
    # Q-Chem also prints the initial saddle before taking its first IRC step.
    if proper_rmsd(mol.positions, path_geom) <= 1.e-5:
        raise ValueError('The IRC has no geometry displaced from the saddle.')
    mol.positions = path_geom
    success = True
except (RuntimeError, OSError, ValueError, IndexError) as error:
    print(f'{{label}}: {{error}}')
    data = {{'status': 'error'}}
db.write(mol, name=label, data=data)

if success:
    with open(logfile, 'a') as f:
        f.write('done\n')
{endpoint_symmetry_breaking}    label = '{label}_prod'
    logfile = '{label}_prod.out'
    # start the product optimization
    prod_kwargs = {prod_kwargs}
    calc_prod = QChem(**prod_kwargs)
    calc_prod.command = '{qc_command} -nt {ppn} PREFIX.inp PREFIX.out'
    mol_prod = Atoms(symbols={atom}, positions=mol.positions)
    mol_prod.calc = calc_prod
    if {bimol}:
        # A complex needs the energy and harmonic properties of its optimized
        # endpoint before it can be compared with the separated fragments.
        try:
            e = mol_prod.get_potential_energy()
            iowait(logfile, 'qchem')
            mol_prod.positions = reader_qchem.read_geom(logfile, mol_prod)
            freq_kwargs = prod_kwargs.copy()
            freq_kwargs.update(jobtype='freq', label=label + '_freq', xc_grid='3')
            calc_freq = QChem(**freq_kwargs)
            calc_freq.command = '{qc_command} -nt {ppn} PREFIX.inp PREFIX.out'
            mol_prod.calc = calc_freq
            mol_prod.get_potential_energy()
            freq_file = label + '_freq.out'
            iowait(freq_file, 'qchem')
            frequencies, zpe = reader_qchem.read_harmonics(freq_file, mol_prod)
        except Exception:
            traceback.print_exc()
            db.write(mol_prod, name=label, data={{'status': 'error'}})
        else:
            db.write(mol_prod, name=label, data={{'energy': e, 'status': 'normal',
                'frequencies': frequencies, 'zpe': zpe}})
            with open(freq_file, 'a') as f:
                f.write('done\n')
    else:
        try:
            e = mol_prod.get_potential_energy()  # use the QChem optimizer
            iowait(logfile, 'qchem')
            mol_prod.positions = reader_qchem.read_geom(logfile, mol_prod)
            db.write(mol_prod, name=label, data={{'energy': e, 'status': 'normal'}})
        except (RuntimeError, OSError, ValueError, IndexError) as error:
            print(f'{{label}}: {{error}}')
            try:
                mol_prod.positions = reader_qchem.read_geom(logfile, mol_prod)
            except (OSError, ValueError, IndexError):
                pass
            db.write(mol_prod, name=label, data={{'status': 'error'}})
with open(logfile, 'a') as f:
    f.write('done\n')
