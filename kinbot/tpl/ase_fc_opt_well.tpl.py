import os
import sys
import pickle
import shutil

import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.optimize import BFGS
from sella import Sella

from fairchem.core import FAIRChemCalculator
from kinbot.fairchem_utils import load_predictor, h2_cation_reference, uma_model
from kinbot.frequencies import calc_vibrations
from kinbot.utils import sella_freq_check

if os.path.isfile('{label}_sella.log'):
    os.remove('{label}_sella.log')
if os.path.isfile('{label}.pkl'):
    os.remove('{label}.pkl')

# molecule
mol = Atoms(symbols={atom},
            positions={geom})
kwargs = {kwargs}
mol.info.update({{"charge": kwargs['charge'], "spin": kwargs['mult']}})
mol.calc = FAIRChemCalculator(load_predictor('{fc_model_path}', '{fc_device}', compile_model={fc_compile}), task_name='{fc_task_name}')
freqs = []

# this will change if success
data = {{'status': 'error'}}

# UMA's isolated H2+ minimum gives the wrong ionization energy and bond length.
# The correction is confined to that fragment; larger systems keep UMA forces.
if {order} == 0:
    try:
        reference = h2_cation_reference(mol, '{label}', '{fc_model_path}', {fmax}, {steps})
    except RuntimeError as error:
        with open('{label}_sella.log', 'a') as f:
            f.write(str(error) + '\n')
        reference = data
    if reference is not None:
        mol_pkl = {{'sym': mol.symbols, 'pos': mol.positions,
                    'calc': 'fairchemcalculator', 'name': '{label}', 'data': reference}}
        with open('{label}.pkl', 'wb') as f:
            pickle.dump(mol_pkl, f)
        mol.calc = None
        write('{label}.xyz', mol, format='xyz')
        write('{label}.traj', mol)
        with open('{label}_sella.log', 'a') as f:
            if reference['status'] == 'normal':
                f.write('Isolated H2+ uses fixed spectroscopic properties and the '
                        'neutral UMA H2 reference + 15.42593 eV including ZPE.\n')
            f.write('done\n')
        sys.exit(0)

# For monoatomic wells, just calculate the energy and exit. 
if len(mol) == 1:
    try:
        e = mol.get_potential_energy()
        del mol.calc.results['forces']
        data={{'energy': e,
               'charge': kwargs['charge'], 'multiplicity': kwargs['mult'],
               'atomic_energy_evaluated': True,
               'frequencies': np.array([]),
               'zpe': 0.0,
               'hess': np.zeros([3, 3]),
               'status': 'normal'}}
    except (ValueError, RuntimeError) as error:
        # UMA has no atomic reference for some otherwise valid charge states.
        # Report the failed calculation so product selection can proceed with
        # other states instead of repeatedly submitting an unfinished worker.
        data={{'status': 'error', 'reason': str(error)}}
        with open('{label}_sella.log', 'a') as f:
            f.write('Atomic energy evaluation failed: ' + str(error) + '\n')
    if {bimol}:
        data.update(backend='fc', method='{fc_model_path}', basis=None)
    mol_pkl = {{'sym': mol.symbols,
                'pos': mol.positions,
                'calc': 'fairchemcalculator',
                'name': '{label}',
                'data': data}}
    with open('{label}.pkl', 'wb') as f:
        pickle.dump(mol_pkl, f)
    with open('{label}_sella.log', 'a') as f:
        f.write('Sella optimization is not needed for atoms.\ndone\n')
    sys.exit(0)

# sella
sella_kwargs = {sella_kwargs}
fmax = {fmax}
steps = {steps}
if len(mol.symbols) > 2 and not ('{optimizer}' == 'bfgs' and {order} == 0):
    if sella_kwargs['internal'] == True and len(mol.symbols) < 5:
        sella_kwargs['internal'] = False
    opt = Sella(mol, 
                order={order}, 
                trajectory='{label}.traj', 
                logfile='{label}_sella.log',
                **sella_kwargs)
else:
    opt = BFGS(mol, 
               trajectory='{label}.traj',
               logfile='{label}_sella.log')

#run
try:
    converged = opt.run(fmax=fmax, steps=steps)
except:
    converged = False
e = mol.get_potential_energy()
del mol.calc.results['forces']
traj = read('{label}.traj', index=':')
write('{label}.xyz', traj, format='xyz')

if converged:
    freqs, zpe, hessian = calc_vibrations(mol, '{label}')
    if sella_freq_check(freqs, {order}):
        data={{'energy': e,
               'frequencies': freqs,
               'zpe': zpe,
               'hess': hessian,
               'status': 'normal'}}
    else:
        with open('{label}_sella.log', 'a') as f:
            f.write('Converged but frequency check failed (order={order}); frequencies (cm-1):\n')
            f.write(str(list(freqs)) + '\n')
elif len(mol.symbols) > 2 and (not converged) and '{optimizer}' != 'bfgs':
    mol.positions = {geom}
    sella_kwargs['internal'] = 1 - sella_kwargs['internal']
    opt = Sella(mol,
        order={order},
        trajectory='{label}.traj',
        logfile='{label}_sella.log',
        **sella_kwargs)
    try:
        converged = opt.run(fmax=fmax, steps=steps)
    except RuntimeError:
        converged = False
    e = mol.get_potential_energy()
    del mol.calc.results['forces']
    traj = read('{label}.traj', index=':')
    write('{label}.xyz', traj, format='xyz')
    if converged:
        freqs, zpe, hessian = calc_vibrations(mol, '{label}')
        if sella_freq_check(freqs, {order}):
            data={{'energy': e,
                   'frequencies': freqs,
                   'zpe': zpe,
                   'hess': hessian,
                   'status': 'normal'}}
        else:
            with open('{label}_sella.log', 'a') as f:
                f.write('Converged but frequency check failed (order={order}); frequencies (cm-1):\n')
                f.write(str(list(freqs)) + '\n')

if mol.get_chemical_symbols() == ['H', 'H']:
    # Explicit state/model metadata distinguish corrected H2+ and neutral H2
    # from the old UMA result when conformer files are read on restart.
    data.update(charge=kwargs['charge'], multiplicity=kwargs['mult'],
                uma_model=uma_model('{fc_model_path}', mol.calc))

if {bimol}:
    data.update(backend='fc', method='{fc_model_path}', basis=None)
    data.update(converged=bool(converged),
                frequencies=[] if freqs is None else freqs)
    if data['status'] != 'normal':
        data['error'] = ('Frequency check failed (order={order}).' if converged
                         else 'Optimization did not converge (order={order}).')
mol_pkl = {{'sym': mol.symbols,
            'pos': mol.positions,
            'calc': 'fairchemcalculator',
            'name': '{label}',
            'data': data}}
with open('{label}.pkl', 'wb') as f:
    pickle.dump(mol_pkl, f)

if os.path.isdir('{label}_vib'):
    # Keep the imaginary mode of a saddle: the L2 comparison reads it.
    if os.path.exists(os.path.join('{label}_vib', 'vib.xyz')):
        shutil.copy2(os.path.join('{label}_vib', 'vib.xyz'), '{label}_vib.xyz')
    shutil.rmtree('{label}_vib')

with open('{label}_sella.log', 'a') as f:
    f.write('done\n')
