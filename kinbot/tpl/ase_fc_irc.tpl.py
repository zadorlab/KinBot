import os
import pickle
import shutil

from ase import Atoms
from ase.io import read, write

from sella import Sella

from fairchem.core import FAIRChemCalculator
from kinbot.fairchem_utils import load_predictor
from kinbot.frequencies import calc_vibrations
from kinbot.optimization import follow_irc


if os.path.isfile('{label}_sella.log'):
    os.remove('{label}_sella.log')

# molecule
mol = Atoms(symbols={atom},
            positions={geom})
kwargs = {kwargs}
mol.info.update({{"charge": kwargs['charge'], "spin": kwargs['mult']}})
mol.calc = FAIRChemCalculator(load_predictor('{fc_model_path}', '{fc_device}', compile_model={fc_compile}), task_name='{fc_task_name}')

try:
    data = follow_irc(mol, '{label}', {irc_maxpoints})
    data['status'] = 'normal'
except Exception as error:
    data = dict(status='error', reason=str(error) or type(error).__name__,
                irc_completed=False, irc_accepted_points=0)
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
    f.write('done\n')
if data['status'] == 'error':
    raise SystemExit

# product optimization
#prod_kwargs = {prod_kwargs}

# sella
sella_kwargs = {sella_kwargs}
opt = Sella(mol, 
            order=0, 
            trajectory='{label}_prod.traj', 
            logfile='{label}_prod_sella.log',
            **sella_kwargs)

if {bimol}:
    converged_opt = False
try:
    converged_opt = opt.run(fmax={fmax}, steps={steps})
except RuntimeError:
    pass
traj = read('{label}_prod.traj', index=':')
write('{label}_prod.xyz', traj, format='xyz')
e = mol.get_potential_energy()
del mol.calc.results['forces']
freqs, zpe, hessian = calc_vibrations(mol, '{label}_prod')

# product optimizations will not always converge, it's okay
data={{'energy': e, 
       'frequencies': freqs, 
       'zpe': zpe,
       'hess': hessian, 
       'status': 'normal'}}

if {bimol}:
    data.update(backend='fc', method='{fc_model_path}', basis=None,
                endpoint_converged=bool(converged_opt))
mol_pkl = {{'sym': mol.symbols,
            'pos': mol.positions,
            'calc': 'fairchemcalculator',
            'name': '{label}_prod',
            'data': data}}
with open('{label}_prod.pkl', 'wb') as f:
    pickle.dump(mol_pkl, f)

if os.path.isdir('{label}_prod_vib'):
    shutil.rmtree('{label}_prod_vib')

with open('{label}_prod_sella.log', 'a') as f:
    f.write('done\n')
