import os
import pickle

import numpy as np
from ase import Atoms

from fairchem.core import FAIRChemCalculator
from kinbot.fairchem_utils import load_predictor, constrained_ts_step, remaining_reverse_steps

if os.path.isfile('{label}_sella.log'):
    os.remove('{label}_sella.log')
if os.path.isfile('{label}.pkl'):
    os.remove('{label}.pkl')

# molecule
mol = Atoms(symbols={atom},
            positions={geom})
kwargs = {kwargs}
mol.info.update({{"charge": kwargs['charge'], "spin": kwargs['mult']}})
reverse = {reverse}
search_from_product = {search_from_product}
try:
    mol.calc = FAIRChemCalculator(load_predictor('{fc_model_path}', '{fc_device}', compile_model={fc_compile}), task_name='{fc_task_name}')
    energy = constrained_ts_step(mol, {fix}, '{label}', {sella_kwargs}, propagate_errors=search_from_product)
    if reverse:
        energy = remaining_reverse_steps(mol, reverse, '{label}', {sella_kwargs})
    data = {{'energy': energy, 'status': 'normal'}}
except Exception as error:
    if not search_from_product:
        raise
    import traceback
    traceback.print_exc()
    data = {{'status': 'error', 'reason': str(error)}}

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
    f.write('am1\ndone\n')  # is am1 is there, it'll be deleted on restart
