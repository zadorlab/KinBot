"""One stage of a barrierless search at the assigned theory level."""
import fcntl
import os
import pickle
import traceback
import numpy as np
from ase import Atoms
from kinbot.bimol import create_calculator, _json
from kinbot.bimol_association import run_worker
from kinbot.stationary_pt import StationaryPoint

label = '{label}'
payload = {payload}


def make_calculator(kwargs):
    return create_calculator('{l0_qc}', '{calculator_module}', '{calculator_class}',
        kwargs, '{qc_command}', {ppn}, '{model}', '{task}', '{device}',
        compile_model={fc_compile})


def calculate():
    data = {{'status': 'error'}}
    try:
        fragments = []
        for name, symbols, geometries, charge, spin in (
                ('first', {atom_a}, payload['conformers_a'], {charge_a}, {mult_a}),
                ('second', {atom_b}, payload['conformers_b'], {charge_b}, {mult_b})):
            fragment = StationaryPoint(name, charge, spin, atom=symbols, geom=np.asarray(geometries[0]))
            for key, values in {fragment_labels}[len(fragments)].items():
                setattr(fragment, key, values)
            fragment.characterize()
            fragments.append(fragment)
        species = StationaryPoint('barrierless', {charge}, {mult}, atom={atom},
            geom=np.asarray({reactant_geom}), fragA=fragments[0], fragB=fragments[1])
        from kinbot.bimol_scission import _fragment_labels
        _fragment_labels(species, species)
        species.characterize()
        calculator = None
        fragment_calculators = ()
        if payload['kind'] != 'fragments':
            calculator = make_calculator({calculator_kwargs})
        elif '{l0_qc}' == 'fc' and not {fc_compile}:
            calculator = make_calculator({calculator_kwargs})
            fragment_calculators = (calculator, calculator)
        else:
            # Each fragment supplies its own charge and spin. A compiled UMA
            # predictor also binds to the first molecule's composition.
            fragment_calculators = (make_calculator(kw) for kw in {fragment_kwargs})
        data.update(run_worker(species, payload, calculator, fragment_calculators))
        data['status'] = 'normal'
    except Exception:
        data['error'] = traceback.format_exc()
    _json(label+'_result.json', data)
    atoms = Atoms({atom}, positions={reactant_geom})
    temporary = label+'.pkl.tmp'
    with open(temporary, 'wb') as handle:
        pickle.dump(dict(sym=atoms.symbols, pos=atoms.positions, calc='{l0_qc}',
                         name=label, data=data), handle)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, label+'.pkl')
    with open('{done_file}.tmp', 'w') as handle:
        handle.write('done\n')
    os.replace('{done_file}.tmp', '{done_file}')


# A controller can be interrupted between queue submission and recording its ID.
# Even if Slurm receives the same job twice, only one worker owns this trajectory.
with open(label + '.lock', 'a') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    if not os.path.isfile('{done_file}'):
        calculate()
