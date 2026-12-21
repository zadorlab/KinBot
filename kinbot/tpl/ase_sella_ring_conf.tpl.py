from ase import Atoms
from ase.db import connect

from kinbot.ase_modules.calculators.{code} import {Code}
from kinbot.optimization import constrained

db = connect('{working_dir}/kinbot.db')
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
base_0_fix = [[idx - 1 for idx in fix] for fix in {fix}]
constrained(db, mol, '{label}', {Code}, kwargs, {sella_kwargs},
            base_0_fix, changes={change}, fmax={fmax}, steps={steps}, retry=True,
            workdir='{working_dir}')
