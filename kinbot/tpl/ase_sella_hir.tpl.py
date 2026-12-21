from ase import Atoms
from ase.db import connect

from kinbot.ase_modules.calculators.{code} import {Code}
from kinbot.optimization import constrained

db = connect('{working_dir}/kinbot.db')
mol = Atoms(symbols={atom}, positions={geom})
kwargs = {kwargs}
base_0_fix = [idx - 1 for idx in {fix}]
constrained(db, mol, '{label}', {Code}, kwargs, {sella_kwargs},
            [base_0_fix], order={order}, fmax={fmax}, steps={steps}, export=True,
            workdir='{working_dir}')
