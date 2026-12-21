"""Run generated Sella workers with in-process stand-ins for expensive calls."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.db import connect

from kinbot import kb_path, optimization
from kinbot.ase_modules.calculators import gaussian


@pytest.mark.parametrize('code', ['Gaussian', 'ORCA'])
@pytest.mark.parametrize('order,template', [(0, 'hir'), (0, 'opt_well'), (1, 'opt_well')])
def test_worker_keeps_path_and_rejects_failed_geometry(
        tmp_path, monkeypatch, code, order, template):
    import sella
    monkeypatch.chdir(tmp_path)
    base = 'hir/angle'
    Path('hir').mkdir()
    Path(base).mkdir()
    marker = Path(base, 'unrelated.txt')
    marker.write_text('retained')
    script = Path(kb_path, 'tpl', f'ase_sella_{template}.tpl.py').read_text().format(
        code=code.lower(), Code=code, label='hir/angle', working_dir=tmp_path,
        atom=list('HOOH'), geom=[[0, 0, 1], [0, 0, 0], [0, 1.5, 0], [1, 1.5, 0]],
        order=order, optimizer='sella', fix=[1, 2, 3, 4], kwargs={}, sella_kwargs={},
        frequency_mode='auto', fmax=.01, steps=10)
    from ase.calculators.calculator import Calculator
    monkeypatch.setattr(optimization, 'calculator', lambda *a: Calculator())
    monkeypatch.setattr(sella, 'Sella', lambda *a, **k: SimpleNamespace(run=lambda **k: False))
    exec(script, {})
    assert Path(base + '_sella.log').read_text().endswith('done\n')
    assert connect('kinbot.db').get(name='hir/angle').data.status == 'error'
    assert marker.is_file()


def test_orca_jobs_keep_the_base_name_for_the_scratch_copy(tmp_path, monkeypatch):
    import shlex
    import subprocess
    from kinbot.ase_modules.calculators.orca import ORCA

    dest = tmp_path / 'hir'
    dest.mkdir()
    scratch = tmp_path / 'node scratch'
    scratch.mkdir()
    monkeypatch.chdir(scratch)
    monkeypatch.setenv('SCRATCH_DIR', str(scratch))
    assert optimization.file_label(ORCA, 'hir/angle', tmp_path) == 'angle'
    Path('angle.py').write_text(
        "from pathlib import Path\nPath('angle_sella.log').write_text(str(Path.cwd()))\n"
        "Path('angle.xyz').touch()\n")
    script = Path(kb_path, 'tpl/orca_python.tpl').read_text().format(
        workdir=shlex.quote(str(tmp_path)), base='angle', destination=shlex.quote(str(dest)),
        python_file='hir/angle.py', arguments='')
    subprocess.run(['sh', '-ec', script], check=True, cwd=scratch)
    monkeypatch.chdir(tmp_path)
    assert (dest / 'angle_sella.log').read_text() == str(scratch.resolve())
    assert (dest / 'angle.xyz').is_file() and not scratch.exists()

    # A scheduler may set SCRATCH_DIR to the submission root.
    monkeypatch.setenv('SCRATCH_DIR', str(tmp_path))
    Path('angle.py').write_text("raise SystemExit(7)")
    (dest / 'angle.py').write_text("from pathlib import Path\nPath('hir/ran').touch()")
    subprocess.run(['sh', '-ec', script], check=True)
    assert Path('angle.py').is_file() and (dest / 'ran').is_file()


@pytest.mark.parametrize('write_checkpoint', [False, True])
def test_one_native_evaluation_per_geometry(tmp_path, monkeypatch, write_checkpoint):
    from ase.calculators.singlepoint import SinglePointCalculator
    monkeypatch.chdir(tmp_path)
    mol = Atoms('H2', positions=[[0, 0, 0], [0, 0, .74]])
    mol.calc = optimization.calculator(gaussian.Gaussian, dict(
        label='pair', chk='pair', method='HF', basis='sto-3g', command='test'))
    requests = []

    def execute():
        requests.append(Path('pair.com').read_text())
        if write_checkpoint:
            Path('pair.chk').touch()

    def read(*args, **kwargs):
        atoms = mol.copy()
        atoms.calc = SinglePointCalculator(atoms, energy=-1., forces=np.zeros((2, 3)))
        return atoms
    monkeypatch.setattr(mol.calc, 'execute', execute)
    monkeypatch.setattr(gaussian, 'read', read)
    for step in range(2):
        mol.positions[1, 2] += .01
        mol.get_potential_energy()
        mol.get_forces()
    assert len(requests) == 2 and all('\nforce\n' in text for text in requests)
    assert 'guess(Read)' not in requests[0]
    assert ('guess(Read)' in requests[1]) == write_checkpoint


def test_optimizer_rejects_nonfinite_energy_and_coincident_atoms():
    from ase.calculators.singlepoint import SinglePointCalculator
    mol = Atoms('H2', positions=[[0, 0, 0], [0, 0, .75]])
    mol.calc = SinglePointCalculator(mol, energy=np.nan)
    with pytest.raises(ValueError, match='energy'):
        optimization.checked_energy(mol)
    mol.positions[1] = mol.positions[0]
    with pytest.raises(ValueError, match='geometry'):
        optimization.checked_energy(mol)


@pytest.mark.parametrize('steps,ok,orca', [(0, False, False), (1, False, False), (1, True, False),
                                           (2, True, False), (2, True, True)])
def test_endpoint_requires_actual_path_step_and_converged_product(tmp_path, monkeypatch, steps, ok, orca):
    from subprocess import CalledProcessError
    import sella
    from ase.calculators.emt import EMT

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(optimization, 'calculator', lambda *args: EMT())

    class PathSearch:
        def __init__(self, mol, **kwargs):
            self.mol = mol
            assert kwargs['keep_going'] is False

        def irun(self, **kwargs):
            for self.nsteps in range(steps + 1):
                self.mol.positions[1, 2] = .75 + .1 * self.nsteps
                if self.nsteps == 2:
                    if orca:
                        raise CalledProcessError(1, 'orca')
                    raise RuntimeError('failed trial')
                yield False

    monkeypatch.setattr(sella, 'IRC', PathSearch)
    attempts = []

    def optimizer(*args, **kwargs):
        attempts.append(kwargs['internal'])
        return SimpleNamespace(run=lambda **kw: ok)

    monkeypatch.setattr(sella, 'Sella', optimizer)
    script = Path(kb_path, 'tpl/ase_sella_irc.tpl.py').read_text().format(
        code='orca' if orca else 'gaussian', Code='ORCA' if orca else 'Gaussian',
        label='test_IRC_F', working_dir=tmp_path,
        atom=['H', 'H'], geom=[[0, 0, 0], [0, 0, .75]], kwargs={}, prod_kwargs={},
        sella_kwargs={}, frequency_mode='auto', fmax=.01, steps=10, bimol=False, irc_maxpoints=1)
    exec(script, {})
    db = connect('kinbot.db')
    assert db.count() == 1 + bool(steps)
    assert attempts == ([] if not steps else [False] if ok else [False, True])
    first = db.get(name='test_IRC_F').data
    if steps:
        assert first.irc_accepted_points == 1 and not first.irc_completed
        assert 'energy' not in first
        assert db.get(name='test_IRC_F_prod').positions[1, 2] == pytest.approx(.85)
        assert (db.get(name='test_IRC_F_prod').data.status == 'normal') == ok
    else:
        assert first.status == 'error' and first.irc_accepted_points == 0


@pytest.mark.parametrize('internal', [True, False])
def test_ring_rebuilds_sella_with_other_coordinates(tmp_path, monkeypatch, internal):
    import sella
    from ase.build import molecule
    from ase.calculators.emt import EMT

    monkeypatch.chdir(tmp_path)
    attempts = []

    def optimizer(mol, **kwargs):
        attempts.append(kwargs)
        if len(attempts) == 1:
            raise ValueError('singular coordinates')
        return SimpleNamespace(run=lambda **kw: True)

    monkeypatch.setattr(sella, 'Sella', optimizer)
    monkeypatch.setattr(optimization, 'calculator', lambda *args: EMT())
    mol = molecule('CH4')
    template = Path(kb_path, 'tpl/ase_sella_ring_conf.tpl.py').read_text()
    exec(template.format(label='ring', working_dir=tmp_path, code='gaussian', Code='Gaussian',
                         atom=list(mol.symbols), geom=mol.positions.tolist(), fix=[[1, 2]],
                         change=[], kwargs={}, sella_kwargs=dict(internal=internal),
                         fmax=.005, steps=10), {})
    assert [a['internal'] for a in attempts] == [internal, not internal]
    assert attempts[0]['constraints'] is attempts[1]['constraints']
    assert connect('kinbot.db').get(name='ring').data.status == 'normal'
