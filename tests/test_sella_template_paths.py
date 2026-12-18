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


@pytest.mark.parametrize('advance,calls', [(0, 1), (3, 2)])
def test_only_a_spent_budget_continues(monkeypatch, advance, calls):
    monkeypatch.setenv('KINBOT_OPTIMIZATION_STEP_RETRIES', '1')
    attempts = []
    def run(**settings):
        attempts.append(settings)
        opt.nsteps += advance
        return False
    opt = SimpleNamespace(run=run, nsteps=0)
    assert not optimization.optimize(opt, steps=3, fmax=.005)
    assert attempts == [dict(steps=3, fmax=.005)] * calls


def test_cycle_requires_stalling_reversals_and_rejected_predictions():
    entries = [(np.array([(-1.) ** i, 0, 0]), 1., -1.) for i in range(12)]
    assert optimization._cycle(entries)
    assert not optimization._cycle([(g, f, 1.) for g, f, _ in entries])
    assert not optimization._cycle([(g, 1 / (i + 1), r) for i, (g, f, r) in enumerate(entries)])


def test_optimizer_rejects_nonfinite_energy_and_coincident_atoms():
    from ase.calculators.singlepoint import SinglePointCalculator
    mol = Atoms('H2', positions=[[0, 0, 0], [0, 0, .75]])
    mol.calc = SinglePointCalculator(mol, energy=np.nan)
    with pytest.raises(ValueError, match='energy'):
        optimization.checked_energy(mol)
    mol.positions[1] = mol.positions[0]
    with pytest.raises(ValueError, match='geometry'):
        optimization.checked_energy(mol)


@pytest.mark.parametrize('steps,ok', [(0, False), (1, False), (1, True)])
def test_endpoint_requires_actual_path_step_and_converged_product(tmp_path, monkeypatch, steps, ok):
    import sella
    from ase.calculators.emt import EMT

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(optimization, 'calculator', lambda *args: EMT())
    monkeypatch.setattr(sella, 'IRC', lambda *a, **kw:
                        SimpleNamespace(nsteps=steps, run=lambda **kw: False))
    monkeypatch.setattr(sella, 'Sella', lambda *a, **kw:
                        SimpleNamespace(run=lambda **kw: ok))
    script = Path(kb_path, 'tpl/ase_sella_irc.tpl.py').read_text().format(
        code='gaussian', Code='Gaussian', label='test_IRC_F', working_dir=tmp_path,
        atom=['H', 'H'], geom=[[0, 0, 0], [0, 0, .75]], kwargs={}, prod_kwargs={},
        sella_kwargs={}, frequency_mode='auto', fmax=.01, steps=10, bimol=False, irc_maxpoints=1)
    exec(script, {})
    db = connect('kinbot.db')
    assert db.count() == 1 + steps
    first = db.get(name='test_IRC_F').data
    if steps:
        assert first.irc_accepted_points == 1 and not first.irc_completed
        assert (db.get(name='test_IRC_F_prod').data.status == 'normal') == ok
    else:
        assert first.status == 'error'
