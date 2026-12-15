"""PES single-point corrections use the selected well and saddle vibrations."""
import json
import logging
from pathlib import Path

import pytest
from ase import Atoms
from ase.build import molecule
from ase.db import connect

from kinbot import constants, pes, symmetry
from kinbot.mess import MESS
from kinbot.mess_networks import split_model
from kinbot.parameters import Parameters
from kinbot.run_format import ensure_current_run
from kinbot.stationary_pt import StationaryPoint


@pytest.mark.parametrize('saddle_complete', [True, False])
def test_pes_first_and_second_pass_use_same_selected_zpe(tmp_path, monkeypatch, saddle_complete):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    Path('input.json').write_text(json.dumps(dict(
        barrier_threshold=100., conformer_search=1, high_level=0, rotor_scan=0,
        me=0, L3_calc=1, single_point_qc='orca', single_point_key='SCF Energy',
        queuing='local')))
    par = Parameters('input.json').par

    hcn = Atoms('HCN', positions=[[-1.06, 0, 0], [0, 0, 0], [1.16, 0, 0]])
    hnc = hcn.copy()
    hnc.positions[0, 0] = 2.16
    wells = []
    for atoms in (hcn, hnc):
        well = StationaryPoint.from_ase_atoms(atoms, charge=0, mult=1)
        well.characterize()
        wells.append(str(well.chemid))
    base, product = wells
    ensure_current_run(base, create=True)
    Path(base, 'xyz').mkdir()
    worker = Path(base, 'orca')
    worker.mkdir()
    saddle = base + '_intra_H_migration_1_2_3'
    record = dict(schema='kinbot.stereopath.v1', id='ordinary', reaction=saddle)
    Path(base, f'summary_{base}.out').write_text(
        '\n' * 5 + '# kinbot_stereopath ' + json.dumps(record)
        + f'\nSUCCESS 1.0 {saddle} {product}\n')
    database = connect(f'{base}/kinbot.db')
    for name, atoms, energy, zpe in [
            (f'conf/{base}_low', hcn, -93., .015),
            (f'conf/{product}_low', hnc, -92.99, .014),
            (saddle, hcn, -92.92, .018),
            (f'conf/{saddle}_low', hcn, -92.93, .012)]:
        database.write(atoms, name=name, data=dict(status='normal',
                       energy=energy / constants.EVtoHARTREE, zpe=zpe))
    for name, energy in ((base, -94.), (product, -93.99), (saddle, -93.96)):
        if name != saddle or saddle_complete:
            (worker / f'{name}_property.txt').write_text(f'SCF Energy {energy}\n')

    expected = ((.04 if saddle_complete else .07) + .012 - .015) * constants.AUtoKCAL
    for _ in range(2):
        pes.postprocess(par, [base], 'all', [], 27.)
        line = next(row for row in Path('pesviewer.inp').read_text().splitlines()
                    if row.startswith(saddle + ' '))
        assert float(line.split()[1]) == pytest.approx(expected, abs=.005)


def butane_wells(tmp_path, monkeypatch, high, conf, l3):
    """The first directory finds gauche butane. The second has the lower E + ZPE."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    Path('input.json').write_text(json.dumps(dict(
        smiles='CC(C)C', barrier_threshold=100., conformer_search=conf, high_level=high,
        rotor_scan=0, pes=1, me=2, epsilon=100., sigma=3., L3_calc=l3,
        single_point_qc='orca', single_point_key='SCF Energy', queuing='local')))
    par = Parameters('input.json', show_warnings=False).par
    iso = molecule('isobutane')
    anti = molecule('trans-butane')
    gauche = anti.copy()
    # Rotate the terminal ethyl group, including its five H atoms.
    gauche.set_dihedral(0, 1, 2, 3, 60., indices=[3, 5, 8, 9, 12, 13])

    def save(atoms, directory, energy, zpe, single_point, frequency):
        point = StationaryPoint.from_ase_atoms(atoms, charge=0, mult=1)
        point.characterize()
        point.name = str(point.chemid)
        symmetry.calculate_symmetry(point)
        point.energy, point.zpe = energy, zpe
        point.freq = point.reduced_freqs = [frequency] + [1000.] * 35
        directory = directory or point.name
        ensure_current_run(directory, create=True)
        Path(directory, 'xyz').mkdir(exist_ok=True)
        job = point.name + ('_well_high' if high else '_well')
        if conf and not high:
            job = f'conf/{point.name}_low'
        connect(f'{directory}/kinbot.db').write(atoms, name=job, data=dict(
            status='normal', energy=energy / constants.EVtoHARTREE, zpe=zpe))
        if l3:
            Path(directory, 'orca').mkdir(exist_ok=True)
            Path(directory, 'orca', point.name + '_property.txt').write_text(
                f'SCF Energy {single_point}\n')
        with monkeypatch.context() as context:
            context.chdir(directory)
            MESS(par, point).write_well(point, 0., 1., 0)
        return point.name

    # Gauche has lower electronic energy at both levels but a larger ZPE.
    base = save(iso, None, -158.010, .120, -159.010, 333.)
    product = save(gauche, base, -158.002, .122, -159.002, 111.)
    second = save(anti, None, -158.001, .1199, -159.000, 222.)
    assert second == product
    saddle = base + '_intra_R_migration_1_2_3'
    record = dict(schema='kinbot.stereopath.v1', id='ordinary', reaction=saddle)
    Path(base, f'summary_{base}.out').write_text(
        '\n' * 5 + '# kinbot_stereopath ' + json.dumps(record)
        + f'\nSUCCESS 12.0 {saddle} {product}\n')
    Path(product, f'summary_{product}.out').write_text('\n' * 5)
    job = saddle + '_high' if high else (f'conf/{saddle}_low' if conf else saddle)
    connect(base + '/kinbot.db').write(iso, name=job, data=dict(
        status='normal', energy=-157.98 / constants.EVtoHARTREE, zpe=.118))
    if l3:
        Path(base, 'orca', saddle + '_property.txt').write_text('SCF Energy -158.98\n')
    Path(base, saddle + '_0000.mess').write_text(
        '  Barrier {name}\n    RRHO\n      ZeroEnergy[kcal/mol] {zeroenergy}\n    End\n  End\n')
    return par, base, product


@pytest.mark.parametrize('high,conf,l3', [
    (0, 0, 0), (0, 1, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1),
])
def test_pes_mess_uses_the_selected_butane_conformer(tmp_path, monkeypatch, high, conf, l3):
    par, base, product = butane_wells(tmp_path, monkeypatch, high, conf, l3)
    monkeypatch.setattr(MESS, 'run', lambda self: None)

    pes.postprocess(par, [base, product], 'all', [], 58.)
    _, blocks, _ = split_model(Path('me/mess_0000.inp').read_text())
    well, = [block for block in blocks if f'! {product} !' in block]
    coords = well.split('Geometry[angstrom]')[1].splitlines()[1:15]
    atoms = Atoms('C4H10', positions=[line.split()[1:] for line in coords])
    assert atoms.get_dihedral(0, 1, 2, 3) == pytest.approx(180., abs=.001)
    assert float(well.split('Frequencies[1/cm]')[1].split()[1]) == 222.
    expected = ((.010 if l3 else .009) + .1199 - .120) * constants.AUtoKCAL
    assert float(well.split('ZeroEnergy[kcal/mol]')[1].split()[0]) == pytest.approx(expected, abs=.005)


@pytest.mark.parametrize('missing_sample', [0, 1])
@pytest.mark.parametrize('l3', [0, 1])
def test_pes_uses_complete_gauche_model_when_anti_is_incomplete(
        tmp_path, monkeypatch, caplog, missing_sample, l3):
    par, base, product = butane_wells(tmp_path, monkeypatch, high=0, conf=1, l3=l3)
    par['uq_n'] = 2
    for model in Path('.').glob('*/*_0000.mess'):
        model.with_name(model.name.replace('_0000.mess', '_0001.mess')).write_bytes(model.read_bytes())
    Path(product, f'{product}_{missing_sample:04d}.mess').unlink()
    # The lower isobutane result also lacks a model. It must not shift the reference.
    connect(product + '/kinbot.db').write(molecule('isobutane'), name=f'conf/{base}_low',
        data=dict(status='normal', energy=-158.03 / constants.EVtoHARTREE, zpe=.120))
    runs = []
    monkeypatch.setattr(MESS, 'run', lambda self: runs.append(self))
    pes.postprocess(par, [base, product], 'all', [], 58.)
    assert len(runs) == 1
    assert 'above the lowest saved energy' in caplog.text
    for sample in (0, 1):
        _, blocks, _ = split_model(Path(f'me/mess_{sample:04d}.inp').read_text())
        well, = [block for block in blocks if f'! {product} !' in block]
        coords = well.split('Geometry[angstrom]')[1].splitlines()[1:15]
        atoms = Atoms('C4H10', positions=[line.split()[1:] for line in coords])
        assert atoms.get_dihedral(0, 1, 2, 3) == pytest.approx(60., abs=.001)
        assert float(well.split('Frequencies[1/cm]')[1].split()[1]) == 111.
        if sample == 0:
            initial, = [block for block in blocks if f'! {base} !' in block]
            assert float(initial.split('ZeroEnergy[kcal/mol]')[1].split()[0]) == 0.
            expected = .010 * constants.AUtoKCAL
            assert float(well.split('ZeroEnergy[kcal/mol]')[1].split()[0]) == pytest.approx(expected, abs=.005)


def test_rotor_matching_uses_the_complete_butane_model_and_its_own_energy(tmp_path, monkeypatch):
    par, base, product = butane_wells(tmp_path, monkeypatch, high=0, conf=1, l3=1)
    par.update(rotor_scan=1, uq_n=2)
    for model in Path(base).glob('*_0000.mess'):
        model.with_name(model.name.replace('_0000.mess', '_0001.mess')).write_bytes(model.read_bytes())

    # Only the gauche calculation has both samples. Even the first sample
    # must use its geometry as the reference for matching rotor scans.
    calls = []
    def check_rotor(block, filename, directories, reference, *, use_l3):
        symbols, xyz, energy, zpe, _ = reference
        calls.append(filename)
        assert directories == [base]
        assert use_l3
        if filename.startswith(product + '_'):
            atoms = Atoms([atom for atom, mass in symbols], positions=xyz)
            assert atoms.get_dihedral(0, 1, 2, 3) == pytest.approx(60., abs=.001)
            assert (energy, zpe) == pytest.approx((-158.002, .122))
        return block, 0.

    monkeypatch.setattr('kinbot.well_rotors.select_pes_rotor', check_rotor)
    monkeypatch.setattr(MESS, 'run', lambda self: None)
    pes.postprocess(par, [base, product], 'all', [], 58.)
    assert sorted(calls) == sorted(f'{well}_{i:04d}.mess'
                                   for well in (base, product) for i in (0, 1))


def test_no_complete_well_keeps_pesviewer_without_partial_mess(tmp_path, monkeypatch, caplog):
    par, base, product = butane_wells(tmp_path, monkeypatch, high=0, conf=1, l3=1)
    par['uq_n'] = 2
    for model in Path(base).glob('*_0000.mess'):
        if model.name != product + '_0000.mess':
            model.with_name(model.name.replace('_0000.mess', '_0001.mess')).write_bytes(model.read_bytes())
    monkeypatch.setattr(MESS, 'run', lambda self: pytest.fail('Wrong well in MESS'))
    missing = Path(product, product + '_0001.mess')
    pes.postprocess(par, [base, product], 'all', [], 58.)
    assert str(missing) in caplog.text
    assert not Path('me/mess_0000.inp').exists()
    assert product in Path('pesviewer.inp').read_text()


def test_energy_only_selection_does_not_require_mess_models(tmp_path, monkeypatch):
    par, base, product = butane_wells(tmp_path, monkeypatch, high=0, conf=1, l3=1)
    par['me'] = 0
    Path(product, product + '_0000.mess').unlink()
    pes.postprocess(par, [base, product], 'all', [], 58.)
    expected = (.010 + .1199 - .120) * constants.AUtoKCAL
    assert f'{product} {expected:.2f}' in Path('pesviewer.inp').read_text()


@pytest.mark.parametrize('code,filename,line', [
    ('molpro', 'saddle.out', ' SETTING ENERGY = -93.96'),
    ('gauss', 'saddle_high.log', ' ENERGY = -9.396D+01'),
    ('orca', 'saddle_property.txt', ' ENERGY -93.96'),
])
def test_partial_root_l3_output_does_not_hide_finished_worker(tmp_path, monkeypatch,
                                                                code, filename, line):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    directory = Path('well') / code
    directory.mkdir(parents=True)
    root = Path(code) / filename
    worker = directory / filename
    par = dict(single_point_qc=code, single_point_key='ENERGY')
    worker.write_text('starting calculation\n')
    pes.copy_from_kinbot('well', code)
    assert pes.get_l3energy('saddle', par, 'well')[0] == 0

    worker.write_text(line + '\n')
    pes.copy_from_kinbot('well', code)
    assert pes.get_l3energy('saddle', par, 'well') == (1, -93.96)
    # A stale copy in the PES directory must not mask a recalculated worker.
    root.write_text(line.replace('93.96', '97.96').replace('9.396', '9.796') + '\n')
    pes.copy_from_kinbot('well', code)
    assert pes.get_l3energy('saddle', par, 'well') == (1, -93.96)
    worker.unlink()
    assert pes.get_l3energy('saddle', par, 'well') == (1, -97.96)


def test_l3_uses_the_worker_selected_for_the_well_zpe(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    par = dict(single_point_qc='molpro', single_point_key='ENERGY')
    atoms = Atoms('HCN', positions=[[-1.06, 0., 0.], [0., 0., 0.], [1.16, 0., 0.]])
    well = StationaryPoint.from_ase_atoms(atoms, charge=0, mult=1)
    well.characterize()
    name = str(well.chemid)
    for worker, e, zpe in [('first', -93., .015), ('second', -93.004, .012)]:
        ensure_current_run(worker, create=True)
        directory = Path(worker, 'molpro')
        directory.mkdir()
        database = connect(f'{worker}/kinbot.db')
        database.write(atoms, name=name + '_well', data=dict(status='normal',
                       energy=e / constants.EVtoHARTREE, zpe=zpe))
        atoms.positions[0, 0] += .03
    first = Path('first/molpro', name + '.out')
    first.write_text(' SETTING ENERGY = -94.000\n')
    pes.copy_from_kinbot('first', 'molpro')
    def selected_energy():
        return pes.get_energy(['first', 'second'], name, 0, 0, par=par, with_l3=True)
    assert selected_energy()[2][0] == 0
    root = Path('molpro', name + '.out')
    root.write_text(first.read_text() + ' Molpro calculation terminated\n')
    assert selected_energy()[2][0] == 0
    Path('second/molpro', name + '.out').write_text(' SETTING ENERGY = -94.008\n')
    _, zpe, l3 = selected_energy()
    assert zpe == .012 and l3 == (1, -94.008)


@pytest.mark.parametrize('code,name,energy', [
    ('gauss', 'hcn.log', ' ENERGY = -94.0'),
    ('molpro', 'hcn.out', ' SETTING ENERGY = -94.0'),
    ('orca', 'hcn_property.txt', ' ENERGY -94.0'),
])
def test_central_single_point_must_match_selected_worker(tmp_path, monkeypatch, code, name, energy):
    from ase.units import Bohr
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    root = Path(code)
    worker = Path('selected', code)
    root.mkdir()
    worker.mkdir(parents=True)
    atoms = Atoms('HCN', positions=[[-1.06, 0, 0], [0, 0, 0], [1.16, 0, 0]])
    par = dict(single_point_qc=code, single_point_key='ENERGY', queuing='slurm')
    batch = set()
    suffix = '.com' if code == 'gauss' else '.inp'
    (worker / ('hcn' + suffix)).write_text('H -1.06 0 0\nC 0 0 0\nN 1.16 0 0\n')
    (worker / 'hcn.slurm').write_text('# selected job\n')
    (root / ('hcn' + suffix)).write_text('H -1.09 0 0\nC 0 0 0\nN 1.16 0 0\n')
    for ch, matches in [(-1.09, False), (-1.06, True)]:
        if code == 'gauss':
            geom = (' Standard orientation:\n -----\n Center Atomic Atomic Coordinates\n'
                    ' Number Number Type X Y Z\n -----\n'
                    f' 1 1 0 {ch} 0 0\n 2 6 0 0 0 0\n 3 7 0 1.16 0 0\n')
        elif code == 'orca':
            geom = f'!GEOMETRY!\n Coordinates:\n 0 H {ch} 0 0\n 1 C 0 0 0\n 2 N 1.16 0 0\n'
        else:
            geom = (' ATOMIC COORDINATES\n NR ATOM CHARGE X Y Z\n\n'
                    f' 1 H 1.00 {ch / Bohr} 0 0\n 2 C 6.00 0 0 0\n 3 N 7.00 {1.16 / Bohr} 0 0\n')
        (root / name).write_text(geom + energy + '\n')
        result = pes.get_l3energy('hcn', par, 'selected', atoms, True, batch)
        assert result == ((1, -94.) if matches else (0, -1))
    assert batch == {'hcn'}
    assert (root / ('hcn' + suffix)).read_bytes() == (worker / ('hcn' + suffix)).read_bytes()


@pytest.mark.parametrize('label, distance, accepted', [
    ('I', 3., True), ('i12', 3., True), ('N', 3., False), ('I', 4., False),
])
def test_molpro_uses_atom_label_for_pseudopotential(tmp_path, monkeypatch, label,
                                                   distance, accepted):
    from ase.units import Bohr
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    par = dict(single_point_qc='molpro', single_point_key='ENERGY', queuing='slurm')
    atoms = Atoms('HI', positions=[[0., 0., 0.], [3. * Bohr, 0., 0.]])
    directory = Path('selected/molpro')
    directory.mkdir(parents=True)
    # ECP46 leaves seven electrons on iodine, which used to look like nitrogen.
    (directory / 'hi.out').write_text(
        ' ATOMIC COORDINATES\n NR ATOM CHARGE X Y Z\n\n 1 H 1.00 0 0 0\n'
        f' 2 {label} 7.00 {distance} 0 0\n SETTING ENERGY = -12.0\n')
    (directory / 'hi.inp').write_text(f'H 0 0 0\nI {3. * Bohr} 0 0\n')
    (directory / 'hi.slurm').write_text('# job\n')
    batch = set()
    result = pes.get_l3energy('hi', par, 'selected', atoms, True, batch)
    assert result == ((1, -12.) if accepted else (0, -1))
    assert batch == (set() if accepted else {'hi'})


@pytest.mark.parametrize('code', ['molpro', 'orca'])
@pytest.mark.parametrize('queue', ['pbs', 'slurm', 'local'])
def test_batch_reads_selected_input_from_another_directory(tmp_path, monkeypatch, code, queue):
    import os
    import subprocess
    from types import SimpleNamespace
    from kinbot.molpro import Molpro
    from kinbot.orca import Orca

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    worker = Path('selected')
    directory = Path(code)
    (worker / directory).mkdir(parents=True)
    atoms = Atoms('HCN', positions=[[-1.06, 0, 0], [0, 0, 0], [1.16, 0, 0]])
    coords = 'H -1.06 0 0\nC 0 0 0\nN 1.16 0 0\n'
    (worker / directory / 'hcn.inp').write_text(coords)
    par = dict(single_point_qc=code, single_point_key='ENERGY', queuing=queue,
               single_point_command='read-input', queue_template='', q_temp_l3='',
               single_point_ppn=1, queue_name='local', slurm_feature='')
    binaries = tmp_path / 'bin'
    binaries.mkdir()
    if queue != 'local':
        with monkeypatch.context() as context:
            context.chdir(worker)
            species = SimpleNamespace(name='hcn', wellorts=True)
            if code == 'molpro':
                Molpro(species, par).create_molpro_submit()
            else:
                Orca(species, par).create_orca_submit()
        commands = {'read-input': 'cp "$1" "$CAPTURE"', 'module': 'exit 0',
                    'sbatch': 'exec sh "$1"',
                    'qsub': 'p="$PWD/$1"; export PBS_O_WORKDIR="$PWD"; cd "$HOME"; exec sh "$p"'}
        for name, command in commands.items():
            path = binaries / name
            path.write_text('#!/bin/sh\n' + command + '\n')
            path.chmod(0o755)
    pending = set()
    assert pes.get_l3energy('hcn', par, 'selected', atoms, True, pending) == (0, -1)
    assert (directory / 'hcn.inp').read_text() == coords
    if queue == 'local':
        assert not pending
    else:
        pes._write_l3_batch(directory, queue, pending)
        batch = (directory / f'batch_L3_{queue}.sub').resolve()
        capture = tmp_path / 'submitted_input'
        subprocess.run([str(batch)], cwd=binaries, check=True,
                       env=dict(os.environ, PATH=f'{binaries}:{os.environ["PATH"]}',
                                HOME=str(binaries), CAPTURE=str(capture)))
        assert capture.read_text() == coords


@pytest.mark.parametrize('code', ['gauss', 'molpro', 'orca'])
@pytest.mark.parametrize('queue', ['pbs', 'slurm'])
def test_two_pairs_can_request_different_l3_geometries_of_one_fragment(
        tmp_path, monkeypatch, code, queue):
    import os
    import subprocess
    from ase.db.row import AtomsRow

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    par = dict(single_point_qc=code, single_point_key='ENERGY', queuing=queue)
    worker_atoms = {'anti': molecule('trans-butane'), 'gauche': molecule('trans-butane')}
    worker_atoms['gauche'].set_dihedral(0, 1, 2, 3, 60., indices=[3, 5, 8, 9, 12, 13])
    candidates = {}
    deck = 'butane.com' if code == 'gauss' else 'butane.inp'
    for worker, atoms in worker_atoms.items():
        directory = Path(worker, code)
        directory.mkdir(parents=True)
        candidates[worker] = pes._EnergyCandidate(-158., .12, AtomsRow(atoms), False)
        xyz = ''.join(f'{atom.symbol} {atom.x} {atom.y} {atom.z}\n' for atom in atoms)
        (directory / deck).write_text(xyz)
        relative = code == 'orca' or (code == 'molpro' and queue == 'pbs')
        path = f'{code}/{deck}' if relative else deck
        (directory / f'butane.{queue}').write_text(f'cat {path} >> "$CAPTURE"\n')
    pending = set()
    for worker in worker_atoms:
        assert pes._selected_energy('butane', candidates, worker, par, pending,
                                    fragment=True)[2] == (0, -1)
    assert len(pending) == 2
    assert not Path(code, deck).exists()
    pes._write_l3_batch(Path(code), queue, pending)
    # Run both scripts through stand-ins for the scheduler, without submitting.
    binaries = tmp_path / 'bin'
    binaries.mkdir()
    for command in ('sbatch', 'qsub'):
        stand_in = binaries / command
        stand_in.write_text('#!/bin/sh\nexec sh "$1"\n')
        stand_in.chmod(0o755)
    capture = tmp_path / 'inputs'
    batch = Path(code, f'batch_L3_{queue}.sub').resolve()
    subprocess.run([str(batch)], cwd=binaries, check=True,
                   env=dict(os.environ, PATH=f'{binaries}:/usr/bin:/bin', CAPTURE=str(capture)))
    assert capture.read_text() == ''.join(Path(worker, code, deck).read_text()
                                          for worker in worker_atoms)


def test_gaussian_l3_waits_for_the_last_atom(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    path = Path('gauss/hcn.log')
    path.parent.mkdir()
    atoms = Atoms('HCN', positions=[[-1.06, 0, 0], [0, 0, 0], [1.16, 0, 0]])
    par = dict(single_point_qc='gauss', single_point_key='ENERGY')
    table = (' Standard orientation:\n -----\n Center Atomic Atomic Coordinates\n'
             ' Number Number Type X Y Z\n -----\n'
             ' 1 1 0 -1.06 0 0\n 2 6 0 0 0 0\n 3 7')
    path.write_text(table)
    assert pes.get_l3energy('hcn', par, atoms=atoms) == (0, -1)
    path.write_text(table + ' 0 1.16 0 0\n ENERGY = -94.0\n')
    assert pes.get_l3energy('hcn', par, atoms=atoms) == (1, -94.)


@pytest.mark.parametrize('code,file,key', [
    ('molpro', 'hcn.out', ' SETTING ENERGY ='),
    ('orca', 'hcn_property.txt', ' ENERGY'),
])
def test_incomplete_l3_energy_is_unavailable_in_both_readers(
        tmp_path, monkeypatch, code, file, key):
    from kinbot.molpro import Molpro
    from kinbot.orca import Orca
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    par = dict(single_point_qc=code, single_point_key='ENERGY')
    read = (Molpro(None, par).get_molpro_energy if code == 'molpro'
            else Orca(None, par).get_orca_energy)
    path = Path(code) / file
    path.parent.mkdir()
    for last, expected in [('', (0, -1)), ('NaN', (0, -1)), ('-9.40D+01', (1, -94.))]:
        path.write_text(f'{key} -93.0\n{key} {last}\n')
        assert read('ENERGY', name='hcn') == expected
        assert pes.get_l3energy('hcn', par) == expected
