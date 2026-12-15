"""Exercise the PES reader and MESS writer with assigned energies and frequencies."""
import json
import logging
from pathlib import Path

from ase import Atoms
from ase.build import molecule
from ase.db import connect
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot import constants, pes, symmetry
from kinbot.mess import MESS
from kinbot.mess_networks import split_model
from kinbot.parameters import Parameters
from kinbot.run_format import ensure_current_run
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint


def save(atoms, energy, zpe, l3, frequency, directory=None):
    point = StationaryPoint.from_ase_atoms(atoms, charge=0, mult=2 if directory else 1)
    point.characterize()
    point.name = routing_name(point)
    symmetry.calculate_symmetry(point)
    point.energy, point.zpe = energy, zpe
    point.freq = point.reduced_freqs = [frequency] + [1000.] * (3 * point.natom - 7)
    directory = directory or point.name
    ensure_current_run(directory, create=True)
    Path(directory, 'xyz').mkdir(exist_ok=True)
    connect(f'{directory}/kinbot.db').write(atoms, name=point.name + '_well',
        data=dict(status='normal', energy=energy / constants.EVtoHARTREE, zpe=zpe))
    Path(directory, 'orca').mkdir(exist_ok=True)
    Path(directory, 'orca', point.name + '_property.txt').write_text(f'SCF Energy {l3}\n')
    return point


@pytest.mark.parametrize('second', [
    'butyl_only', 'no_pst', 'truncated_pst', 'complete', 'incomplete_uq', 'no_pair',
])
@pytest.mark.parametrize('l3', [0, 1])
def test_pentane_scission_uses_one_pair_for_threshold_fragments_and_pst(
        tmp_path, monkeypatch, second, l3):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    runs = []
    monkeypatch.setattr(MESS, 'run', lambda self: runs.append(self))
    Path('input.json').write_text(json.dumps(dict(
        smiles='CCCCC', barrier_threshold=100., conformer_search=0, high_level=0,
        rotor_scan=0, pes=1, me=2, epsilon=100., sigma=3., L3_calc=l3,
        single_point_qc='orca', single_point_key='SCF Energy', queuing='local')))
    par = Parameters('input.json', show_warnings=False).par
    if second == 'incomplete_uq':
        par['uq_n'] = 2

    anti = molecule('trans-butane')
    gauche = anti.copy()
    gauche.set_dihedral(0, 1, 2, 3, 60., indices=[3, 5, 8, 9, 12, 13])
    del anti[5], gauche[5]
    jobs = []
    for i, smiles in enumerate(('CCCCC', 'CCC(C)C')):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
        parent = save(Atoms([a.GetSymbol() for a in mol.GetAtoms()],
                            positions=mol.GetConformer().GetPositions()),
                      -197., .130, -198., 333.)
        jobs.append(parent.name)
        # The second worker has lower butyl but higher methyl energy.
        butyl = save(anti if i else gauche, -157.90 - .01*i, .10, -158.5 - .02*i,
                     222. if i else 111., parent.name)
        if i and second in ('butyl_only', 'no_pair'):
            Path(parent.name, f'summary_{parent.name}.out').write_text('\n' * 5)
            continue
        methyl = save(molecule('CH3'), -39. + .003*i, .03, -39.4 + .003*i, 444., parent.name)
        fragments = sorted([butyl.name, methyl.name], reverse=bool(i))
        pair = '_'.join(sorted(fragments))
        pst = not (i and second == 'no_pst')
        summary = f'SUCCESS 62.7 {parent.name}_hom_sci_1_2 {" ".join(fragments)}\n'
        if not pst:
            # A tight saddle reaches the same fragments. Its worker has no
            # PST block, even though its pair has the lower energy.
            saddle = parent.name + '_beta_scission_1_2'
            record = dict(schema='kinbot.stereopath.v1', id='ordinary', reaction=saddle)
            summary = ('# kinbot_stereopath ' + json.dumps(record)
                       + f'\nSUCCESS 75.0 {saddle} {" ".join(fragments)}\n')
            connect(parent.name + '/kinbot.db').write(
                Atoms(parent.atom, positions=parent.geom), name=saddle,
                data=dict(status='normal', energy=-196.88 / constants.EVtoHARTREE, zpe=.13))
            Path(parent.name, 'orca', saddle + '_property.txt').write_text('SCF Energy -197.88\n')
            Path(parent.name, saddle + '_0000.mess').write_text(
                '  Barrier {name}\n    RRHO\n      ZeroEnergy[kcal/mol] {zeroenergy}\n    End\n')
        Path(parent.name, f'summary_{parent.name}.out').write_text('\n' * 5 + summary)
        with monkeypatch.context() as context:
            context.chdir(parent.name)
            writer = MESS(par, parent)
            for index in range(par['uq_n']):
                writer.write_well(parent, 0., 1., index)
                if second != 'no_pair' and not (i and index == 1):
                    writer.write_bimol([methyl, butyl], 0., 1., 1., index, bless=pst)
                    if i and second == 'truncated_pst':
                        model = Path(pair + '_0000.mess')
                        model.write_text(model.read_text().split('Core PhaseSpaceTheory')[0])

    if l3 and second in ('complete', 'no_pst'):
        jobs.reverse()
    pes.postprocess(par, jobs, 'all', [], 72.)
    if second == 'no_pair':
        assert pair in Path('pesviewer.inp').read_text()
        assert not runs and not Path('me/mess_0000.inp').exists()
        return
    assert len(runs) == 1
    paths = list(Path('me').glob('mess_0000*.inp'))
    assert len(paths) == (1 if second == 'butyl_only' else 2)
    use_anti = second == 'complete'
    # The second pair differs by -0.007 hartree at L1 and -0.017 at L3.
    expected = (.100 - use_anti * (.017 if l3 else .007)) * constants.AUtoKCAL
    pst_count = 0
    for path in paths:
        _, blocks, _ = split_model(path.read_text())
        well, product, barrier = blocks
        models = [(product, 'GroundEnergy')]
        if 'Core PhaseSpaceTheory' in barrier:
            pst_count += 1
            models.append((barrier, 'ZeroEnergy'))
        else:
            assert second == 'no_pst' and saddle in barrier
        for block, key in models:
            assert float(block.split(key + '[kcal/mol]')[1].split()[0]) == pytest.approx(expected, abs=.005)
            assert ('222.0' if use_anti else '111.0') in block
            assert ('111.0' if use_anti else '222.0') not in block
        assert well.split('Well')[1].split()[0] in barrier.split('Barrier')[1].split()[:3]
    assert pst_count == (1 if second in ('butyl_only', 'no_pst') else 2)


def test_pst_keeps_reactant_spin_for_each_conformer():
    model = '    ElectronicLevels[1/cm] 1\n       0.    1\n'
    block = '  Barrier name well pair\n' + model * 2
    changed = pes._pst_for_reactant(block, 'hom_sci', '123-s0000000000000001')
    assert changed.count('0.    3') == 2
