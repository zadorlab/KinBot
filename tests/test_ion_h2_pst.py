"""Ion--H2 PST agrees with the classical Langevin capture limit.

Geometries carry analytic positive frequencies here; these are output and
statistical-mechanics checks, not calculated cation potential-energy surfaces.
"""
import copy
from dataclasses import replace
import json
import logging
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from ase.build import molecule
from scipy.constants import atomic_mass, physical_constants

from kinbot import constants, pes, symmetry
from kinbot.conformer_counting import representative_record
from kinbot.mess import MESS, finalize_mc_mess
from kinbot.parameters import Parameters
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint


def ion_h2_system(charge, *, ethane=False):
    """Use NH₂ for the Langevin check or ethane for competing H₂ losses."""
    mult = 2 if ethane or abs(charge) != 1 else 1
    formulas = ('C2H6', 'C2H4', 'H2') if ethane else ('CH4', 'NH2', 'H2')
    points = []
    for formula, point_charge in zip(formulas, (charge, charge, 0)):
        atoms = molecule(formula)
        if formula == 'CH4':
            atoms[0].symbol = 'N'
        if formula == 'H2':
            atoms.positions = [[0., 0., 0.], [0., 0., .740]]
        point = StationaryPoint(formula, point_charge, mult if point_charge else 1,
            atom=atoms.get_chemical_symbols(), geom=atoms.positions)
        point.characterize()
        point.name = routing_name(point)
        symmetry.calculate_symmetry(point)
        point.freq = point.reduced_freqs = [1000.] * max(
            0, 3 * point.natom - (5 if point.natom == 2 else 6))
        point.energy, point.zpe = -1., 0.
        points.append(point)
    parent, ion, hydrogen = points
    ion.energy, hydrogen.energy = -.49, -.49
    family = 'hom_sci' if charge < 0 else 'h2_elim_barrierless'
    name = f'{routing_name(parent)}_{family}_1_2'
    reaction = SimpleNamespace(instance_name=name, products=[ion, hydrogen],
        prod_opt=[SimpleNamespace(species=p) for p in (ion, hydrogen)],
        ts=copy.deepcopy(parent), do_vdW=False, mp2=0)
    parent.reac_obj, parent.reac_ts_done = [reaction], [-1]
    parent.reac_type, parent.reac_inst, parent.reac_name = [family], [[1, 0, 2]], [name]
    return parent, reaction


def parameters(directory, parent, mc, pes_mode):
    path = directory / 'input.json'
    path.write_text(json.dumps(dict(barrier_threshold=100., high_level=0,
        rotor_scan=0, multi_conf_tst=mc, conformer_search=mc, me=0, uq=0,
        epsilon=100., sigma=3., queuing='local', pes=pes_mode,
        charge=parent.charge, mult=parent.mult,
        structure=[value for symbol, xyz in zip(parent.atom, parent.geom)
                   for value in (str(symbol), *map(float, xyz))],
        TemperatureList=[300, 500, 1000], PressureList=[760])))
    return Parameters(str(path), show_warnings=False).par


def langevin_rate(products):
    # Atomic-unit k_L = 2*pi*|q|*sqrt(alpha/mu), converted to cm^3/s.
    ion, hydrogen = products
    mass_unit = physical_constants['electron mass'][0]
    reduced_mass = ion.mass * hydrogen.mass / (ion.mass + hydrogen.mass) * atomic_mass / mass_unit
    volume = physical_constants['Bohr radius'][0] ** 3
    time = physical_constants['atomic unit of time'][0]
    return 2. * np.pi * abs(ion.charge) * np.sqrt(5.437 / reduced_mass) * volume / time * 1.e6


def capture_rates(text):
    rows = text.split('Capture/Escape Rate Coefficients:', 1)[1].splitlines()
    rows = [row.split() for row in rows if row.split() and re.fullmatch(r'[\d.eE+\-]+', row.split()[0])]
    return np.array([float(row[-1]) for row in rows[:3]])


@pytest.mark.parametrize('charge', [-1, 1, 2])
@pytest.mark.parametrize('mc', [0, 1])
@pytest.mark.parametrize('pes_mode', [0, 1])
@pytest.mark.skipif(shutil.which('mess') is None, reason='Public MESS is not installed')
def test_public_mess_ion_h2_capture_matches_langevin(
        tmp_path, monkeypatch, charge, mc, pes_mode):
    parent, reaction = ion_h2_system(charge)
    assert reaction.products[0].sigma_ext == reaction.products[1].sigma_ext == 2
    par = parameters(tmp_path, parent, mc, pes_mode)
    worker = tmp_path / routing_name(parent) if pes_mode else tmp_path
    worker.mkdir(exist_ok=True)
    (worker / 'me').mkdir()
    monkeypatch.chdir(worker)
    MESS(par, parent).write_input(None)
    if pes_mode:
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
        product_names = sorted(routing_name(p) for p in reaction.products)
        product_key = '_'.join(product_names)
        parent_key = routing_name(parent)
        threshold = (sum(p.energy + p.zpe for p in reaction.products)
                     - parent.energy - parent.zpe) * constants.AUtoKCAL
        pes.create_mess_input(par, [parent_key], [product_key], [],
            [[parent_key, reaction.instance_name, product_names, threshold]], [],
            {parent_key: 0.}, {product_key: threshold},
            {parent_key: parent_key, product_key: parent_key}, parent.mass, False)
    text = Path('me/mess_0000.inp').read_text()
    assert text.count('AtomDistanceMin[angstrom] 0.7') == 1
    assert 'PotentialPowerExponent 4.' in text
    assert 'TSTLevel EJ' in text
    assert re.search(r'SymmetryFactor\s+4(?:\.0)?\s', text)
    result = subprocess.run([shutil.which('mess'), 'mess_0000.inp'], cwd='me',
        capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
    rates = capture_rates(Path('me/mess_0000.out').read_text())
    assert len(rates) == 3
    np.testing.assert_allclose(rates, langevin_rate(reaction.products), rtol=.005)
    np.testing.assert_allclose(rates, rates[0], rtol=.005)


def test_ion_h2_minimum_distance_finalization_preserves_explicit_setting():
    note = '! Ion + neutral H2: isotropic ion-induced-dipole capture; alpha(H2)=5.437 a.u.\n'
    ordinary = 'TemperatureList[K] 300\nModel\nEnd\n'
    assert finalize_mc_mess(ordinary) == ordinary
    assert finalize_mc_mess(ordinary + note) == ordinary + note
    geometry = 'Geometry[angstrom] 2\n H 0. 0. 0.\n H 0. 0. .740\n'
    formatted = finalize_mc_mess(ordinary + geometry)
    assert formatted.count('AtomDistanceMin[angstrom] 0.7') == 1
    assert finalize_mc_mess(formatted) == formatted
    for explicit in ('AtomDistanceMin[angstrom] 0.6\n', 'AtomDistanceMin[bohr] 1.0\n'):
        assert finalize_mc_mess(explicit + ordinary + geometry) == explicit + ordinary + geometry


@pytest.mark.parametrize('geometry', [
    'Geometry[angstrom] 2\n H 0. 0. 0.\n O 0. 0. .970\n',
    'Geometry[angstrom] 3\n H 0. 0. 0.\n H 0. 0. .740\n O 0. 1. 0.\n'])
def test_other_geometries_keep_the_existing_mess_distance_limit(geometry):
    assert finalize_mc_mess(geometry) == geometry


def ethane_h2_pathways(sites, pst_first=True):
    from kinbot.stereo_identity import canonical_identity

    parent, reaction = ion_h2_system(1, ethane=True)
    left = [i for i, el in enumerate(parent.atom) if el == 'H' and parent.bond[0, i]]
    right = [i for i, el in enumerate(parent.atom) if el == 'H' and parent.bond[1, i]]
    h1, h2 = left[:2]
    same_site = sites != 'vicinal'
    last = h2 if same_site else right[0]
    reaction.instance_name = f'{routing_name(parent)}_h2_elim_{h1+1}_{last+1}'
    parent.reac_type, parent.reac_name = ['h2_elim'], [reaction.instance_name]
    reaction.ts = copy.deepcopy(parent)
    reaction.ts.name = reaction.instance_name
    reaction.ts.energy = parent.energy + 30./constants.AUtoKCAL
    reaction.ts.wellorts = 1
    reaction.ts.optical_reference = canonical_identity(parent)
    reaction.ts.stereopath_id = 'ordinary'
    reaction.ts.stereopath_metadata = dict(schema='kinbot.stereopath.v1', id='ordinary',
        broken_bonds=[[0, h1], [0 if same_site else 1, last]], formed_bonds=[[h1, last]])
    reaction.ts.freq = reaction.ts.reduced_freqs = [-1000.] + [1000.] * (3*parent.natom - 7)
    declared = copy.copy(reaction)
    declared.instance_name = f'{routing_name(parent)}_h2_elim_barrierless_{h1+1}_{h2+1}'
    declared.ts = copy.deepcopy(parent)
    parent.reac_obj = [declared, reaction] if pst_first else [reaction, declared]
    saddles = [(reaction, 30.)]
    if sites == 'both':
        vicinal = copy.copy(reaction)
        vicinal.instance_name = f'{routing_name(parent)}_h2_elim_{h1+1}_{right[0]+1}'
        vicinal.ts = copy.deepcopy(reaction.ts)
        vicinal.ts.name = vicinal.instance_name
        vicinal.ts.energy = parent.energy + 25./constants.AUtoKCAL
        vicinal.ts.stereopath_metadata.update(broken_bonds=[[0, h1], [1, right[0]]],
                                              formed_bonds=[[h1, right[0]]])
        parent.reac_obj.insert(0 if pst_first else len(parent.reac_obj), vicinal)
        saddles.append((vicinal, 25.))
    parent.reac_type = ['h2_elim_barrierless' if point is declared else 'h2_elim'
                        for point in parent.reac_obj]
    parent.reac_inst = [[h1, 0, h2] if point is declared else [h1, 0, last]
                        for point in parent.reac_obj]
    parent.reac_name = [point.instance_name for point in parent.reac_obj]
    parent.reac_ts_done = [-1] * len(parent.reac_obj)
    return parent, reaction, declared, saddles


@pytest.mark.parametrize('mc', [0, 1])
@pytest.mark.parametrize('pes_mode', [0, 1])
@pytest.mark.parametrize('pst_first', [False, True])
@pytest.mark.parametrize('sites', ['geminal', 'vicinal', 'both'])
@pytest.mark.skipif(shutil.which('mess') is None, reason='Public MESS is not installed')
def test_public_mess_accepts_h2_with_an_ordinary_saddle(
        tmp_path, monkeypatch, mc, pes_mode, pst_first, sites):
    parent, reaction, declared, saddles = ethane_h2_pathways(sites, pst_first)
    par = parameters(tmp_path, parent, mc, pes_mode)
    same_site = sites != 'vicinal'
    worker = tmp_path/routing_name(parent) if pes_mode else tmp_path
    worker.mkdir(exist_ok=True)
    (worker/'me').mkdir()
    monkeypatch.chdir(worker)
    MESS(par, parent).write_input(None)
    if pes_mode:
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
        product_names = sorted(routing_name(p) for p in reaction.products)
        product_key, parent_key = '_'.join(product_names), routing_name(parent)
        threshold = (sum(p.energy+p.zpe for p in reaction.products)
                     - parent.energy-parent.zpe)*constants.AUtoKCAL
        pst = [[parent_key, declared.instance_name, product_names, threshold]]
        def export(selected, barrierless):
            pes.create_mess_input(par, [parent_key], [product_key],
                [[parent_key, r.instance_name, product_names, energy] for r, energy in selected],
                barrierless, [], {parent_key: 0.}, {product_key: threshold},
                {parent_key: parent_key, product_key: parent_key}, parent.mass, False)
        if same_site:
            # The saved PST must remain available when PES excludes the matching saddle.
            export([], pst)
            assert Path('me/mess_0000.inp').read_text().count('Core PhaseSpaceTheory') == 1
        export(saddles, [] if same_site else pst)
    text = Path('me/mess_0000.inp').read_text()
    assert text.count('AtomDistanceMin[angstrom] 0.7') == 1
    assert text.count('Core PhaseSpaceTheory') == int(not same_site)
    assert ('Union ! 2 reaction pathways' in text) == (sites != 'geminal')
    if sites == 'both':
        assert re.search(r'ZeroEnergy\[kcal/mol\]\s+25\.', text)
        assert re.search(r'ZeroEnergy\[kcal/mol\]\s+30\.', text)
    assert len(re.findall(r'^\s*Bimolecular\s+', text, re.M)) == 1
    assert len(re.findall(r'^\s*Barrier\s+', text, re.M)) == 1
    result = subprocess.run([shutil.which('mess'), 'mess_0000.inp'], cwd='me',
        capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout+result.stderr


def test_phase_space_barriers_use_one_fragment_model_for_direct_and_complex_h2_loss(
        tmp_path, monkeypatch):
    from kinbot.mess_networks import split_model

    parent, saddle, pst, _ = ethane_h2_pathways('vicinal')
    saddle.do_vdW = True
    complex_ = copy.copy(parent)
    complex_.name = saddle.instance_name + '_IRC_F_prod'
    complex_.energy = -.997
    saddle.irc_prod_opt = SimpleNamespace(species=complex_)
    # The other site optimized the same fragments independently at a different energy.
    pst.prod_opt = copy.deepcopy(pst.prod_opt)
    pst.prod_opt[0].species.energy -= 2. / constants.AUtoKCAL
    par = parameters(tmp_path, parent, mc=0, pes_mode=0)
    par.update(uq_n=2, uq=1, me_skip_vdW=0)
    monkeypatch.chdir(tmp_path)
    Path('me').mkdir()
    MESS(par, parent).write_input(None)
    for index in (0, 1):
        _, blocks, _ = split_model(Path(f'me/mess_{index:04}.inp').read_text())
        thresholds = [float(re.search(r'ZeroEnergy\[kcal/mol\]\s+(\S+)', block)[1])
                      for block in blocks if 'Core PhaseSpaceTheory' in block]
        fragments, = [block for block in blocks if re.search(r'^\s*Bimolecular\s', block, re.M)]
        energy = float(re.search(r'GroundEnergy\[kcal/mol\]\s+(\S+)', fragments)[1])
        assert thresholds == [energy, energy]


def test_charged_h2_does_not_receive_neutral_h2_polarizability(tmp_path, monkeypatch, caplog):
    parent, reaction = ion_h2_system(1)
    products = []
    for original, charge in zip(reaction.products, (0, 1)):
        point = StationaryPoint('product', charge, 2,
            atom=original.atom, geom=original.geom.copy())
        if point.natom == 2:
            point.geom[1, 2] = 1.06
        point.characterize()
        point.name = routing_name(point)
        symmetry.calculate_symmetry(point)
        point.freq = point.reduced_freqs = list(original.freq)
        point.energy, point.zpe = original.energy, original.zpe
        products.append(point)
    reaction.products = products
    reaction.prod_opt = [SimpleNamespace(species=p) for p in products]
    par = parameters(tmp_path, parent, 0, 0)
    monkeypatch.chdir(tmp_path)
    Path('me').mkdir()
    MESS(par, parent).write_input(None)
    text = Path('me/mess_0000.inp').read_text()
    assert 'PotentialPrefactor[au] 0.6' in text
    assert 'PotentialPowerExponent 6.' in text
    assert re.search(r'Core PhaseSpaceTheory[\s\S]*?SymmetryFactor\s+4(?:\.0)?\s', text)
    assert '! Ion + neutral H2:' not in text
    message = ('Charged H2 product: retaining generic -0.6/R6 PST; '
               'ion-induced-dipole capture requires the polarizability of the neutral partner.')
    assert '! WARNING: ' + message in text
    assert message in caplog.text


@pytest.mark.parametrize('charge', [-1, 1, 2])
def test_ion_h2_potential_is_independent_of_product_order(tmp_path, charge):
    parent, reaction = ion_h2_system(charge)
    writer = MESS(parameters(tmp_path, parent, 0, 0), parent)
    forward = writer._phase_space_models(reaction.products, 'N1H4', 0., 0., 1., 1.)
    reverse = writer._phase_space_models(reaction.products[::-1], 'N1H4', 0., 0., 1., 1.)
    for text in (forward, reverse):
        assert f'PotentialPrefactor[au] {2.7185 * charge**2:g}' in text
        assert 'PotentialPowerExponent 4.' in text
        assert re.search(r'SymmetryFactor\s+4(?:\.0)?\s', text)
        assert '! Ion + neutral H2:' in text


@pytest.mark.parametrize('pes_mode', [0, 1])
def test_ion_h2_mc_members_keep_their_absolute_rotational_optical_divisors(
        tmp_path, monkeypatch, pes_mode):
    from kinbot.mess import writer_members

    parent, reaction = ion_h2_system(1)
    ion, _ = reaction.products
    base = representative_record(ion)
    # Analytic member weights isolate the absolute product divisor from
    # the existing ratios between members and their selected parent.
    alternative = replace(base, index=2,
        zero_energy_hartree=base.zero_energy_hartree + 1. / constants.AUtoKCAL,
        sigma_ext=1, remaining_optical_weight=2.)

    def members(point, population, **kwargs):
        return {0: base, 2: alternative} if point is ion else writer_members(
            point, population, **kwargs)

    monkeypatch.setattr('kinbot.mess.writer_members', members)
    writer = MESS(parameters(tmp_path, parent, 1, pes_mode), parent)
    energy = '{ground_energy}' if pes_mode else 10.
    text = writer._phase_space_models(reaction.products, 'N1H4', energy, 0., 1., 1.)
    divisors = [float(value) for value in re.findall(r'SymmetryFactor\s+([-+\d.eE]+)', text)]
    # H2 has divisor 2: 2*(2/1)=4 and 2*(1/2)=1 for the two ion members.
    assert divisors == [4., 1.]
    assert text.count('PotentialPowerExponent 4.') == 2


def test_pst_cannot_silently_drop_a_third_fragment():
    parent, reaction = ion_h2_system(1)
    writer = MESS(dict(multi_conf_tst=0, pes=0), parent)
    with pytest.raises(ValueError, match='exactly two fragments; got 3'):
        writer._phase_space_models(reaction.products+[reaction.products[1]],
                                   'CH4', 0., 0., 1., 1.)


@pytest.mark.parametrize('parent_formula,fragment,divisor', [
    ('CH4', 'H', 6), ('C2H6', 'CH3', 72),
])
def test_neutral_homolysis_counts_fragment_rotations_and_exchange(
        tmp_path, monkeypatch, parent_formula, fragment, divisor):
    from tests.test_complex_mess import species

    parent = species(parent_formula)
    methyl, other = species('CH3', 2), species(fragment, 2)
    methyl.energy = other.energy = parent.energy / 2
    name = routing_name(parent) + '_hom_sci_1_2'
    reaction = SimpleNamespace(instance_name=name, products=[methyl, other],
        prod_opt=[SimpleNamespace(species=p) for p in (methyl, other)],
        ts=copy.deepcopy(parent), do_vdW=False, mp2=0)
    parent.reac_obj, parent.reac_ts_done = [reaction], [-1]
    parent.reac_type, parent.reac_inst, parent.reac_name = ['hom_sci'], [[0, 1]], [name]
    par = parameters(tmp_path, parent, 0, 0)
    monkeypatch.chdir(tmp_path)
    Path('me').mkdir()
    writer = MESS(par, parent)
    writer.write_input(None)
    text = Path('me/mess_0000.inp').read_text()
    barrier = text.split('Core PhaseSpaceTheory', 1)[1]
    assert 'TSTLevel EJ' in barrier
    assert re.search(rf'SymmetryFactor\s+{divisor}(?:\.0)?\s', barrier)

    if shutil.which('mess') is None:
        pytest.skip('Public MESS is not installed')
    writer.par['run_me'] = 1
    writer.run()
    rates = capture_rates(Path('me/mess_0000.out').read_text())

    # Integrating the capture cross section for -C6/R^6 over relative
    # velocities gives k(T) proportional to T^(1/6). Only one of the four
    # spin states feeds the singlet well. The rate of ethane formation
    # counts each pair of identical methyl radicals once.
    from math import gamma, pi
    mu = methyl.mass * other.mass / (methyl.mass + other.mass)
    mu *= atomic_mass / physical_constants['electron mass'][0]
    kT = np.array(par['TemperatureList']) * physical_constants['Boltzmann constant in eV/K'][0]
    kT /= physical_constants['Hartree energy in eV'][0]
    expected = 1.5 * pi * (2 * 0.6)**(1/3) * np.sqrt(8/(pi*mu)) * gamma(5/3) * kT**(1/6)
    expected *= (physical_constants['Bohr radius'][0]**3 * 1e6
                 / physical_constants['atomic unit of time'][0])
    expected /= 8 if fragment == 'CH3' else 4
    np.testing.assert_allclose(rates, expected, rtol=.005)


def test_mirror_stereoisomers_are_distinct_fragments_for_exchange(tmp_path):
    parent, _ = ion_h2_system(1)
    pair = []
    for smiles in ('C[C@H](O)CC', 'C[C@@H](O)CC'):
        fragment = StationaryPoint('butanol', 0, 1, smiles=smiles)
        fragment.characterize()
        symmetry.calculate_symmetry(fragment)
        fragment.energy, fragment.zpe = -1., 0.
        fragment.freq = fragment.reduced_freqs = [500.] * (3 * fragment.natom - 6)
        pair.append(fragment)
    writer = MESS(parameters(tmp_path, parent, 0, 0), parent)
    assert pair[0].chemid == pair[1].chemid
    for fragments, exchange in ((pair, 1), ([pair[0], pair[0]], 2)):
        block = writer._phase_space_models(fragments, 'C8H20O2', 0., 0., 1., 1.)
        assert re.search(rf'SymmetryFactor\s+{exchange}(?:\.0)?\s', block)


def test_mirror_h2_losses_keep_the_same_site_after_atom_renumbering():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from kinbot.reaction_path import h2_site_labels

    # The two CH2 groups in O-protonated 2-fluorobutan-1-ol are inequivalent.
    molecule = Chem.AddHs(Chem.MolFromSmiles('[OH2+]C[C@H](F)CC'))
    assert AllChem.EmbedMolecule(molecule, randomSeed=23) == 0
    symbols = np.array([a.GetSymbol() for a in molecule.GetAtoms()])
    geom = molecule.GetConformer().GetPositions()
    indices = np.arange(len(symbols))
    labels = []
    for order, x in ((indices, 1), (indices[::-1], -1)):
        point = StationaryPoint('fluorobutanol', 1, 1, atom=symbols[order],
                                geom=geom[order] * [x, 1, 1])
        point.characterize()
        sites = {}
        for i in (1, 4):
            carbon = list(order).index(i)
            h1, h2 = [j for j, atom in enumerate(point.atom)
                      if atom == 'H' and point.bond[carbon, j]]
            sites[i] = (h1, carbon, h2)
        labels.append(h2_site_labels(point, ({'fragments': sites}, sites)))
    assert labels[0] == labels[1]
    assert labels[0][1] != labels[0][4]
