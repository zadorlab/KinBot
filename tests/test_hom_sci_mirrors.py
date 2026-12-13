"""C–Cl scission of R/S 1-chloro-2-fluoropropane in a multiwell MESS input."""

import copy
import logging
from types import SimpleNamespace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot import pes, symmetry
from kinbot.mess import MESS
from kinbot.mess_mirrors import complete_mirror_channels
from kinbot.mess_networks import _HEADER, split_model
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import canonical_identity
from tests.test_ion_h2_pst import parameters


def molecule(smiles, mult, energy, mirror):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=5) == 0
    coords = mol.GetConformer().GetPositions()
    if mirror:
        coords[:, 0] *= -1
    point = StationaryPoint(smiles, 0, mult, atom=[a.GetSymbol() for a in mol.GetAtoms()],
                            geom=coords)
    point.characterize()
    point.name = routing_name(point)
    symmetry.calculate_symmetry(point)
    # Assigned energies and frequencies exercise the writer without a QC job.
    point.freq = point.reduced_freqs = [650.] * max(0, 3 * point.natom - 6)
    point.energy, point.zpe = energy, 0.
    return point


def cleavage(mirror, route, *, product_mirror=None):
    parent = molecule('C[C@H](F)CCl', 1, -150., mirror)
    radical = molecule('C[C@H](F)[CH2]', 2, -100.,
                       mirror if product_mirror is None else product_mirror)
    chlorine = molecule('[Cl]', 2, -49.93, False)
    products = [radical, chlorine]
    family = 'hom_sci' if route == 'hom_sci' else 'test_saddle'
    name = f'{parent.name}_{family}_4_5'
    ts = copy.deepcopy(parent)
    if route in ('saddle', 'complex'):
        ts.name, ts.wellorts, ts.energy = name, 1, parent.energy + .1
        ts.optical_reference = canonical_identity(parent)
        ts.stereopath_id = 'ordinary'
        ts.stereopath_metadata = {'schema': 'kinbot.stereopath.v1', 'id': 'ordinary'}
        ts.freq = ts.reduced_freqs = [-600.] + ts.freq[1:]
    reaction = SimpleNamespace(instance_name=name, ts=ts, products=products,
                               prod_opt=[SimpleNamespace(species=p) for p in products],
                               do_vdW=route == 'complex', mp2=0)
    if reaction.do_vdW:
        complex_well = copy.deepcopy(parent)
        axis = complex_well.geom[4] - complex_well.geom[3]
        complex_well.geom[4] = complex_well.geom[3] + 3.6 * axis / np.linalg.norm(axis)
        complex_well.characterize()
        symmetry.calculate_symmetry(complex_well)
        complex_well.name, complex_well.energy = name + '_IRC_F_prod', parent.energy + .06
        reaction.irc_prod = complex_well
        reaction.irc_prod_opt = SimpleNamespace(species=complex_well)
    parent.reac_obj = [reaction] if route else []
    parent.reac_ts_done = [-1] if route else []
    parent.reac_name = [name] if route else []
    parent.reac_type = [family] if route else []
    parent.reac_inst = [[3, 4]] if route else []
    return parent, reaction


@pytest.mark.parametrize('population, copies', [('specified', 2), ('racemic', 1)])
@pytest.mark.parametrize('second_route, skip_complex', [
    (None, 0), ('hom_sci', 0), ('saddle', 0), ('complex', 0), ('complex', 1),
    ('saddle_to_first_product', 0)])
def test_chiral_homolysis_in_pes(tmp_path, monkeypatch, population, copies,
                                second_route, skip_complex):
    """A calculated C–Cl saddle replaces an estimated C–Cl exit in either mirror."""
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    wells, fragments, saddles, scissions, complexes = [], [], [], [], []
    well_energies, product_energies, source = {}, {}, {}
    for mirror, route in ((False, 'hom_sci'), (True, second_route)):
        if route == 'saddle_to_first_product':
            route = 'saddle'
            parent, reaction = cleavage(mirror, route, product_mirror=False)
        else:
            parent, reaction = cleavage(mirror, route)
        settings = dict(parameters(tmp_path, parent, 0, 1), optical_population=population,
                        me_skip_vdW=skip_complex)
        worker = tmp_path / parent.name
        worker.mkdir()
        (worker / 'me').mkdir()
        monkeypatch.chdir(worker)
        MESS(settings, parent).write_input(None)
        wells.append(parent.name)
        well_energies[parent.name] = 0.
        source[parent.name] = parent.name
        if route is None:
            continue
        names = sorted(p.name for p in reaction.products)
        pair = '_'.join(names)
        if pair not in fragments:
            fragments.append(pair)
            # This test calls the assembler without PES energy selection.
            # Both workers have the same fragments, only the first has PST.
            source[pair] = parent.name
        product_energies[pair] = 44.
        row = [parent.name, reaction.instance_name, names]
        if route == 'complex':
            complex_name = reaction.irc_prod.name
            wells.append(complex_name)
            well_energies[complex_name] = 38.
            source[complex_name], source[pair] = parent.name, complex_name
            complexes.append(row + [60., 38., 'vdW_IRC_F_prod'])
        elif route == 'saddle':
            saddles.append(row + [60.])
        else:
            scissions.append(row + [44.])
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'me').mkdir()
    pes.create_mess_input(settings, wells, fragments, saddles, scissions, complexes,
                          well_energies, product_energies, source, parent.mass, False)

    barriers = []
    for path in (tmp_path / 'me').glob('*.inp'):
        _, blocks, _ = split_model(path.read_text())
        barriers.extend(b for b in blocks if _HEADER.search(b)[1] == 'Barrier')
    different_route = second_route == 'saddle_to_first_product'
    has_saddle = second_route in ('saddle', 'complex') or different_route
    # A retained complex has a PST exit of its own. A direct PST in parallel
    # would count the same C–Cl cleavage twice.
    has_pst = not has_saddle or (second_route == 'complex' and not skip_complex) or different_route
    assert sum('Core PhaseSpaceTheory' in b for b in barriers) == copies * has_pst
    assert sum('ImaginaryFrequency[' in b for b in barriers) == copies * has_saddle
    assert sum('Union !' in b for b in barriers) == int(different_route and population == 'racemic')


def test_isomerization_before_scission_preserves_the_direct_scission():
    from tests.test_mess_racemates import barrier, bimol, network, well

    # Isomers A and B both lose a fragment and both give P + H.
    # The calculated A → B isomerization is not a calculated cleavage of A.
    bounds = (('R', 'S'), ('B', 'B'), ('P_H', 'Q_H'))
    reactant, intermediate, products = bounds
    pst = '  RRHO\n  Core PhaseSpaceTheory\n  End\n  ZeroEnergy[kcal/mol] 40\n  End ! RRHO\n'
    result = complete_mirror_channels(network(
        well('r', *reactant), well('b', *intermediate), bimol('p', 'P', 'Q', 'H'),
        barrier('direct', 'r', 'p', reactant + products, path='hom_sci', models=pst),
        barrier('rearrange', 'r', 'b', reactant + intermediate, path='ordinary'),
        barrier('other_scission', 'b', 'p', intermediate + products, path='hom_sci', models=pst)))
    assert result.count('Core PhaseSpaceTheory') == 2
    assert result.count('Barrier ') == 3
