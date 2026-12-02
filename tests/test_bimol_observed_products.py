"""Keep observed products without changing the original attachment search."""
import copy
from importlib import import_module
from types import SimpleNamespace as NS

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot import bimol
from kinbot.bimol_rate_models import prepare_models
from kinbot.irc import IRC, BimolecularIRCResult
from kinbot.reaction_path import prepare_stereopath
from kinbot.reactions.reac_abstraction import Abstraction
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import endpoint_configuration_allowed
from tests.test_bimol_addition import pair, enumerate_sites
from tests.test_bimol_counting_contract import saved_network


def addition_product(species, radical, attacked):
    bonds = species.bond.copy()
    partner = next(i for i, order in enumerate(bonds[attacked]) if order > 1)
    bonds[attacked, partner] -= 1
    bonds[partner, attacked] -= 1
    bonds[radical, attacked] = bonds[attacked, radical] = 1
    mol = Chem.RWMol()
    for symbol in species.atom:
        atom = Chem.Atom(str(symbol))
        atom.SetNoImplicit(True)
        mol.AddAtom(atom)
    types = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    for i, j in zip(*np.nonzero(np.triu(bonds, 1))):
        mol.AddBond(int(i), int(j), types[bonds[i, j]])
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    assert AllChem.EmbedMolecule(mol, randomSeed=29) == 0
    AllChem.UFFOptimizeMolecule(mol)
    product = StationaryPoint('adduct', species.charge, species.mult,
        atom=species.atom, geom=mol.GetConformer().GetPositions())
    product.characterize()
    return product


def test_equivalent_ring_attachment_passes_l0_and_final_irc(tmp_path, monkeypatch):
    species = pair('C1=CCC1', '[OH]')
    enumerate_sites(species)
    reaction = species.reac_obj[0]
    target = list(reaction.instance)
    data = reaction.get_bimol_search_data()
    other = next(choice for choice in data['equivalent_bond_changes']
                 if choice['instance'] != target)
    radical, attacked = other['instance']
    product = addition_product(species, radical, attacked)
    product_check = import_module(data['family_module']).product_matches
    assert not bimol.matches_expected_product(species, product.geom,
        data['formed_bonds'], [], product_check)
    assert bimol.matches_expected_product(species, product.geom,
        data['formed_bonds'], [], product_check, data['equivalent_bond_changes'])

    endpoints = [dict(state=state, converged=True, geometry_angstrom=point.geom.tolist())
                 for state, point in (('reactant', species), ('unexpected', product))]
    monkeypatch.setattr(bimol, '_irc_endpoints', lambda *args: copy.deepcopy(endpoints))
    checked = bimol.validate_candidate(species, species.geom, data['formed_bonds'], [],
        None, tmp_path, search_kwargs={'equivalent_bond_changes': data['equivalent_bond_changes']},
        product_check=product_check)
    assert checked['valid'] and checked['product_matches_expected']
    reaction.qc = NS(for_level=lambda level: reaction.qc,
        get_qc_geom=lambda name, *args, **kwargs: (
            0, species.geom if '_IRC_F_' in name else product.geom))
    result = IRC(reaction, {'bimol': 1}).irc2stationary_pt()
    assert isinstance(result, BimolecularIRCResult) and result.product_matches_expected

    reaction.ts = copy.deepcopy(species)
    reaction.irc_reactant, reaction.irc_prod = species, product
    bimol.update_ts_topology_from_irc(reaction)
    assert reaction.instance == target
    assert reaction.observed_site['instance'] == [radical, attacked]
    assert reaction.observed_site['site_degeneracy'] == 2
    assert reaction.observed_site['site_tuples'] == reaction.site_tuples
    original = copy.deepcopy((reaction.ts.dihed, reaction.ts.conf_dihed))
    assert reaction.prepare_hir_rotors() is None
    assert (reaction.ts.dihed, reaction.ts.conf_dihed) == original


def test_addition_search_finding_abstraction_uses_the_abstraction_site_class():
    species = pair('C=C', '[OH]')
    enumerate_sites(species)
    addition = species.reac_obj[0]
    target = list(addition.instance)
    oxygen = species.fragA.natom
    hydrogen = next(i for i, atom in enumerate(species.atom)
                    if atom == 'H' and species.bond01[0, i])
    abstraction = Abstraction(species, None, {}, [oxygen, hydrogen, 0], 'abstraction')
    abstraction.site_members = {'abstractor': [oxygen], 'transferred_atom': [hydrogen]}
    abstraction.site_relations = {role: 'singleton' for role in abstraction.site_members}
    abstraction.site_degeneracy, abstraction.stereopath_id = 1, 'abstraction-site'
    species.reac_obj.append(abstraction)
    product_geom = species.geom.copy()
    product_geom[hydrogen] = product_geom[oxygen] + [0., .97, 0.]
    addition.irc_prod = StationaryPoint('abstraction_product', 0, 2,
        atom=species.atom, geom=product_geom)
    addition.irc_prod.characterize()
    addition.irc_reactant = species
    addition.ts = copy.deepcopy(species)
    bimol.update_ts_topology_from_irc(addition)
    assert addition.instance == target and addition.family_name == 'R_Addition_MultipleBond'
    observed = addition.observed_site
    assert observed['instance'] == abstraction.instance
    assert observed['family_name'] == 'abstraction'
    assert observed['site_degeneracy'] == 1 and observed['site_tuples'] is None
    rotor = addition.prepare_hir_rotors()
    assert rotor is not None and hydrogen not in rotor
    assert addition.hir_transfer == [oxygen, hydrogen, 0]
    assert all(hydrogen not in torsion for torsion in addition.ts.dihed)


def test_unenumerated_products_survive_network_and_rate_preparation():
    network = saved_network()
    reaction = network.species.reac_obj[0]
    original_instance = list(reaction.instance)
    original_degeneracy = reaction.site_degeneracy
    # No matching enumerated search remains, as for an incidental pathway
    # belonging to a reaction family that KinBot has not enumerated.
    templates = network.species.reac_obj
    for completed in templates:
        prepare_stereopath(completed.ts, completed.irc_reactant, completed.irc_prod)
    network.species.reac_obj = [NS(bimol_search=False)]
    observed_atoms = sorted({a for pairs in reaction.actual_bond_changes.values()
                             for pair in pairs for a in pair})
    bimol.assign_observed_site(reaction)
    network.species.reac_obj = templates
    assert reaction.observed_site['family_name'] == 'bimolecular'
    assert reaction.observed_site['site_degeneracy'] == 1
    assert list(reaction.instance) == original_instance
    assert reaction.site_degeneracy == original_degeneracy
    reaction.product_matches_expected = False
    network.transitions.clear()
    network._cluster_transitions(templates)
    observed = next(t for t in network.transitions if not t['product_matches_expected'])
    assert observed['family'] == 'bimolecular' and observed['degeneracy'] == 1
    assert observed['reaction'].instance == observed_atoms
    assert list(reaction.instance) == original_instance
    network.par.update(rotor_scan=1, multi_conf_tst=0)
    network._select_hir_models()
    assert observed['hir_selection']['selected']
    models = prepare_models(network)
    assert len(models['pathways']) == 2 and not models['warnings']
    assert observed['id'] in {path['id'] for path in models['pathways']}


def test_unassigned_double_bond_is_not_an_inversion_in_bimol(monkeypatch):
    stable = Chem.MolFromSmiles('F/C=C/Cl')
    unassigned = Chem.Mol(stable)
    bond = next(b for b in unassigned.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
    bond.SetStereo(Chem.BondStereo.STEREOANY)
    endpoint = NS(geom='stable')
    geometries = {'stable': stable, 'reference': unassigned, 'observed': stable}
    monkeypatch.setattr('kinbot.stereo_identity._molecules', lambda species, geom: [geometries[geom]])
    assert not endpoint_configuration_allowed(endpoint, 'reference', 'observed')
    assert endpoint_configuration_allowed(endpoint, 'reference', 'observed', definite_only=True)
    geometries['reference'] = Chem.MolFromSmiles('F/C=C\\Cl')
    assert not endpoint_configuration_allowed(endpoint, 'reference', 'observed', definite_only=True)


def test_export_keeps_both_isomer_geometries(tmp_path):
    # An isomerization of the adduct has product bonding in both directions.
    for direction in ('forward', 'reverse'):
        path = tmp_path / f'irc_{direction}'
        path.mkdir()
        (path / 'endpoint.xyz').write_text(direction)
    target = tmp_path / 'export'
    saddle_dir = target / 'l0_ts_pair'
    saddle_dir.mkdir(parents=True)
    (saddle_dir / 'product.xyz').write_text('old reverse copy')
    validation = dict(endpoints=[dict(state='product', direction=direction)
                                 for direction in ('reverse', 'forward')])
    candidate = dict(geometry=[[0., 0., 0.]], directory=str(tmp_path))
    rep = dict(cluster_id='pair', candidate=candidate, validation=validation,
               validation_directory=tmp_path, reaction=NS(instance=[], instance_name='pair'),
               members=[])
    bimol.export_validated_l0(NS(atom=['H']), [rep], target, append=True)
    assert (saddle_dir / 'product_1.xyz').read_text() == 'forward'
    assert (saddle_dir / 'product_2.xyz').read_text() == 'reverse'
    assert not (saddle_dir / 'product.xyz').exists()

    # Old exports can retain the validation coordinates after worker cleanup.
    from ase.io import read
    for i, item in enumerate(validation['endpoints']):
        item['geometry_angstrom'] = [[float(i), 0., 0.]]
        (tmp_path / ('irc_' + item['direction']) / 'endpoint.xyz').unlink()
    bimol.export_validated_l0(NS(atom=['H']), [rep], target, append=True)
    assert read(saddle_dir / 'product_1.xyz').positions[0, 0] == 1.
    assert read(saddle_dir / 'product_2.xyz').positions[0, 0] == 0.
