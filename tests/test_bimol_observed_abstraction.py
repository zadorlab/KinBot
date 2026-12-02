"""Classify observed H transfers without changing their original search targets."""
import copy
import json
from types import SimpleNamespace as NS

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from kinbot import bimol
from kinbot.irc import IRC, BimolecularIRCResult
from kinbot.parameters import Parameters
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.stationary_pt import StationaryPoint


def _reactants(first_smiles, second_smiles, first_mult, second_mult):
    fragments = []
    for i, (smiles, mult) in enumerate(((first_smiles, first_mult),
                                       (second_smiles, second_mult))):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=312) == 0
        point = StationaryPoint(f'fragment_{i}', 0, mult,
            atom=[atom.GetSymbol() for atom in mol.GetAtoms()],
            geom=mol.GetConformer().GetPositions() + [10. * i, 0., 0.])
        point.characterize()
        point.energy, point.zpe = -1., .01
        fragments.append(point)
    a, b = fragments
    parent = StationaryPoint('reactants', 0, 2,
        atom=list(a.atom) + list(b.atom), geom=np.vstack([a.geom, b.geom]),
        fragA=a, fragB=b)
    parent.characterize()
    parent.energy, parent.zpe = -2., .02
    return parent


def _enumerate(species, tmp_path):
    source = tmp_path / 'input.json'
    source.write_text(json.dumps({'barrier_threshold': 50.}))
    parameters = Parameters(str(source)).par
    parameters['bimol'] = 1
    finder = ReactionFinderBimol(species, parameters, None)
    finder.find_reactions()
    return species.reac_obj


def _transferred_product(species, abstractor, hydrogen):
    geom = species.geom.copy()
    neighbors = np.flatnonzero(species.bond01[abstractor])
    if len(neighbors):
        existing = geom[neighbors[0]] - geom[abstractor]
        axis = np.array([1., 0., 0.])
        if abs(np.dot(existing / np.linalg.norm(existing), axis)) > .8:
            axis = np.array([0., 1., 0.])
        direction = np.cross(existing, axis)
        direction /= np.linalg.norm(direction)
    else:
        direction = np.array([0., 1., 0.])
    distance = .74 if species.atom[abstractor] == 'H' else .97
    geom[hydrogen] = geom[abstractor] + distance * direction
    product = StationaryPoint('observed_product', species.charge, species.mult,
                              atom=species.atom, geom=geom)
    product.characterize()
    return product


