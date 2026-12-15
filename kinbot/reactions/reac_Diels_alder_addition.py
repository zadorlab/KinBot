import copy
import logging

import numpy as np
from ase import Atoms
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from kinbot.geometry import covalent_bonds
from kinbot.molecular_symmetry import proper_rmsd
from kinbot.reac_General import GeneralReac
from kinbot.stereo_identity import _molecules

logger = logging.getLogger('KinBot')


def _is_boat(molecule, ring):
    # C3 and C6 must lie on the same side of the C1=C2, C4--C5 plane.
    conf = molecule.GetConformer()
    coords = conf.GetPositions()[list(ring)]
    plane = coords[[0, 1, 3, 4]]
    center = plane.mean(axis=0)
    normal = np.linalg.svd(plane - center)[2][-1]
    h3, h6 = (coords[[2, 5]] - center) @ normal
    return (h3 * h6 > 0 and min(abs(h3), abs(h6)) > .25
            and np.mean(((plane - center) @ normal) ** 2) < .12 ** 2
            and abs(rdMolTransforms.GetDihedralDeg(conf, *ring[2:6])) < 12.)


def _configuration(molecule):
    # Index-specific tags also detect exchange of two stereocentres in a meso ring.
    return ([(a.GetChiralTag(), a.GetAtomMapNum()) for a in molecule.GetAtoms()],
            [b.GetStereo() for b in molecule.GetBonds()])


def _fold(molecule, properties, ring, targets):
    trial = Chem.Mol(molecule)
    conf = trial.GetConformer()
    torsions = []
    for start, target in targets:
        indices = tuple(ring[(start + i) % 6] for i in range(4))
        initial = rdMolTransforms.GetDihedralDeg(conf, *indices)
        shift = (target - initial + 180.) % 360. - 180.
        torsions.append((indices, initial, shift))
    for step in range(1, 9):
        field = AllChem.MMFFGetMoleculeForceField(trial, properties)
        if field is None:
            return None
        for indices, initial, shift in torsions:
            angle = (initial + step * shift / 8 + 180.) % 360. - 180.
            field.MMFFAddTorsionConstraint(*indices, False, angle - .35, angle + .35, .35)
        status = field.Minimize(maxIts=1000, forceTol=1.e-4)
    if status == 0 and np.isfinite(conf.GetPositions()).all() and _is_boat(trial, ring):
        return conf.GetPositions()
    return None


class DielsAlder(GeneralReac):
    max_step = 1
    scan = 0
    skip = 0
    family_name = 'dielsalder'

    def prepare_opening(self, geom):
        """Fold a flexible cyclohexene before applying the two opening distances."""
        ring = tuple(map(int, self.instance))
        atoms = np.asarray(self.species.atom)
        if len(ring) != 6 or any(atoms[i] != 'C' for i in ring):
            return geom
        view = copy.copy(self.species)
        # MMFF needs the molecule's charge at the correct atoms.
        if sum(getattr(view, 'formal_charges', ())) != view.charge:
            return geom
        forms = ([self.reactant_bond] if hasattr(self, 'reactant_bond') else view.bonds)
        for bonds in forms:
            if [bonds[i, j] for i, j in zip(ring, ring[1:] + ring[:1])] == [2, 1, 1, 1, 1, 1]:
                break
        else:
            return geom
        view.bonds = [bonds]
        try:
            molecule = _molecules(view, geom)[0]
            if any(molecule.GetRingInfo().NumAtomRings(i) != 1 for i in ring) or _is_boat(molecule, ring):
                return geom
            configuration = _configuration(molecule)
            Chem.SanitizeMol(molecule)
            properties = AllChem.MMFFGetMoleculeProperties(molecule)
        except (ValueError, RuntimeError, np.linalg.LinAlgError):
            return geom
        if properties is None:
            return geom

        expected = set(zip(*np.nonzero(np.triu(bonds, 1))))
        heavy = atoms != 'H'
        best = geom
        displacement = np.inf
        # C3--C4--C5--C6 at zero can fold either way. Substituents can favour
        # an alternative reached by guiding the C1 and C4 torsions as well.
        for targets in ([(2, 0.)], [(0, 44.), (2, 0.), (3, 44.), (5, 0.)],
                        [(0, -44.), (2, 0.), (3, -44.), (5, 0.)]):
            try:
                coords = _fold(molecule, properties, ring, targets)
                if coords is None or covalent_bonds(Atoms(atoms, positions=coords)) != expected:
                    continue
                if _configuration(_molecules(view, coords)[0]) != configuration:
                    continue
                rmsd = proper_rmsd(np.asarray(geom)[heavy], coords[heavy])
            except (ValueError, RuntimeError, np.linalg.LinAlgError):
                continue
            if rmsd < displacement:
                best, displacement = coords, rmsd
        if np.isfinite(displacement):
            logger.info('%s: folded the cyclohexene for opening (heavy-atom RMS '
                        'displacement %.3f angstrom).', self.instance_name, displacement)
        return best

    def get_constraints(self, step, geom):
        fix, change, release = [], [], []
        if step < self.max_step:
            self.fix_bonds(fix)
        if step == 0:
            self.set_bond(2, 3, 2.0, change)
            self.set_bond(4, 5, 2.0, change)
        self.clean_constraints(change, fix)
        return step, fix, change, release
