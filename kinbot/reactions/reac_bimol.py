"""Base class for force-guided bimolecular reaction families."""

import numpy as np

from kinbot import geometry
from kinbot.reac_General import GeneralReac
from kinbot.stationary_pt import StationaryPoint


class BimolecularReaction(GeneralReac):
    """Common handoff from a validated L0 saddle to L1 refinement."""

    bimol_search = True
    max_step = 1
    scan = 0
    skip = 0

    def get_bimol_search_data(self):
        """Return serializable family hooks and bond changes."""
        raise NotImplementedError

    def get_bimol_site(self, instance):
        """Return atoms whose equivalence classes define site degeneracy."""
        return tuple(instance)

    def carry_out_reaction(self, step):
        if step == 0:
            if not hasattr(self, 'guess_geom'):
                return -1
            status = self.qc.check_qc(self.instance_name)
            if status == 'error':
                return -1
            if status == 'normal':
                return self.max_step + 1
            if status == 'running':
                return 1
            ts = StationaryPoint(
                self.instance_name, self.species.charge, self.species.mult,
                atom=self.species.atom, geom=self.guess_geom, wellorts=1)
            ts.characterize()
            self.qc.qc_opt_ts(ts, self.guess_geom, high_level=0)
            return 1

        if step == 1:
            status = self.qc.check_qc(self.instance_name)
            if status == 'error':
                return -1
            if status == 'normal':
                return 2
        return step

    def prepare_hir_rotors(self):
        """Replace transferred-H dihedrals using the observed IRC reaction."""
        reactant = np.asarray(self.irc_reactant.bond01)
        product = np.asarray(self.irc_prod.bond01)
        formed = []
        broken = []
        for first in range(self.ts.natom):
            for second in range(first + 1, self.ts.natom):
                change = product[first, second] - reactant[first, second]
                if change > 0:
                    formed.append((first, second))
                elif change < 0:
                    broken.append((first, second))

        if len(formed) != 1 or len(broken) != 1:
            return None
        transferred = [atom for atom in set(formed[0]) & set(broken[0])
                       if self.ts.atom[atom] == 'H']
        if len(transferred) != 1:
            return None
        hydrogen = transferred[0]
        donor = next(atom for atom in broken[0] if atom != hydrogen)
        abstractor = next(atom for atom in formed[0] if atom != hydrogen)
        if donor == abstractor:
            return None
        donor_neighbors = sorted(
            int(atom) for atom in np.flatnonzero(reactant[donor])
            if atom != hydrogen)
        abstractor_neighbors = sorted(
            int(atom) for atom in np.flatnonzero(reactant[abstractor])
            if atom != hydrogen)
        replacement = None
        for donor_neighbor in donor_neighbors:
            for abstractor_neighbor in abstractor_neighbors:
                rotor = [donor_neighbor, donor, abstractor,
                         abstractor_neighbor]
                if len(set(rotor)) < 4:
                    continue
                _, warning = geometry.calc_dihedral(
                    *(self.ts.geom[atom] for atom in rotor))
                if not warning:
                    replacement = rotor
                    break
            if replacement is not None:
                break

        def replace_terminal_hydrogen(rotor):
            rotor = list(rotor)
            if hydrogen not in rotor:
                return rotor
            position = rotor.index(hydrogen)
            if position not in (0, 3):
                return None
            center = rotor[1] if position == 0 else rotor[2]
            other_center = rotor[2] if position == 0 else rotor[1]
            candidates = [int(atom) for atom in np.flatnonzero(
                reactant[center])
                if atom not in {hydrogen, other_center}]
            candidates.sort(key=lambda atom: (
                self.ts.atom[atom] != 'H', atom))
            for candidate in candidates:
                trial = rotor[:]
                trial[position] = candidate
                if len(set(trial)) < 4:
                    continue
                _, warning = geometry.calc_dihedral(
                    *(self.ts.geom[atom] for atom in trial))
                if not warning:
                    return trial
            return None

        def clean_rotors(rotors):
            cleaned = []
            axes = set()
            for rotor in rotors:
                rotor = replace_terminal_hydrogen(rotor)
                if rotor is None:
                    continue
                axis = tuple(sorted(rotor[1:3]))
                if axis not in axes:
                    cleaned.append(rotor)
                    axes.add(axis)
            return cleaned

        original_dihed = [list(rotor) for rotor in self.ts.dihed]
        self.ts.dihed = clean_rotors(self.ts.dihed)
        self.ts.conf_dihed = clean_rotors(self.ts.conf_dihed)
        axes = {tuple(sorted(rotor[1:3])) for rotor in self.ts.dihed}
        if (replacement is not None
                and tuple(sorted(replacement[1:3])) not in axes):
            self.ts.dihed.append(replacement)
        terminal_replacements = [rotor for rotor in self.ts.dihed
                                 if rotor not in original_dihed]
        self.hir_transfer = [abstractor, hydrogen, donor]
        self.hir_rotors = terminal_replacements[:]
        if replacement is not None and replacement not in self.hir_rotors:
            self.hir_rotors.append(replacement)
        self.hir_rotor = (replacement if replacement is not None else
                          (terminal_replacements[0]
                           if terminal_replacements else None))
        return self.hir_rotor
