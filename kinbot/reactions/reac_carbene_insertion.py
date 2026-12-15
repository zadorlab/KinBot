"""Insert a neutral singlet carbene carbon into a hydrogen-bearing bond."""

import numpy as np

from kinbot.reactions.reac_bimol import BimolecularReaction


def carbene_centers(fragment, bond, rad):
    """Find a neutral divalent carbon with two single-bonded substituents."""
    charges = getattr(fragment, 'formal_charges', [0] * fragment.natom)
    return [i for i, symbol in enumerate(fragment.atom)
            if symbol == 'C' and not charges[i] and rad[i] == 2
            and sum(bond[i]) == 2 and (bond[i] == 1).sum() == 2]


def addition_sites(fragment, bond, rad):
    """Triplet carbenes can use one unpaired electron for a pi addition."""
    sites = list(np.flatnonzero(np.asarray(rad) == 1))
    if fragment.mult == 3 and fragment.charge == 0:
        sites.extend(carbene_centers(fragment, bond, rad))
    return sites


class CarbeneInsertion(BimolecularReaction):
    family_name = 'carbene_insertion'

    def get_bimol_search_data(self):
        def changes(carbon, donor, hydrogen):
            return dict(instance=[carbon, donor, hydrogen],
                        formed_bonds=[[carbon, donor], [carbon, hydrogen]],
                        broken_bonds=[[donor, hydrogen]])

        alternatives = [changes(site['carbene'], site['donor'], site['hydrogen'])
                        for site in self.site_tuples]
        return dict(family_module=__name__, **changes(*self.instance),
                    equivalent_bond_changes=alternatives)
