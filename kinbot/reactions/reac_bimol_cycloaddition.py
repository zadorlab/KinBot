"""Cycloaddition products enter the ordinary L1 reverse-reaction workflow."""

import numpy as np
from ase.data import atomic_numbers, covalent_radii

from kinbot.reac_General import GeneralReac
from kinbot.reactions.reac_bimol import BimolecularReaction


def product_matches(species, geom, formed_bonds):
    """Recognize the requested bond edits without limiting unexpected products."""
    from kinbot.stationary_pt import StationaryPoint

    point = StationaryPoint('cycloaddition_product', species.charge, species.mult,
                            atom=species.atom, geom=np.asarray(geom))
    point.characterize()
    formed = {frozenset(pair) for pair in formed_bonds}
    for reaction in species.reac_obj:
        recipe = getattr(reaction, 'cycloaddition', None)
        if recipe is None:
            continue
        alternatives = recipe.get('equivalent_bond_changes', [])
        for alternative in alternatives:
            if formed != {frozenset(pair) for pair in alternative['formed_bonds']}:
                continue
            if any(np.array_equal(matrix, alternative['product_bond']) for matrix in point.bonds):
                return True
    return False


class BimolecularCycloaddition(BimolecularReaction):
    """Hold a mapped ring closure while its products are opened at L1."""

    family_name = 'cycloaddition'

    def get_bimol_search_data(self):
        return dict(family_module=__name__,
                    formed_bonds=self.cycloaddition['formed_bonds'], broken_bonds=[],
                    equivalent_bond_changes=[{key: alternative[key] for key in
                        ('instance', 'formed_bonds', 'broken_bonds')}
                        for alternative in self.cycloaddition['equivalent_bond_changes']])

    def product_matches(self, endpoint):
        return product_matches(self.species, endpoint.geom,
                               self.cycloaddition['formed_bonds'])

    def label_endpoint(self, endpoint):
        """Retain isotope labels and the charges appropriate to each endpoint."""
        species = self.species
        if hasattr(species, 'isotopes'):
            endpoint.isotopes = list(species.isotopes)
        if np.array_equal(endpoint.bond01, species.bond01):
            if hasattr(species, 'formal_charges'):
                endpoint.formal_charges = list(species.formal_charges)
        else:
            for alternative in self.cycloaddition['equivalent_bond_changes']:
                if np.array_equal(endpoint.bond01, np.asarray(alternative['product_bond']) > 0):
                    endpoint.formal_charges = list(alternative['product_formal_charges'])
                    break


class R32Cycloaddition(GeneralReac):
    """Open a five-membered ring into a three-atom dipole and a pi bond."""

    family_name = 'r32cycloaddition'
    max_step = 1
    scan = 0
    skip = 0

    def get_constraints(self, step, geom):
        fix, change, release = [], [], []
        if step < self.max_step:
            self.fix_bonds(fix)
            for first, second in ((2, 3), (4, 0)):
                symbols = (self.species.atom[self.instance[first]],
                           self.species.atom[self.instance[second]])
                distance = sum(covalent_radii[atomic_numbers[symbol]] for symbol in symbols) + .5
                self.set_bond(first, second, distance, change)
        self.clean_constraints(change, fix)
        return step, fix, change, release


class CheletropicAddition(R32Cycloaddition):
    """Open both bonds from sulfur to the ends of a four-atom diene."""

    family_name = 'cheletropicaddition'

    def get_constraints(self, step, geom):
        fix, change, release = [], [], []
        if step < self.max_step:
            self.fix_bonds(fix)
            for first, second in ((0, 1), (0, 4)):
                symbols = (self.species.atom[self.instance[first]],
                           self.species.atom[self.instance[second]])
                distance = sum(covalent_radii[atomic_numbers[symbol]] for symbol in symbols) + .5
                self.set_bond(first, second, distance, change)
        self.clean_constraints(change, fix)
        return step, fix, change, release


def reverse_reaction(point, qc, par, seed, name):
    """Reuse existing ring-opening searches for their exact mapped bond cuts."""
    from kinbot.reactions.reac_Diels_alder_addition import DielsAlder
    from kinbot.reactions.reac_r22_cycloaddition import R22Cycloaddition
    from kinbot.reactions.reac_r12_cycloaddition import R12Cycloaddition

    classes = dict(Diels_alder_addition=DielsAlder,
                   r22_cycloaddition=R22Cycloaddition,
                   r12_cycloaddition=R12Cycloaddition,
                   r32_cycloaddition=R32Cycloaddition,
                   cheletropic_addition=CheletropicAddition)
    return classes[seed['reverse_family']](point, qc, par, seed['instance'], name)
