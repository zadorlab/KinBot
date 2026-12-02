"""Five-membered ring opening in a retro-1,3-dipolar cycloaddition."""
from ase.data import atomic_numbers, covalent_radii

from kinbot.product_states import InvalidDissociation, spin_allowed
from kinbot.reac_General import GeneralReac


class R32Cycloaddition(GeneralReac):
    """Open a five-membered ring into a three-atom dipole and a pi bond."""

    family_name = 'r32cycloaddition'
    max_step = 1
    scan = 0
    skip = 0

    def check_fragment_spins(self, products):
        for fragment in products:
            if (fragment.natom == 2 and all(el in ('O', 'S') for el in fragment.atom)
                    and fragment.mult != 3):
                # Geometry alone cannot distinguish excited singlet SO from
                # ground-state triplet SO. Each needs its own calculated energy.
                formula = ''.join(fragment.atom)
                raise InvalidDissociation(f'{formula} was calculated at multiplicity '
                                          f'{fragment.mult}. Its ground state is a triplet.')
        if not spin_allowed([p.mult for p in products], self.species.mult):
            raise InvalidDissociation('Optimized fragment spins cannot couple to the singlet ring.')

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
