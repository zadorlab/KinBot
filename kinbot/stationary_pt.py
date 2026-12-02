from kinbot.species_routing import routing_name
import logging
import copy
import math
import itertools

import networkx as nx
import numpy as np
from ase.data import covalent_radii, atomic_numbers

from kinbot import cheminfo
from kinbot import constants
from kinbot import find_motif
from kinbot import geometry

logger = logging.getLogger('KinBot')

class StationaryPoint:
    """
    This object contains the properties of wells.
    """

    def __init__(self, name, charge, mult, smiles='', structure=None, natom=0, 
                 atom=None, geom=None, wellorts=0, fragA=None, fragB=None,
                 bimol_extra_distance=constants.BIMOL_EXTRA_DISTANCE):
        self.name = name
        self.mult = mult
        self.charge = charge
        self.short_name = ''  # name for the MESS calculations needs to be shorter
        if geom is None:
            self.geom = []
        else:
            self.geom = geom
        if structure is None:
            self.structure = []
        else:
            self.structure = structure
        self.smiles = smiles
        self.obmol = None
        self.inchi = ''
        self.natom = natom
        if atom is None:
            self.atom = []
        else:
            self.atom = atom
        self.wellorts = wellorts

        # When it is a bimolecular search
        if fragA is not None:
            self.fragA = fragA
            self.fragB = fragB

        self.energy = 0.
        self.zpe = 0.
        self.elec = 1.
        self.freq = []  # frequencies calculated by the qc program

        self.symm = 1.
        self.rot = []
        self.rads = []  # unique list of radical centers in case of resonance
        self.bonds = []  # unique list of bond matrices in case of resonance

        self.reac_type = []
        self.reac_inst = []  # holds the key atoms
        self.reac_obj = []  # instances of the reac_name objects
        self.reac_name = []  # holds the file name
        self.reac_step = []
        self.reac_ts_done = []
        self.reac_ts_geom = []
        self.reac_ts_freq = []
        self.reac_scan_energy = []

        # Instance of HIR class
        self.hir = None

        # Instances of the Conformers class
        self.confs = None
        self.am1_confs = None

        # The list of conformers
        self.conformer_geom = []
        self.conformer_energy = []
        self.conformer_zeroenergy = []
        self.conformer_freq = []
        self.conformer_index = []
        
        # symmetry numbers
        self.sigma_ext = -1  # extermal symmetry number
        self.sigma_int = []  # internal symmetry number around each atom
        self.nopt = -1  # number of optical isomers

        # frequencies calculated by kinbot
        self.kinbot_freqs = []
        self.reduced_freqs = []

        if len(self.geom) == 0:
            self.get_geom(bimol_extra_distance=bimol_extra_distance)
        if self.natom == 0:
            self.natom = len(atom)

    @classmethod
    def from_ase_atoms(cls, atoms, **kwargs):
        """Builds a stationary point object from an ase.Atoms object.

        Args:
            atoms (ase.Atoms): The Atoms class from the ase library.

        Returns:
            StationaryPoint: A Stationary point object with the properties of 
                the ase.Atoms properties
        """
        
        name = kwargs.get('name')
        charge = kwargs.get('charge')
        mult = kwargs.get('mult')
        geom = kwargs.get('geom')
        symbols = kwargs.get('symbols')

        if name is None:
            name = 'StationaryPoint'
        else:
            name = kwargs["name"]

        if charge is None:
            if atoms.calc is None or 'charge' not in atoms.calc.parameters:
                charge = sum(atoms.get_initial_charges())
            else:
                charge = atoms.calc.parameters['charge']

        if mult is None:
            if atoms.calc is None or 'mult' not in atoms.calc.parameters:
                mult = cls.calc_multiplicity(cls, np.array(atoms.symbols))
            else:
                mult = atoms.calc.parameters['mult']

        if 'geom' not in kwargs:
            geom = atoms.positions

        if 'symbols' not in kwargs:
            symbols = list(atoms.symbols)

        return cls(name, charge, mult, geom=geom, atom=symbols)

    def get_geom(self, bimol_extra_distance=constants.BIMOL_EXTRA_DISTANCE):
        """
        Method reads the structure and converts it to a geometry
        or converts the SMILES to reproducible coordinates using RDKit
        """
        if len(self.structure) == 0:
            self.obmol, self.structure, self.bond = cheminfo.generate_3d_structure(
                self.smiles, obabel=0)
        
        if len(self.structure) == 2:  # should only happen for bimolecular reactions
            self.charge = self.charge[0] + self.charge[1]
            for fr in range(2):
                center = np.array([0., 0., 0.])
                natom = len(self.structure[fr]) // 4
                self.natom += natom
                structure = np.reshape(self.structure[fr], (natom, 4))
                self.atom = np.append(self.atom, structure[:, 0])
                geom = structure[:, 1:4].astype(float)
                for g in geom:
                    center += g
                center /= len(geom)
                geom -= center 
                if fr == 0:
                    self.geom = geom
                else:
                    # This structure identifies the disconnected reactants;
                    # site-specific cones and rotations are generated later.
                    # A size-only shift can put atomic O or Cl inside methane.
                    size_a = len(self.geom)
                    radii = covalent_radii[[atomic_numbers[atom] for atom in self.atom]]
                    limits = radii[:size_a, None] + radii[None, size_a:]
                    distances = limits + bimol_extra_distance
                    for i, first in enumerate(self.atom[:size_a]):
                        for j, second in enumerate(self.atom[size_a:]):
                            cutoff = constants.st_bond.get(
                                ''.join(sorted((first, second))), 1.2 * limits[i, j])
                            # Even an explicitly short search gap must not
                            # turn the startup representation into an adduct.
                            distances[i, j] = max(distances[i, j], cutoff + .01)
                    shift = np.max(self.geom[:, 0, None] - geom[None, :, 0] + distances)
                    geom[:, 0] += shift
                    self.geom = np.concatenate((self.geom, geom))
        else:
            self.natom = len(self.structure) // 4
            self.structure = np.reshape(self.structure, (self.natom, 4))
            self.atom = self.structure[:, 0]
            self.geom = self.structure[:, 1:4].astype(float)

    def characterize(self, bond_mx=None):
        """
        With one call undertake a typical set of structural characterizations.
        """
        if bond_mx is None:
            self.bond_mx()

        self.find_conf_dihedral()
        self.find_atom_eqv()
        self.calc_chiral()
        self.calc_mass()
        self.calc_nel()
        self.calc_maxbond()

    def calc_mass(self):
        """ Calculate mass """
        self.mass = 0.
        for i in self.atom:
            self.mass += constants.mass[i]
        return 0

    def calc_nel(self):
        """ Calculate number of electrons """
        self.nel = 0
        for i in self.atom:
            self.nel += constants.znumber[i]
        self.nel -= self.charge
        return 0

    def distance_mx(self):
        """ 
        Create a distance matrix 
        """
        self.dist = np.zeros((self.natom, self.natom))    
        for i in range(self.natom):
            for j in range(self.natom):
                self.dist[i][j] = np.linalg.norm(self.geom[i] - self.geom[j])
        self.maxdist = np.max(self.dist)
        return 0 

    def bond_mx(self):
        """ 
        Create bond matrix 
        Also create smiles if possible
        Also create a bond matrix where it's only 1 or 0 (no double bonds etc.)
        """
        self.distance_mx()
        for i in range(self.natom):
            for j in range(self.natom):
                if i == j:
                    continue
                elif self.dist[i][j] < 0.5:
                    err_msg = f'Incorrect geometry for {self.name}: Found an ' \
                              'interatomic distance smaller than 0.5 Angstrom.'
                    logger.error(err_msg)
                    #raise ValueError(err_msg)

        self.bond = np.zeros((self.natom, self.natom), dtype=int)
        self.bonds = []  # unique list of bond matrices in case of resonance

        for i in range(self.natom):
            for j in range(self.natom):
                if i == j: continue
                atom_pair = [self.atom[i], self.atom[j]]
                atom_pair = sorted(atom_pair)
                try:
                    bond_thresh = constants.st_bond[''.join(atom_pair)]
                except KeyError:
                    bond_thresh = 1.2 * (covalent_radii[atomic_numbers[atom_pair[0]]] 
                                         + covalent_radii[atomic_numbers[atom_pair[1]]]) 
                # Bound H2+ is longer than neutral H2: the B3LYP minimum at
                # 1.114 A must not become H + H+. Other H pairs keep their cutoff.
                if (self.natom == 2 and atom_pair == ['H', 'H']
                        and self.charge == 1 and self.mult == 2):
                    bond_thresh = 1.3
                if self.dist[i][j] < bond_thresh:
                    self.bond[i][j] = 1

        from kinbot.hydrogen_bridges import find_bridges, localized_bonds
        self.hydrogen_bridges = find_bridges(self, self.bond)
        if not self.hydrogen_bridges:
            return self._assign_bond_orders()

        # Reuse ordinary bond-order assignment for each localized attachment.
        # The union describes the actual connection, including protonated
        # ethane where an individual valence description is disconnected.
        original = self.bond.copy()
        self.bonds, self.rads = [], []
        for matrix in localized_bonds(original, self.hydrogen_bridges):
            if not self.wellorts and any(np.sum(matrix[i]) > constants.st_bond[element]
                   for i, element in enumerate(self.atom)):
                continue
            view = copy.copy(self)
            view.bond, view.bonds, view.rads = matrix, [], []
            view._assign_bond_orders()
            for bond, rad in zip(view.bonds, view.rads):
                if not any(np.array_equal(bond, previous) for previous in self.bonds):
                    self.bonds.append(bond.copy())
                    self.rads.append(rad.copy())
        if (not self.bonds or any(
                not any(matrix[carbon, hydrogen] for matrix in self.bonds)
                for first, hydrogen, second in self.hydrogen_bridges
                for carbon in (first, second))):
            # Short contacts alone are insufficient. Both localized
            # attachments must satisfy the same ordinary valence rules.
            self.hydrogen_bridges = []
            self.bond = original
            self.bonds, self.rads = [], []
            return self._assign_bond_orders()
        self.bond = np.maximum.reduce(self.bonds)
        self.bond01 = (self.bond > 0).astype(int)
        self.rad = self.rads[0].copy()
        if self.smiles == '':
            _, self.smiles = cheminfo.create_rdkit_mol(self.bonds[0], self.atom)
        return 0

    def _assign_bond_orders(self):
        """Use the existing valence rules on one ordinary attachment graph."""
        max_bond = [constants.st_bond[self.atom[i]] for i in range(self.natom)]
        n_bond = np.sum(self.bond, axis=0)

        save_n_bond = n_bond
        self.rad = max_bond - n_bond

        # create all the permutations of the heavy atoms
        rad_atoms = [i for i in range(self.natom) if self.rad[i] > 0]
        all_permutations = False
        if all_permutations:  # use all the permutations (slow for more than 6 atoms in conjugated system)
            perms = list(itertools.permutations(rad_atoms))
        else:  # use the same atom ordering but a different starting atoms and searching directions
            new_algo = False
            if new_algo:
                perms = []
                for i in range(1000):
                    perm = np.ndarray.tolist(np.random.permutation(rad_atoms))
                    perms.append(perm)
            else:
                perms = []
                if len(rad_atoms) > 0:
                    for index in range(len(rad_atoms)):
                        list1 = np.ndarray.tolist(np.roll(rad_atoms, index))  # forward search
                        list2 = np.ndarray.tolist(np.roll(list1[::-1], 1))  # reverse search
                        perms.append(list1)
                        perms.append(list2)
                else:
                    perms.append([0])

        # create lists to save the results of all the searches
        perm_bond = []
        perm_rad = []

        for index, perm in enumerate(perms):  # iterate the permutations
            # copy the objects of the molecule into temporary objects for this search
            perm_bond.append(copy.deepcopy(self.bond))
            perm_rad.append(np.copy(self.rad))
            perm_n_bond= np.copy(n_bond)
            perm_save_n_bond = np.copy(save_n_bond)
            while np.sum(perm_rad[index]) > 1:
                for ind1 in range(len(perm)):
                    i = perm[ind1]
                    if self.atom[i] == 'S':
                        if perm_rad[index][i]%2 == 0:
                            perm_rad[index][i] = 0
                    if self.atom[i] == 'N':
                        if perm_rad[index][i] == 2:
                            perm_rad[index][i] = 0
                    for ind2 in range(ind1, len(perm)):
                        j = perm[ind2]
                        if perm_rad[index][i] > 0 and perm_rad[index][j] > 0 and perm_bond[index][i][j] > 0:
                            incr = 1
                            if perm_rad[index][i] == 2 and perm_rad[index][j] == 2:
                                incr = 2
                            perm_bond[index][i][j] += incr
                            perm_bond[index][j][i] += incr
                            perm_n_bond[i] += incr
                            perm_n_bond[j] += incr
                            perm_rad[index][i] -= incr
                            perm_rad[index][j] -= incr

                if perm_n_bond.all == perm_save_n_bond.all: 
                    # bond orders do not change anymore
                    # check for sulfur atoms, if rad == 2 or 4, bring it back to zero
                    for i, at in enumerate(self.atom):
                        if at == 'S':
                            if perm_rad[index][i] > 1:
                                if perm_rad[index][i]%2 == 0:
                                    perm_rad[index][i] = 0
                                else:
                                    perm_rad[index][i] = 1
                    # check for nitrogen atoms, if rad == 2, bring it back to zero
                    for i, at in enumerate(self.atom):
                        if at == 'N':
                            if perm_rad[index][i] > 1:
                                if perm_rad[index][i] == 2:
                                    perm_rad[index][i] = 0
                                else:
                                    perm_rad[index][i] = 1
                    break 
                else: 
                    perm_save_n_bond = perm_n_bond

        # get the permutation that leads to the lowest number of radicals
        if len(perm_rad) > 0:
            tot_rad_sum = [np.sum(x) for x in perm_rad]  # total number of radicals in the molecule
            value,idx = min((val,i) for (i,val) in enumerate(tot_rad_sum)) 
            # take a "random" bond matrix, corresponding to the lowest number of radical centers
            #as the standard bond matrix for this stationary point
            self.bond = perm_bond[idx] 
            self.rad = perm_rad[idx]
        # collect all the resonance isomers 
        for i, perm_b in enumerate(perm_bond):
            #only consider the resonance structure with the minimum number of radical centers
            if np.sum(perm_rad[i]) == value: 
                #check the uniqueness of the rad vector
                is_unique = 1
                for r in self.rads:
                    if all([perm_rad[i][j] == r[j] for j in range(self.natom)]):
                        is_unique = 0
                if is_unique:
                    self.rads.append(perm_rad[i])
                    self.bonds.append(perm_bond[i])
                else:
                    #check the uniqueness of the bond matrix
                    is_unique = 1
                    for b in self.bonds:
                        if all([all([b[j][k] == perm_b[j][k] for k in range(self.natom)]) for j in range(self.natom)]):
                            is_unique = 0
                    if is_unique:
                        self.rads.append(perm_rad[i])
                        self.bonds.append(perm_bond[i])
        if self.smiles == '':
            mw, self.smiles = cheminfo.create_rdkit_mol(self.bonds[0], self.atom)
        self.bond01 = np.zeros((self.natom, self.natom), dtype=int)
        for ri, row in enumerate(self.bond):
            for bii, bi in enumerate(row):
                if bi > 0:
                    self.bond01[ri][bii] = 1

        return 0

    def make_extra_bond(self, parts, maps):
        """
        Make an extra bond between two fragments.
        The extra bond is added between the closest atoms of the two parts.
        parts needs to be a list with two elements, where each element
        is a stationary_pt object
        maps is the map between the original and the fragment atom numbers
        so that maps[n][i] is the original atom number in the full structure, and
        n is the nth fragment and i is the ith atom in this fragment 
        """

        if len(parts) == 1:
            return -1 -1
        mindist = 100.  # large initial value
        for i, cooi in enumerate(parts[0].geom): 
            for j, cooj in enumerate(parts[1].geom):
                dist = np.linalg.norm(cooi - cooj)
                if mindist > dist:
                    mindist = dist
                    pivot1 = maps[0][i] 
                    pivot2 = maps[1][j]
        self.bond[pivot1][pivot2] = 1
        self.bond[pivot2][pivot1] = 1
        for b in self.bonds:
            b[pivot1][pivot2] = 1
            b[pivot2][pivot1] = 1
        return pivot1, pivot2

    def make_hbonds(self):
        """
        Add all hydrogen bonds. Criteria:
        - has to be an X1-H-X2 pattern
        - X1-H is already bonded 
        - X2-H is less than 1.8 A
        - X2 has free valence
        - H only has one bond (to X1)
        - X1-H-X2 angle is > 150 degrees
        - X1 and X2 have to be one of O, N, F
        """

        self.hbonds = []
        for hi, symb in enumerate(self.atom):
            if symb == 'H':
                if np.sum(self.bond[hi]) == 1:  # X1-H is already bonded 
                    if self.atom[np.where(self.bond[hi] == 1)] in ['O', 'N', 'F']:  # H only has one bond (to X1), and X1 has to be one of O, N, F
                        x1 = np.where(self.bond[hi] == 1)
                        for x2, symb in enumerate(self.atom):
                            if symb in ['O', 'N', 'F']:  # X2 has to be one of O, N, F
                                if self.bond[hi][x2] == 0:  # they are not yet bonded
                                    if np.sum(self.bond[x2]) <= constants.st_bond[symb]:  # X2 has free valence
                                        if self.dist[hi][x2] < 1.8:  # X2-H is less than 1.8 A
                                            if geometry.calc_angle(self.geom[x1],self.geom[hi],self.geom[x2]) > np.pi * 150. / 180.: 
                                                self.bond[hi][x2] = 1
                                                self.bond[x2][hi] = 1
                                                logger.info(f'Adding H-bonds between {hi + 1} and {x2 + 1}')
                                                self.hbonds.append([hi, x2])
                                                for b in self.bonds:
                                                    b[hi][x2] = 1
                                                    b[x2][hi] = 1
        return 0

    def calc_multiplicity(self, atomlist):
        """ 
        1 = singlet, 2 = doublet, 3 = triplet, etc.
        """
        if atomlist.tolist() == ['O'] or atomlist.tolist() == ['O', 'O']:
            return 3 # O and O2 are triplet
        if len(atomlist) == 1 and atomlist[0] == 'S':
            return 3 # S is triplet
        if len(atomlist) == 1 and atomlist[0] == 'C':
            return 3 # C atom is triplet
        atomC = np.char.count(atomlist, 'C')
        atomH = np.char.count(atomlist, 'H')
        if len(atomlist) == 3 and np.sum(atomC) == 1 and np.sum(atomH) == 2:
            return 3 # CH2

        mult = 0
        for element in atomlist:
            mult += constants.st_bond[element]

        return 1 + mult % 2

    def start_multi_molecular(self, vary_charge=False, bond_mx=None):
        """
        Iterative method to find all the separate products from a bond matrix
        vary_charge: to identify fragments with charge on either of them
        bond_mx: assume a known bond_mx at the characterization - needed in cluster mode for H bonds
        """
        bond_mtx = copy.deepcopy(self.bond)
        assigned_atoms = [0 for i in range(self.natom)]  # 1: part of the fragment, 0: not part of a fragment
        atom_indices = [i for i in range(self.natom)]
        st_pt_prodlist = []  # list of stationary_pt objects for the fragments 
        symbols = np.asarray(self.atom)
        maps = []  # this maps the original atom numbering onto the fragments' numbers

        while 1:
            if not all(assigned_atoms):
                # Work with the unassigned atoms (have 0 in assigned_atoms)
                unass_bond_mtx = [[bond_mtx[i][j] for j in range(len(assigned_atoms)) if assigned_atoms[j] == 0] 
                                  for i in range(len(assigned_atoms)) if assigned_atoms[i] == 0]
                unass_idx = [idx for idx in atom_indices if assigned_atoms[idx] == 0]
                frag_num_atoms = len(unass_idx)
                frag_assg = [0] * self.natom
                if frag_num_atoms == 1:
                    #this is a fragment containing only one atom
                    frag_assg[unass_idx[0]] = 1
                    is_multifrag = 0
                else:
                    is_multifrag, new_assign = self.extract_next_mol(frag_num_atoms, unass_bond_mtx)
                    for i, assigned in enumerate(new_assign):
                        if assigned == 1:
                            assigned_atoms[unass_idx[i]] = 1
                            frag_assg[unass_idx[i]] = 1

                if not is_multifrag and len(st_pt_prodlist) == 0:
                    #the bond matrix corresponds to one molecule only
                    try:
                        delattr(self, 'cycle_chain')
                    except AttributeError:
                        pass
                    self.characterize(bond_mx=self.bond)
                    self.name = routing_name(self)
                    st_pt_prodlist.append(self)
                    break
                frag_geom = np.asarray(self.geom)[np.where(np.asarray(frag_assg) == 1)]
                frag_num_atoms = np.sum(frag_assg)
                frag_symbols = symbols[np.where(np.asarray(frag_assg) == 1)]

                if vary_charge and self.charge != 0:
                    multiply = 2  # do two versions
                else:
                    multiply = 1
                
                for ch in range(multiply):
                    # ch == 0 is neutral, ch == 1  is ion case
                    multi = self.calc_multiplicity(frag_symbols)
                    # on the second pass, adjust the multiplicity
                    if ch == 1 and multi == 1:
                        multi = 2
                    elif ch == 1 and multi == 2:
                        multi = 1
                    if ch == 1 and multi == 3:
                        multi = 2

                    if ch == 0:   
                        chargei = 0
                    elif ch == 1:
                        chargei = self.charge 
                    moli = StationaryPoint('prod_%i'%(len(st_pt_prodlist)+1), 
                                           chargei, multi, atom=frag_symbols, 
                                           natom=frag_num_atoms, geom=frag_geom)
                    moli.characterize()  
                    moli.calc_chemid()
                    moli.name = routing_name(moli)

                    st_pt_prodlist.append(moli)

                    numbering = np.asarray(range(self.natom))
                    # the original atom numbers in the correct order in the fragments, it's a map
                    mapi = numbering[np.where(np.asarray(frag_assg) == 1)]  
                    maps.append(mapi)

                if is_multifrag:
                    continue 
                else:
                    #reached the end, return the molecules
                    break

        return st_pt_prodlist, maps

    def extract_next_mol(self, natom, bond):
        """
        Test if a structure is bimolecular or one complex.
        Strategy: start walking from an arbitrary atom, and if not all are visited when all
        bonds available are walked, it is two or more separate fragments.
        It is a similar algorithm to which finds cycles.
        """

        max_step = 1000
        status = [0 for i in range(natom)] # 1: parent, -1: child, 0: not yet checked
        edge = [0 for i in range(natom * (natom - 1) // 2)] # the ordered list of edges in the graph, 0-1, 0-2, ..., 1-2, 1-3, ...
        chain = [] # steps made during the search

        n_connect = np.count_nonzero(bond) // 2 # number of atom connections

        visited_all = 0 # 1 if all are visited

        k = 0 # number of steps we made in the tree
        i = 0 # starting atom, arbitrary 
        chain = chain + [i]

        status[i] = -1

        while 1:
            if visited_all == n_connect or k == max_step: break
            j = 0
            while j < natom:
                if visited_all == n_connect or k == max_step: break
                # position of edge i, j in the ordered list
                if i < j: n = (natom - 1) * i - i * (i + 1) // 2 + j - 1 
                if i > j: n = (natom - 1) * j - j * (j + 1) // 2 + i - 1;   
                if i == j: 
                    j += 1
                else:
                    # they are connected and we did not go along that edge before 
                    if bond[i][j] > 0 and edge[n] == 0:
                        visited_all = visited_all + 1 
                        edge[n] = 1; 
                        status[i] = 1 # parent, the first atom, even if leaf, will become a parent.
                        status[j] = -1 # child
                        k = k + 1 
                        chain = chain + [j] 
                        i = j # now we'll start from j
                        j = 0 #restart the search for neighbors from 0
                    else:
                        j += 1

            # retract
            chain = chain[:-1]
            if len(chain) == 0:
                break
            i = chain[-1] # step back on the chain
            k = k + 1

        if any([status[i] == 0 for i in range(len(status))]):
            return 1, [abs(si) for si in status]
        else:
            return 0, [abs(si) for si in status]

    def find_cycle(self):
        """Find closed rings, including the perimeters of fused rings.

        Preserve the earlier length/atom order and one cycle per atom set.
        Searching closed cycles directly avoids generating every open path.
        """
        # Directed enumeration also works with NetworkX versions whose
        # simple_cycles does not yet accept an undirected graph.
        graph = nx.from_numpy_array(self.bond, create_using=nx.DiGraph)
        # A shared H contact is not a carbon-ring bond for ring puckering.
        graph.remove_nodes_from(hydrogen for _, hydrogen, _
                                in getattr(self, 'hydrogen_bridges', ()))
        rings = {}
        for cycle in nx.simple_cycles(graph):
            if len(cycle) < 3:
                continue
            first = cycle.index(min(cycle))
            cycle = cycle[first:] + cycle[:first]
            cycle = min(cycle, [cycle[0]] + cycle[:0:-1])
            key = frozenset(cycle)
            if key not in rings or cycle < rings[key]:
                rings[key] = cycle
        self.cycle_chain = sorted(rings.values(), key=lambda cycle: (len(cycle), cycle))
        self.cycle = [0] * self.natom
        for cycle in self.cycle_chain:
            for atom in cycle:
                self.cycle[atom] = 1
        return 0

    def calc_chemid(self):
        """ 
        The total id for a species.
        It is the sum of the atomids, plus a number for the multiplicity, Gaussian style.
        """
        self.chemid = int(0)
        self.atomid = [int(0) for i in range(self.natom)]
                      
        for i in range(self.natom):
            self.start_id(i) 
        for i in range(self.natom):
            self.chemid += self.atomid[i]
        self.chemid *= 10
        self.chemid += self.mult

        return 0
                                                                                                                        
    def start_id(self, i):
        """ 
        Initialize recursive loop for id.
        i is the index for the atom to start at.
        """
        
        visit = [0 for k in range(self.natom)]
        depth = 0
        atomid = int(0)
        
        self.atomid[i], visit = self.calc_atomid(visit, depth, i, atomid)
        # a, visit = self.calc_atomid(visit, depth, i, atomid, natom, atom)

        # self.atomid[i] = a
        
        return 0
                                
    def calc_atomid(self, visit, depth, i, atomid):
        """ Caclulate chemical ID for a given atom. """        
        
        if not hasattr(self,'bond'): 
            # recalculate the bond matrix only if it is not there yet
            self.bond_mx()
        maxdepth = 7
        digit = 3
        if depth == maxdepth: return atomid, visit

        atomid += constants.mass[self.atom[i]] * int(math.pow(10, digit * (maxdepth - 1 -depth)))
        
        visit[i] = 1
        
        for j in range(self.natom):
            if self.bond[i][j] > 0:
                if visit[j] == 0:
                    depth += 1
                    atomid, visit = self.calc_atomid(visit, depth, j, atomid)
                    depth -= 1
                    visit[j] = 0

        return atomid, visit

    def find_dihedral(self, findall=0): 
        """ 
        Identify unique rotatable bonds in the structure 
        No rotation around ring bonds and double and triple bonds.
        If findall is set to 1, then redundant dihedrals are also found.
        """
        self.calc_chemid()
        if not hasattr(self, 'cycle_chain'):
            self.find_cycle()
        if len(self.bonds) == 0:
            self.bonds = [self.bond]
        self.dihed = []
        self.dihed_allrot = []

        if self.natom < 4: return 0

        # a-b-c-d rotates around b-c; the outer bonds only define the angle.
        # Keep existing single-bond references and rotor indices first (HIR
        # restart names use those indices). Then add missing axes, such as
        # C-N in nitro groups, allowing multiple bonds as outer references.
        rotors = self.dihed_allrot if findall else self.dihed
        found_axes = set()
        from kinbot.hydrogen_bridges import bridge_edges, rotation_axis
        shared_contacts = bridge_edges(self)
        for allow_multiple in (False, True):
            for b in range(self.natom):
                for c in range(b + 1, self.natom):
                    if ((b, c) in found_axes
                            or (not all(bi[b][c] == 1 for bi in self.bonds)
                                and frozenset((b, c)) not in shared_contacts)
                            or self.cycle[b] * self.cycle[c] != 0):
                        continue
                    if shared_contacts and not rotation_axis(self, b, c):
                        continue
                    found = False
                    for a in range(self.natom):
                        if found and not findall:
                            break
                        if (a == c or self.bond[a][b] <= 0
                                or (not allow_multiple and self.bond[a][b] != 1)):
                            continue
                        for d in range(self.natom):
                            if (d == b or self.bond[c][d] <= 0
                                    or (not allow_multiple and self.bond[c][d] != 1)):
                                continue
                            if shared_contacts and len({a, b, c, d}) != 4:
                                continue
                            _, warning = geometry.calc_dihedral(
                                self.geom[a], self.geom[b], self.geom[c], self.geom[d])
                            if warning == 0:
                                rotors.append([a, b, c, d])
                                found = True
                                if not findall:
                                    break
                    if found:
                        found_axes.add((b, c))

        return 0

    def find_alldihedral(self, collinear_cutoff=None): 
        """ 
        Identify all dihedrals
        Also keeps the ones that are with linear angles
        This is to be used in frozen calculations
        """
        
        self.calc_chemid()
        if not hasattr(self, 'cycle_chain'):
            self.find_cycle()
        if len(self.bonds) == 0:
            self.bonds = [self.bond]
        self.dihed = []
        self.dihed_all = []

        if self.natom < 4: return 0

        # a-b-c-d, rotation around b-c
        for b in range(self.natom):
            for c in range(b, self.natom):
                if self.bond[b][c] > 0:
                    for a in range(self.natom):
                        if self.bond[a][b] > 0 and a != c:
                            for d in range(self.natom):
                                if self.bond[c][d] > 0 and d != b:
                                    dihedral_angle, warning = geometry.calc_dihedral(self.geom[a], self.geom[b], self.geom[c], self.geom[d], collinear_cutoff=collinear_cutoff)
                                    if not warning:
                                        self.dihed_all.append([a, b, c, d])
        return 0

    def find_conf_dihedral(self):
        """
        Just keep those rotatable bonds that are needed for conformer search.
        This way we exclude things like methyl groups, t-butyl groups, etc.            
        The result is stored in self.conf_dihed.
        """
        
        from kinbot.molecular_symmetry import reaction_atom_labels
        self.find_dihedral()
        atom_labels = reaction_atom_labels(self)
        self.find_linear()
        self.conf_dihed = []
        dihed_sideb = []
        dihed_sidec = []

        for rotbond in range(len(self.dihed)):
            start = 0
            for i in range(self.natom):
                if np.count_nonzero(self.bond[self.dihed[rotbond][1]]) == 2:
                    dihed_sideb.append(self.dihed[rotbond][:])
                    break
                if i != self.dihed[rotbond][2] and self.bond[self.dihed[rotbond][1]][i] > 0:
                    if start == 0: 
                        base = atom_labels[i]
                        start = 1
                    elif atom_labels[i] != base:
                        dihed_sideb.append(self.dihed[rotbond][:])
                        break
                        
        for rotbond in range(len(self.dihed)):
            start = 0
            for i in range(self.natom):
                if np.count_nonzero(self.bond[self.dihed[rotbond][2]]) == 2:
                    dihed_sidec.append(self.dihed[rotbond][:])
                    break
                if i != self.dihed[rotbond][1] and self.bond[self.dihed[rotbond][2]][i] > 0:
                    if start == 0: 
                        base = atom_labels[i]
                        start = 1
                    elif atom_labels[i] != base:
                        dihed_sidec.append(self.dihed[rotbond][:])
                        break
        
        for b in range(len(dihed_sideb)):
            for c in range(len(dihed_sidec)):
                if dihed_sideb[b] == dihed_sidec[c]: self.conf_dihed.append(dihed_sideb[b][:])
 
        delete_rotor = []  # list of rotors to be deleted because of linearity
        for rotbond in self.conf_dihed: 
            for lin in self.linear:     
                if rotbond[0:3] == lin or rotbond[1:4] == lin:
                    delete_rotor.append(rotbond)
                    break
                if rotbond[0:3] == lin[::-1] or rotbond[1:4] == lin[::-1]:
                    delete_rotor.append(rotbond)
                    break

        for delrot in delete_rotor:
            self.conf_dihed.remove(delrot)
                
        return 0

    def find_angle(self):
        """
        Find all angles in a structure.
        """

        self.angle = []
        # a-b-c angle
        for b in range(self.natom):
            for a in range(self.natom):
                if any([bi[a][b] > 0 for bi in self.bonds]):
                    for c in range(self.natom):
                        if any([bi[b][c] > 0 for bi in self.bonds]) and c != a:
                            if c < a:
                                angle = [c, b, a]
                            else:
                                angle = [a, b, c]
                            if angle not in self.angle:
                                self.angle.append(angle)
        return 0 

    def find_bond(self):
        """
        Create a list of all bonds.
        """

        self.bondlist = []
        # a-b bond
        for a in range(self.natom):
            for b in range(a + 1, self.natom):
                if any([bi[a][b] > 0 for bi in self.bonds]):
                    self.bondlist.append([a, b])

        return 0

    def find_atom_eqv(self):
        """
        Determines which atoms are equivalent.
        """

        # this list contains a list of each set of equivalent atoms
        self.atom_eqv = []
        graph = nx.from_numpy_array(self.bond)
        for atomi in range(self.natom):
            new_list = 1
            for list in self.atom_eqv:
                for atomj in list:
                    if self.atomid[atomi] == self.atomid[atomj] and not atomi in list:
                        if self.rigid_along_path(atomi, atomj, graph):
                            break
                        else:
                            list.append(atomi)
                            new_list = 0
                            break
            if new_list:
                self.atom_eqv.append([atomi])
        self.atom_uniq = [a[0] for a in self.atom_eqv]  # list of unique atoms
        
        return 0

    def rigid_along_path(self, atomi, atomj, graph=None):
        """
        Method finds the shortest path between two atoms and checks if any atom along that
        pathway is rigid. An atom is rigid if it is in a cycle or is doubly bonded to another atom
        which has more than one neighbor. 
        """
        
        if self.bond[atomi][atomj] > 0:
            if self.bond[atomi][atomj] > 1:  # atoms are doubly bonded
                return 1
            elif self.cycle[atomi] == 1:  # atoms are in a cycle
                return 1
            else:
                return 0
        
        # The motif search visited the lower-indexed endpoint first, then
        # neighbors in atom order. The same breadth-first order selects the
        # same path when two routes have equal length.
        source, target = sorted((atomi, atomj))
        if graph is None:
            graph = nx.from_numpy_array(self.bond)
        paths = nx.single_source_shortest_path(graph, source, cutoff=self.natom - 2)
        for atom in paths.get(target, ())[1:-1]:
            if self.cycle[atom]:
                return 1
            for neighbour in np.flatnonzero(self.bond[atom] == 2):
                if sum(self.bond[neighbour]) > 2:
                    return 1
        return 0

    def calc_chiral(self):
        """
        Calculate self.chiral. 0 if non-chiral, +1 or -1 if chiral. Each atom gets a label like this.
        """
        self.chiral = np.zeros(self.natom)
        # take min of resonance structure bonds
        # as those portions are planar and do not contribute to chirality
        # for the >C=C=C< case
        reduced_bond = self.bonds[0]
        for b in range(len(self.bonds) - 1):
            reduced_bond = np.minimum(reduced_bond, self.bonds[b + 1])
        for i in range(self.natom):
            if np.count_nonzero(reduced_bond[i] > 0) == 4:  # exactly 4 neighbors
                atids = []
                positions = np.empty((0, 3))
                for j in range(self.natom):
                    if reduced_bond[i][j] > 0:
                        atids.append(self.atomid[j])
                        positions = np.append(positions, [self.geom[j]], axis=0)
                if len(set(atids)) == 4:  # all are different
                    self.chiral[i] = self.calc_chiral_hand(self.geom[i], positions, atids)

            if np.count_nonzero(reduced_bond[i] == 2) > 0:  # has at least one double bond
                for dlen in range(2, 9, 2):  # up to 8, even number of double bonds in a row
                    motif = ['X' for j in range(dlen + 1)]
                    instances = find_motif.start_motif(motif, self.natom, reduced_bond, self.atom, i, self.atom_eqv)
                    bondpattern = [2 for d in range(dlen)]
                    
                    for instance in instances:
                        atids = []
                        if find_motif.bondfilter(instance, reduced_bond, bondpattern) == 0:
                            positions = np.empty((0, 3))
                            for j in range(self.natom):
                                if (reduced_bond[instance[0]][j] > 0 or reduced_bond[instance[-1]][j] > 0) and \
                                   (j not in instance):  # bonded to first or last atom in instance
                                    atids.append(self.atomid[j])
                                    positions = np.append(positions, [self.geom[j]], axis=0)
                            if len(set(atids)) == 4:
                                center = instance[int(dlen / 2)]
                                self.chiral[center] = self.calc_chiral_hand(self.geom[center], positions, atids)
        return self.chiral

    def calc_chiral_hand(self, center, ligands, atomids):
        """
        Calculate the handedness of a chiral center. 
        """

        largelig = np.argmax(atomids)
       
        aligned_geom = geometry.translate_and_rotate(np.concatenate(([center], ligands)), 0, largelig + 1)
        if aligned_geom[largelig + 1][2] < 0:
            mirror = -1
        else:
            mirror = 1
        aligned_ligands = np.delete(aligned_geom, [0, largelig + 1], 0)

        xyproj = aligned_ligands[:,:2]
        
        xangle = []
        for pt in xyproj:
            th = np.arccos(pt[0] / np.linalg.norm(pt))
            if pt[0] > 0 and pt[1] < 0:
                th = 2. * np.pi - th
            elif pt[0] < 0 and pt[1] < 0:
                th = 2. * np.pi - th
            elif pt[0] < 0 and pt[1] > 0:
                th = np.pi / 2. + th
            xangle.append(th)
        
        xorder = np.argsort(xangle)
        atomids.pop(largelig)
        idorder = np.argsort(atomids)
        
        zero_xorder = np.where(xorder == 0)
        zero_idorder = np.where(idorder == 0)
        
        xorder = np.roll(xorder, -zero_xorder[0])
        idorder = np.roll(idorder, -zero_idorder[0])

        if np.array_equal(xorder, idorder):
            hand = +1 * mirror
        else:
            hand = -1 * mirror
        
        return hand

    def find_linear(self):
        self.linear = []
        for ati in range(self.natom):
            for atj in range(self.natom):
                if self.bonds[0][ati][atj] > 0:
                    for atk in range(self.natom):
                        if self.bonds[0][atj][atk] > 0 and atk != ati:
                            alpha = geometry.calc_angle(self.geom[ati], self.geom[atj], self.geom[atk])
                            if alpha > 175. * np.pi / 180.:
                                if ati < atk:
                                    lin = [ati, atj, atk] 
                                else:
                                    lin = [atk, atj, ati] 
                                if lin not in self.linear:
                                    self.linear.append(lin)

        return

    def calc_maxbond(self):
        """
        Needed to find rigid segments
        Takes the maximum of all bond matrices
        """

        self.maxbond = self.bonds[0]
        for bb in self.bonds:
            self.maxbond = np.maximum(self.maxbond, bb)

        return

    def reset_order(self) -> None:
        """Reinitialize the bond matrix and the radicals 
        """
        self.bonds = []
        self.rads = []
        self.characterize()

def main():
    """
    This is the main object of the code, the stationary point
    """

if __name__ == "__main__":
    main()
