from kinbot.species_routing import routing_key, routing_name, conformer_name
import os
import re
import random
import time
import copy
import logging
from shutil import copyfile

import numpy as np
from ase.db import connect
from ase import Atoms
from ase.units import invcm, Hartree, kcal, mol, kB
from ase.thermochemistry import IdealGasThermo
import rmsd

from kinbot.exceptions import is_proton
from kinbot import geometry
from kinbot import zmatrix
from kinbot.stationary_pt import StationaryPoint
from kinbot import constants
from kinbot.frequencies import thermochemical_frequencies
from kinbot import conformer_records
from kinbot.conformer_counting import evaluate_members, CountingError, preserve_counting_error
from kinbot.stereo_identity import optical_scope, configured_geometry_allowed
from dataclasses import replace

logger = logging.getLogger('KinBot')


class Conformers:
    """
    Class that does all the steps for the conformers of one species
    """
    def __init__(self, species, par, qc, semi_emp=0):
        """
        species: instance of StationaryPoint
        qc: instance of QuantumChemistry
        semi_emp: is this search at L0 or at L1. The latter is the default.
        """
        self.species = species
        self.bimol = bool(par.get('bimol'))
        self.optical_population = par.get('optical_population', 'specified')
        self.strict_counting = bool(par.get('multi_conf_tst', 0))
        if not getattr(species, 'wellorts', 0):
            optical_scope(species, self.optical_population)
        self.qc = qc
        # status of the conformational analysis
        # -1: not yet started
        # 0: running
        # 1: finished
        # -999:failed
        self.scycconf = -1
        self.sconf = -1

        self.grid = par['conf_grid']
        self.diffthrs = par['difference_threshold']

        # final geometries of the cyclic search
        self.cyc_conf_geoms = []

        # for each conformer, check the index of its progress
        self.cyc_conf_index = []
        # dihedral atoms of the cyclic conformers
        self.cyc_dih_atoms = []
        # dihedral values of the cyclic conformers
        self.cyc_dih_values = []
        # number of cyclic conformers generated
        self.cyc_conf = 0

        # number of open chain conformers generated
        self.conf = 0

        # -1 (not finished), 0 (successful) or
        # 1 (failed) for each cyclic conformer
        self.cyc_conf_status = []
        # -1 (not finished), 0 (successful) or
        # 1 (failed) for each open chain conformer
        self.conf_status = []
        self.zf = par['zf']

        # do semi empirical conformer search?
        self.semi_emp = semi_emp

        # Maximum number of diherals for which exhaustive
        # conformation searches are done
        self.max_dihed = par['max_dihed']
        # Number of random conformers in case no
        # exhaustive search is done
        self.nconfs = par['random_conf']

        self.info = True
        
        if semi_emp:
            # Maximum number of diherals for which exhaustive
            # conformation searches are done
            self.max_dihed = par['l0_max_dihed']
            # Number of random conformers in case no
            # exhaustive search is done
            self.nconfs = par['l0_random_conf']

        # db to be used for skipping conf generation
        self.db = connect('kinbot.db')

        self.imagfreq_threshold = par['imagfreq_threshold']
        self.flat_ring_dih_angle = par['flat_ring_dih_angle']
        self.print_warning = True
        # Retain the actual calculation selected by check_conformers so
        # downstream properties can load a coherent geometry/property record.
        self.selected_job = None
        self.selected_conf = None
        self.calculation_records = {}
        self.hir_restart_count = 0

    def _published_hir_result(self):
        """Keep an accepted L1 HIR refinement when revisiting older samples.

        Publication already saves the complete result and its source under
        ``conf/..._low``. An ordinary conformer or an L2 result is not evidence
        of an L1 HIR refinement.
        """
        if not self.bimol or self.semi_emp or self.strict_counting:
            return None
        name = str(self.get_name())
        rows = list(self.db.select(name=f'conf/{name}_low'))
        if not rows:
            return None
        row = rows[-1]
        parent = name if self.species.wellorts else name + '_well'
        match = re.fullmatch(re.escape(parent) + r'_hir_restart_(\d+)(?:_freq_recovery_\d+)?',
                             row.data.get('copied_from_job', ''))
        if not match or row.data.get('status') != 'normal':
            return None
        if (list(row.symbols) != list(self.species.atom)
                or not configured_geometry_allowed(
                    self.species, row.positions, self.optical_population)):
            return None
        for key in ('energy', 'zpe', 'frequencies'):
            value = row.data.get(key)
            if value is None or not np.all(np.isfinite(value)):
                return None
        if self.species.natom > 1 and not len(row.data['frequencies']):
            return None
        self.hir_restart_count = int(match[1])
        return row

    def _keep_hir_result(self, row, energy, zpe):
        if (row is None or row.data['energy'] * constants.EVtoHARTREE
                + row.data['zpe'] > energy + zpe):
            return False
        self.selected_job, self.selected_conf = row.name, 'low'
        logger.info('Keeping accepted HIR-refined calculation %s from %s.',
                    row.name, row.data['copied_from_job'])
        return True

    def generate_ring_conformers(self, cart):
        """
        Generate the conformers of a cyclic structure
        by randomly sampling the dihedrals of the ring
        """
        # iterate the different rings in the species
        ncyc = len(self.species.cycle_chain)
        for cyc in self.species.cycle_chain:
            if len(cyc) > 3:  # three membered rings don't have conformers
                dihs = []  # list of the ring dihedrals
                for i, at in enumerate(cyc):
                    dihs.append([cyc[i-3], cyc[i-2], cyc[i-1], cyc[i]])

                # define the flatness of the ring by the sum of the
                # absolute values of the dihedrals along the ring
                # divided by the number of atoms in the ring
                cycdih = 0.
                # list of flat sections of the ring
                flat_ring_dih = []  
                for dih in dihs:
                    val = geometry.calc_dihedral(cart[dih[0]], cart[dih[1]],
                                                 cart[dih[2]], cart[dih[3]])[0]
                    if abs(val) < self.flat_ring_dih_angle:
                        flat_ring_dih.append(True)
                    else:
                        flat_ring_dih.append(False)
                        cycdih += np.abs(val)
                # only care about flatness for non-flat parts
                n_dih_nonflat = len(cyc) - np.sum(flat_ring_dih)
                if n_dih_nonflat > 0:
                    cycdih /= float(n_dih_nonflat) 
                else:  # for instance benzene
                    self.cyc_conf_geoms.append(copy.deepcopy(cart))
                    continue

                # randomly select at most N-3 dihedrals,
                # with N the number of non-flat dihedrals in the ring
                # number of independent dihedrals
                if n_dih_nonflat < 4:
                    nd = 1
                else:
                    nd = n_dih_nonflat - 3
                random_dihs = list(random.sample(list(np.array(dihs)[[not f for f in flat_ring_dih]]), nd))
                
                # number of conformers (nc) per ring conformer:
                # 4, 5, 6 member rings nc = 3 ^ nd
                # 7+ member rings = 27
                if len(cyc) < 7:
                    nc = np.power(3, nd)
                else:
                    nc = 27  # 3 ^ (6-3)

                # new thing for structures with multiple rings (whether fused or not)
                nc = int(nc / ncyc)

                for i in range(nc):
                    self.cyc_dih_atoms.append(random_dihs)
                    # values the dihedrals will be modified to
                    values = []
                    for j in range(nd):
                        values.append(cycdih*(np.mod(i // np.power(3, j), 3) - 1))
                    self.cyc_dih_values.append(values)
                    self.cyc_conf_index.append(-1)
                    self.cyc_conf += 1
            else:
                self.cyc_conf_geoms.append(copy.deepcopy(cart))

        for ci in range(self.cyc_conf):
            self.start_ring_conformer_search(ci, copy.deepcopy(self.species.geom))

    def start_ring_conformer_search(self, index, cart):
        """
        index: number of the conformer
        In each iteration a given dihedral is changed, and then in the 
        next one it's fixed and another one is changed, and then two are
        fixed and the next one is changed, until all are at their desired values
        """
        if self.cyc_conf_index[index] == len(self.cyc_dih_atoms[index]) - 1:
            # this conformer has finished
            return 0
        else:
            self.cyc_conf_index[index] += 1
            fix = []
            change = []
            for j, da in enumerate(self.cyc_dih_atoms[index]):
                if j == self.cyc_conf_index[index]:
                    new_dih = self.cyc_dih_values[index][j]
                    change.append([da[0] + 1, da[1] + 1, da[2] + 1, da[3] + 1, new_dih])
                    break
                else:
                    fix.append([da[0] + 1, da[1] + 1, da[2] + 1, da[3] + 1])
            for i in range(self.species.natom - 1):
                for j in range(i+1, self.species.natom):
                    if self.species.bond[i][j] > 0:
                        fix.append([i + 1, j + 1])
            self.qc.qc_ring_conf(self.species, cart, fix, change, index, self.cyc_conf_index[index])
        return 1

    def test_ring_conformer(self, index):
        """
        Test whether a conformer has the same bond matrix as the original structure.
        Returns the conformer object and -1 if not yet finished, 0 if same, and 1 if not.
        """
        job = self.get_job_name(index, cyc=1)

        status, geom = self.qc.get_qc_geom(job, self.species.natom)
        if status == 1:  # still running
            return np.zeros((self.species.natom, 3)), -1
        elif status == -1:  # conformer search failed
            logger.debug('Conformer search failed for scan point {}'.format(job))
            return np.zeros((self.species.natom, 3)), 1
        else:
            if self.start_ring_conformer_search(index, geom):
                logger.debug('Running the next dihedral for conformer {}'.format(job))
                return geom, -1
            else:
                # check if all the bond lenghts are withing 10% or the original bond lengths
                dummy = StationaryPoint('dummy',
                                       self.species.charge,
                                       self.species.mult,
                                       atom=self.species.atom,
                                       geom=geom)
                from kinbot.hydrogen_bridges import copy_ts_bridges
                copy_ts_bridges(self.species, dummy)
                dummy.bond_mx()
                dummy.calc_chemid()
                if geometry.equal_geom(self.species, dummy, 0.10):
                    logger.debug('Successfully finished conformer {}'.format(job))
                    return geom, 0
                else:
                    logger.debug('Conformer too far from original structure {}'.format(job))
                    return np.zeros((self.species.natom, 3)), 1

    def check_ring_conformers(self, wait=0):
        """
        Check if the conformer optimizations finished.
        Test them, and submit frequency calculations.
        Then select the lowest energy one.
        returns:
        *status: 0 if still running, 1 if finished
        *geometries of all the conformers
        wait: wait for all the conformer calculations to finish before returning anything
        """
        if len(self.cyc_conf_status) < self.cyc_conf:
            for i in range(self.cyc_conf):
                self.cyc_conf_status.append(-1)
        while 1:
            # check if conformational search is finished
            for i, si in enumerate(self.cyc_conf_status):
                if si == -1:
                    self.cyc_conf_status[i] = self.test_ring_conformer(i)[1]
            if all([si >= 0 for si in self.cyc_conf_status]):
                geoms = [self.species.geom]  # list used for intermediate ring conformer generation
                final_geoms = []
                for ci in range(self.cyc_conf):
                    si = self.cyc_conf_status[ci]
                    if si == 0:  # this is a valid confomer
                        job = self.get_job_name(ci, cyc=1)
                        err, geom = self.qc.get_qc_geom(job, self.species.natom)
                        geoms.append(geom)
                        final_geoms.append(geom)
                    else:
                        final_geoms.append(np.zeros((self.species.natom, 3)))
                self.write_profile(self.cyc_conf_status, final_geoms, [0 for gi in final_geoms], ring=1)
                return 1, geoms
            else:
                if wait:
                    time.sleep(1)
                else:
                    return 0, np.zeros((self.species.natom, 3))

    def generate_conformers(self, rotor, cart, print_warning=False):
        """
        Generate guesses for all of the canonical conformers.
        This is a recursive routine to generate them.
        rotor: the rotor number in the order it was discovered
        if -999, then just do a single calculation at the given geometry
        """
        if self.cyc_conf == 0:
            cycles = 1
        else:
            cycles = self.cyc_conf

        name = self.get_name()
 
        # what is the value of cycles
        # what is value of all things associated w/ conf generation
        # what is length of conf_dihed?
        theoretical_confs = np.power(self.grid, len(self.species.conf_dihed)) * cycles

        if rotor != -999:
            if len(self.species.conf_dihed) > self.max_dihed or theoretical_confs > self.nconfs:
                if rotor == 0:
                    if self.info: 
                        logger.info('\tRandom conformer search is carried out for {}.'.format(name))
                        self.info = False

                    # skipping generation if done
                    completed = self.completed_conformers()
                    if completed:
                        self.conf = completed
                        logger.debug('\t{} finished conformers found in kinbot.db, generation is skipped for {}.'.format(completed, name))
                        return 1

                self.generate_conformers_random_sampling(cart)
                return 0

        # retraction from the recursion
        if rotor == len(self.species.conf_dihed) or rotor == -999:
            self.qc.qc_conf(self.species, cart, self.conf, semi_emp=self.semi_emp)
            if self.conf == 0:
                logger.debug('Theoretical number of conformers is {} for {}.'.format(theoretical_confs, name))
            self.conf += 1
            return 0

        # skipping generation if done
        completed = self.completed_conformers()
        if completed:
            self.conf = completed
            if print_warning:
                logger.debug('Theoretical number of conformers is {} for {}.'.format(theoretical_confs, name))
                logger.info('\t{} finished conformers found in kinbot.db, generation is skipped for {}.'.format(completed, name))
            return 1

        cart = np.asarray(cart)
        zmat_atom, zmat_ref, zmat, zmatorder = zmatrix.make_zmat_from_cart(self.species, rotor, cart, 1)

        rotor += 1

        for gr in range(self.grid):
            zmat[3][2] += 360. / self.grid
            for i in range(4, self.species.natom):
                if zmat_ref[i][2] == 4:
                    zmat[i][2] += 360. / self.grid
                if zmat_ref[i][2] == 1:
                    zmat[i][2] += 360. / self.grid
            cartmod = zmatrix.make_cart_from_zmat(zmat, zmat_atom, zmat_ref, self.species.natom, self.species.atom, zmatorder)
            self.generate_conformers(rotor, cartmod)

        return 0

    def generate_conformers_random_sampling(self, ini_cart):
        """
        Generate a random sampling of each dihedral for a number nconfs of conformers
        """
        if self.cyc_conf > 1:
            nrandconf = int(round(self.nconfs/self.cyc_conf) + 2)
        else:
            nrandconf = self.nconfs

        for ni in range(nrandconf):
            cart = copy.deepcopy(ini_cart)
            if ni == 0:
                sample = [0. for di in self.species.conf_dihed]
            else:
                sample = [random.choice([0., 120., 240.]) for di in self.species.conf_dihed]
            for rotor in range(len(self.species.conf_dihed)):
                zmat_atom, zmat_ref, zmat, zmatorder = zmatrix.make_zmat_from_cart(self.species, rotor, cart, 1)
                zmat[3][2] += sample[rotor]
                for i in range(4, self.species.natom):
                    if zmat_ref[i][2] == 4:
                        zmat[i][2] += sample[rotor]
                    if zmat_ref[i][2] == 1:
                        zmat[i][2] += sample[rotor]
                cart = zmatrix.make_cart_from_zmat(zmat, zmat_atom, zmat_ref, self.species.natom, self.species.atom, zmatorder)
            self.qc.qc_conf(self.species, cart, self.conf, semi_emp=self.semi_emp)
            self.conf += 1
        return 0

    def test_conformer(self, conf):
        """
        Test whether a conformer has the same bond matrix as the original structure.
        Returns the conformer object and -1 if not yet finished, 0 if same, and 1 if not.
        """
        add = ''
        if self.semi_emp:
            add = 'semi_emp_'
        job = self.get_job_name(conf, add=add)

        status, geom = self.qc.get_qc_geom(job, self.species.natom)
        if status == 1:  # still running
            return np.zeros((self.species.natom, 3)), -1
        elif status == -1:  # conformer search failed
            return np.zeros((self.species.natom, 3)), 1
        else:
            # check if all the bond lenghts are withing 10% of the original bond lengths
            dummy = StationaryPoint('dummy',
                                    self.species.charge,
                                    self.species.mult,
                                    atom=self.species.atom,
                                    geom=geom)
            from kinbot.hydrogen_bridges import copy_ts_bridges
            copy_ts_bridges(self.species, dummy)
            dummy.bond_mx()
            dummy.calc_chemid()
            if geometry.equal_geom(self.species, dummy, 0.10):
                return geom, 0
            else:
                return np.zeros((self.species.natom, 3)), 1

    def check_conformers(self, wait=0):
        """
        Check if the conformer optimizations finished.
        Test connectivity and frequencies.
        Then select the lowest energy one (incl zpe).
        returns:
        *status: 0 if still running, 1 if finished
        *geometry of lowest energy conformer
        wait: wait for all the conformer calculations to finish before returning anything
        """
        if len(self.conf_status) < self.conf:
            for i in range(len(self.conf_status), self.conf):
                self.conf_status.append(-1)
        status = self.conf_status

        lowest_conf = str(0).zfill(self.zf)  # the index of the lowest conf, to be updated as we go

        while 1:
            # check if conformational search is finished
            name = self.get_name()
            for i, si in enumerate(status):
                if si == -1:
                    status[i] = self.test_conformer(i)[1]
            # problem: if the first sample has 2 imaginary frequencies, what to do then?
            if all([si >= 0 for si in status]):
                ring_job = (getattr(self.species, 'cycloadduct_minimum_job', None)
                            if self.bimol and not self.semi_emp else None)
                if ring_job:
                    # This mapped ring already passed the L1 minimum checks.
                    # Include it once in selection and MC counting, keeping
                    # the stored number of ordinary conformer jobs unchanged.
                    status = [*status, 0]
                if not self.species.wellorts:
                    lowest_job = f'{name}_well'
                else:
                    lowest_job = name
                *_, last_row = self.db.select(name=f'{lowest_job}')
                if self.strict_counting and not self.semi_emp:
                    for field in ('energy', 'zpe'):
                        conformer_records.finite_energy(last_row.data.get(field),
                                                        f'{lowest_job} {field}')
                lowest_e_geom = last_row.positions
                parent_allowed = configured_geometry_allowed(
                    self.species, lowest_e_geom, self.optical_population)
                if not parent_allowed:
                    logger.warning('Cached parent %s has a different configured stereoisomer; '
                                   'selecting from valid conformer calculations instead.', lowest_job)
                # The following refers to the conformer with lowest E + ZPE, 
                # not the individual lowest.
                lowest_energy = np.inf
                lowest_zpe = np.inf
                final_geoms = []  # list of all final conformer geometries
                totenergies = []
                frequencies = []
                accepted_hir = self._published_hir_result()

                if all(status) and not self.semi_emp:
                    if accepted_hir is not None:
                        parent_energy = (last_row.data['energy'] * constants.EVtoHARTREE
                                         if parent_allowed else np.inf)
                        if self._keep_hir_result(accepted_hir, parent_energy, last_row.data['zpe']):
                            return (1, 'low', accepted_hir.positions,
                                    accepted_hir.data['energy'] * constants.EVtoHARTREE,
                                    final_geoms, totenergies, frequencies, status)
                    if not parent_allowed:
                        from kinbot.stereo_routing import StereoRoutingError
                        raise StereoRoutingError(f'No valid conformer or compatible parent for {name}.')
                    # The selected record must retain charge, spin and any
                    # corrected H2+ reference, not only thermochemistry.
                    row_id = self.qc.publish_result(last_row, f'conf/{name}_low')
                    self.db.update(row_id, data={'nconf': self.conf})
                    self.copy_low_log(lowest_job)
                    #logger.warning(f'All conformer optimizations failed for {name}.')

                    self.selected_job = lowest_job
                    self.selected_conf = lowest_conf
                    return 1, lowest_conf, lowest_e_geom, last_row.data.get('energy') * constants.EVtoHARTREE,\
                           final_geoms, totenergies, frequencies, status

                for ci in range(self.conf + bool(ring_job)):
                    if status[ci] == 0:  # this is a valid confomer
                        add = ''
                        if self.semi_emp:
                            add = 'semi_emp_'
                        job = ring_job if ci == self.conf else self.get_job_name(ci, add=add)
                        if self.strict_counting and not self.semi_emp:
                            rows = list(self.db.select(name=job))
                            data = rows[-1].data if rows else {}
                            for field in ('energy', 'zpe'):
                                conformer_records.finite_energy(data.get(field), f'{job} {field}')
                        err, energy = self.qc.get_qc_energy(job)
                        err, zpe = self.qc.get_qc_zpe(job)
                        err, geom = self.qc.get_qc_geom(job, self.species.natom)
                        err, freq = self.qc.get_qc_freq(job, self.species.natom)
                        self.calculation_records[ci] = {
                            'source_job': job, 'electronic_energy_hartree': float(energy),
                            'zpe_hartree': float(zpe)}
                        if not self.semi_emp and self.strict_counting:
                            self.calculation_records[ci].update(conformer_records.hessian_record(
                                self.qc, job, geom, self.species.atom))
                        final_geoms.append(geom)
                        totenergies.append(energy + zpe)
                        if freq != []:
                            frequencies.append(freq)
                        else:
                            frequencies.append(None)
                        if not configured_geometry_allowed(self.species, geom, self.optical_population):
                            # Keep the observation for find_unique's inventory,
                            # but never make it the selected configured parent.
                            if self.semi_emp:
                                status[ci] = 1
                            continue
                        if not self.semi_emp and self.species.natom > 1:
                            values = np.asarray(freq)
                            invalid = (err != 0 or not len(values)
                                       or not np.all(np.isfinite(values)))
                            if self.species.wellorts:
                                invalid |= (np.count_nonzero(values < 0) == 0
                                            or np.count_nonzero(values < 0) >= 3
                                            or np.count_nonzero(values < -self.imagfreq_threshold) >= 2)
                            else:
                                invalid |= np.any(values <= -self.imagfreq_threshold)
                            if invalid:
                                # Every member can enter a population sum,
                                # even if it cannot replace the minimum.
                                status[ci] = 1
                                continue
                        if lowest_energy is np.inf:
                            if self.species.natom > 1:
                                # job fails if conformer freq array is empty
                                if len(freq) > 0:
                                    if self.species.wellorts:
                                        if freq[0] >= 0.:
                                            err = -1
                                        if self.species.natom > 2 and freq[1] <= -1 * self.imagfreq_threshold:
                                            err = -1
                                    else:
                                        if freq[0] <= -1 * self.imagfreq_threshold:
                                            err = -1
                                else:
                                    logger.warning("Conformer {} failed due to empty freq array".format(ci))
                                    err = -1
                            if not self.bimol and err == 0 and not self.semi_emp:
                                lowest_energy = energy
                                lowest_zpe = zpe
                        if (not self.bimol or err == 0) and energy + zpe <= lowest_energy + lowest_zpe:
                            err, freq = self.qc.get_qc_freq(job, self.species.natom)
                            ratio = 0.8
                            # job fails if conformers freq array is empty
                            if len(freq) > 0:
                                if self.species.wellorts:
                                    if freq[0] / self.species.freq[0] < ratio:
                                        err = -1 
                                    if freq[0] / self.species.freq[0] > 1. / ratio:
                                        err = -1 
                                    if self.species.natom > 2 and freq[1] <= 0.:
                                        err = -1
                                else:
                                    if freq[0] <= -1. * self.imagfreq_threshold:  # note that now we allow negative frequencies here as well
                                        err = -1
                            elif self.species.natom > 1:
                                logger.warning("Conformer {} failed due to empty freq array".format(ci))
                                err = -1
                            if err == 0:
                                lowest_job = job
                                lowest_conf = str(ci).zfill(self.zf)
                                lowest_energy = energy
                                lowest_zpe = zpe
                                lowest_e_geom = geom
                        if err == -1:
                            status[ci] = 1  # make it invalid
                    else:
                        totenergies.append(0.)
                        final_geoms.append(np.zeros((self.species.natom, 3)))
                        if self.species.natom == 1:
                            frequencies.append(None)
                        elif self.species.natom == 2:
                            frequencies.append(np.zeros(self.species.natom * 3 - 5)) 
                        else:
                            frequencies.append(np.zeros(self.species.natom * 3 - 6))

                self.write_profile(status, final_geoms, totenergies)

                if self.semi_emp:
                    # L0 energies cannot be compared with the L1 parent.
                    # With no valid L0 result, Optimize runs its ordinary
                    # conformer search instead of promoting the L1 parent.
                    self.selected_job = lowest_job if np.isfinite(lowest_energy) else None
                    self.selected_conf = lowest_conf if self.selected_job else None
                    return 1, self.selected_conf, lowest_e_geom, lowest_energy, \
                           final_geoms, totenergies, frequencies, status

                # Check if at least one conformer has the same enrgy as the L1 parent structure
                if self.species.wellorts:
                    *_, l1_last_row = self.db.select(name=self.species.name)
                else:
                    *_, l1_last_row = self.db.select(name=f'{name}_well')
                l1energy = l1_last_row.data.get('energy') * constants.EVtoHARTREE
                l1energy += l1_last_row.data.get('zpe')
                parent_allowed = configured_geometry_allowed(
                    self.species, l1_last_row.positions, self.optical_population)
                if not parent_allowed and not np.isfinite(lowest_energy) and accepted_hir is None:
                    from kinbot.stereo_routing import StereoRoutingError
                    raise StereoRoutingError(f'No valid conformer or compatible parent for {name}.')
                keep_parent = not np.isfinite(lowest_energy) or not any(
                    abs(en - l1energy) < self.diffthrs * constants.KCALtoHARTREE for en in totenergies)
                if ring_job:
                    keep_parent = l1energy < lowest_energy + lowest_zpe
                if parent_allowed and keep_parent:
                    if self.print_warning:
                        logger.warning(f'\tNone of {self.species.name} '
                                       'conformers has the same energy as its '
                                       'parent structure.')
                        self.print_warning = False
                    lowest_job = l1_last_row.name
                    lowest_conf = 'low'
                    lowest_e_geom = l1_last_row.positions
                    # This return field is electronic energy in Hartree;
                    # only totenergies and the comparison above include ZPE.
                    lowest_energy = l1_last_row.data.get('energy') * constants.EVtoHARTREE
                    if self.bimol:
                        lowest_zpe = l1_last_row.data['zpe']

                if self.bimol and self._keep_hir_result(accepted_hir, lowest_energy, lowest_zpe):
                    return (1, 'low', accepted_hir.positions,
                            accepted_hir.data['energy'] * constants.EVtoHARTREE,
                            final_geoms, totenergies, frequencies, status)
                
                row = next(self.db.select(name=lowest_job, sort='-id', limit=1))
                row_id = self.qc.publish_result(row, f'conf/{name}_low')
                self.db.update(row_id, data={'nconf': self.conf})
                self.copy_low_log(lowest_job)

                self.selected_job = lowest_job
                self.selected_conf = lowest_conf
                return 1, lowest_conf, lowest_e_geom, lowest_energy,\
                       final_geoms, totenergies, frequencies, status

            else:
                if wait:
                    time.sleep(1)
                else:
                    return 0, lowest_conf, np.zeros((self.species.natom, 3)), \
                           self.species.energy, np.zeros((self.species.natom, 3)), \
                           np.zeros(1), np.zeros(1), np.zeros(1)


    def add_new_conf_from_hir(self, geom) -> None:
        """Generate new conformer found during hir calculations.

        Args:
            geom (_type_): cartesian geometry of the lowest energy point along all hir
        """
        self.qc.qc_conf(self.species, geom, self.conf, semi_emp=self.semi_emp)
        for low in (self.low_log(), self.low_vib()):
            if os.path.exists(low):
                logger.debug(f'Removing file {low}')
                os.remove(low)
        self.conf += 1


    def lowest_conf_info(self):
        """
        in case conformer search was successfully skipped on restart, 
        this reads the energy and geometry of the lowest energy conf directly
        """
        name = self.get_name()

        job = 'conf/{}_low'.format(name)
        try:
            err, energy = self.qc.get_qc_energy(job)
            err, zpe = self.qc.get_qc_zpe(job)
            err, geom = self.qc.get_qc_geom(job, self.species.natom)
        except ValueError:
            _ = self.check_conformers()
            err, energy = self.qc.get_qc_energy(job)
            err, zpe = self.qc.get_qc_zpe(job)
            err, geom = self.qc.get_qc_geom(job, self.species.natom)
                
        if not configured_geometry_allowed(self.species, geom, self.optical_population):
            logger.warning('Cached conformer %s has a different configured stereoisomer; '
                           'rechecking the individual conformer calculations.', job)
            if not self.conf:
                # A cached restart can skip sampling entirely. Reuse a valid
                # parent directly rather than entering the all-failed search
                # path, which also tries to copy native conformer output files.
                parent = name if self.species.wellorts else name + '_well'
                parent_status, parent_geom = self.qc.get_qc_geom(parent, self.species.natom)
                rows = list(self.db.select(name=parent))
                complete = bool(rows and all(rows[-1].data.get(field) is not None
                                            for field in ('energy', 'zpe', 'frequencies')))
                if parent_status == 0 and complete and configured_geometry_allowed(
                        self.species, parent_geom, self.optical_population):
                    energy_status, parent_energy = self.qc.get_qc_energy(parent)
                    zpe_status, parent_zpe = self.qc.get_qc_zpe(parent)
                    if (energy_status == zpe_status == 0
                            and all(isinstance(value, (int, float, np.number)) and np.isfinite(value)
                                    for value in (parent_energy, parent_zpe))):
                        self.selected_job = parent
                        return parent_geom, parent_energy, parent_zpe
                from kinbot.stereo_routing import StereoRoutingError
                raise StereoRoutingError(f'No compatible cached conformer or parent for {name}.')
            result = self.check_conformers(wait=True)
            if result[0] != 1:
                from kinbot.stereo_routing import StereoRoutingError
                raise StereoRoutingError(f'No completed compatible conformer for {self.get_name()}.')
            job = self.selected_job
            _, zpe = self.qc.get_qc_zpe(job)
            return result[2], result[3], zpe
        self.selected_job = job
        return geom, energy, zpe

    def find_unique(self, conformers, energies, frequencies, valid, temp=None, boltz=None):
        """
        Given a set of conformers, finds the set of unique ones.
        Compare valid geometries only within 0.5 kcal/mol in E + ZPE.
        Duplicate comparison permits equivalent atom permutations and proper
        rotations. The complete lower-energy calculation is retained.
        Explicit mirror matching is a separate test without this energy gate.

        temp is temperature, and only exp(-G/RT) > boltz conformers are considered if defined.
        energies contains E + ZPE in Hartree, as returned by check_conformers.
        returns the geometries, total energies, frequencies, and indices (as in the /conf directory)
        """

        conformers_unq = []
        energies_unq = []
        zeroenergies_unq = []
        frequencies_unq = []
        indices_unq = []
        try:
            records = conformer_records.inventory(
                self.species, conformers, energies, frequencies, valid,
                getattr(self, 'calculation_records', {}))
            conformer_records.retain(self.species, records, [])
            records, groups = evaluate_members(
                self.species, records, getattr(self, 'optical_population', 'specified'),
                strict=getattr(self, 'strict_counting', True))
        except CountingError as error:
            preserve_counting_error(self.species, error)
            raise
        candidates = {member for group in groups for member in group}

        if temp is not None:
            if any(records[i].remaining_optical_weight is None for i in candidates):
                raise CountingError('Population pruning requires resolved conformer optical weights.')
            # calculate the Gibbs free energy for all conformers
            # at T = temp, P = 101325 Pa
            gibbs = [np.inf for _ in valid]
            for vi, val in enumerate(valid):
                geo_type = 'nonlinear'
                if vi not in candidates:
                    continue
                if frequencies == [None]:
                    vib_energies = [0]
                    geo_type = 'monatomic'
                else:
                    thermal_modes = thermochemical_frequencies(
                        frequencies[vi], getattr(self.species, 'wellorts', 0),
                        getattr(self, 'imagfreq_threshold', 50.))
                    # Supply the complete mode list so ASE can check its size,
                    # then discard the one imaginary reaction coordinate. Keep
                    # accepted secondary soft modes in the thermal partition.
                    vib_energies = [ff * invcm if ff >= 0 else 1j * abs(ff) * invcm
                                    for ff in thermal_modes]
                    if len(frequencies[vi]) == 3 * len(self.species.atom) - 5:
                        geo_type = 'linear'
                potentialenergy = energies[vi] * Hartree  # E + ZPE, in eV
                atoms = Atoms(symbols=self.species.atom, positions=conformers[vi])
                thermo = IdealGasThermo(vib_energies=vib_energies,
                                        potentialenergy=potentialenergy,
                                        atoms=atoms,
                                        geometry=geo_type,
                                        ignore_imag_modes=bool(getattr(self.species, 'wellorts', 0)),
                                        symmetrynumber=records[vi].sigma_ext,
                                        spin=(self.species.mult-1)/2)
                # The input already contains the calculation's ZPE. Add only
                # thermal corrections, removing ASE's additional harmonic ZPE.
                gibbs[vi] = (thermo.get_gibbs_energy(
                    temperature=temp, pressure=101325., verbose=False)
                    - thermo.get_ZPE_correction()
                    - kB * temp * np.log(records[vi].remaining_optical_weight))

        # Prune whole mirror-coverage groups. Explicit enumeration of two
        # equal mirrors and one representative with weight two give the same
        # group partition sum and therefore the same cutoff decision.
        ratios = [1.] * len(groups)
        if temp is not None and groups:
            group_g = []
            for group in groups:
                minimum = min(gibbs[member] for member in group)
                group_g.append(minimum - kB * temp * np.log(sum(
                    np.exp(-(gibbs[member] - minimum) / (kB * temp)) for member in group)))
            ratios = np.exp(-(np.asarray(group_g) - min(group_g)) / (kB * temp))
        records = list(records)
        for group, ratio in zip(groups, ratios):
            for vi in group:
                records[vi] = replace(records[vi], population_ratio=float(ratio))
                if temp is not None and ratio <= boltz:
                    records[vi] = replace(records[vi], exclusion_reason='population cutoff')
                    continue
                conformers_unq.append(conformers[vi])
                energies_unq.append(energies[vi])
                frequencies_unq.append(frequencies[vi])
                indices_unq.append(vi)

        # check_conformers already supplies E + ZPE. Keep these L1 ground
        # energies unless a later L2 calculation replaces the conformer.
        zeroenergies_unq = list(energies_unq)
        conformer_records.retain(self.species, records, indices_unq)
        return conformers_unq, energies_unq, zeroenergies_unq, frequencies_unq, indices_unq

    def write_profile(self, status, final_geoms, energies, ring=0):
        """
        Write a molden-readable file with the CONF analysis (geometries and total energies)
        """
        r = ''
        if ring:
            r = 'r'
        ff = open('conf/' + str(self.get_name()) + r + '.xyz', 'w')
        for i, st in enumerate(status):
            s = str(self.species.natom) + '\n'
            s += 'energy = ' + str(energies[i]) + '\n'
            for j, at in enumerate(self.species.atom):
                x, y, z = final_geoms[i][j]
                s += '{} {:.8f} {:.8f} {:.8f}\n'.format(at, x, y, z)
            if st == 0:  # valid conformer:
                ff.write(s)
        ff.close()

    def get_name(self):
        if self.bimol and getattr(self.species, 'bimol_product_job', None):
            return conformer_name(self.species, True)
        return self.species.name if self.species.wellorts else routing_key(self.species)

    def log_ext(self, job):
        """Extension of the output file that marks a finished job of this backend."""
        backend = self.qc.for_job(job)
        if getattr(backend, 'use_sella', False) or backend.qc in ('fc', 'orca'):
            return '_sella.log'
        if backend.qc == 'gauss':
            return '.log'
        if backend.qc == 'qchem':
            return '.out'
        if backend.qc in ('fc', 'orca'):
            return '_sella.log'
        raise NotImplementedError(f'Code {backend.qc} not available.')

    def low_log(self):
        """Output file copied for the selected conformer; its presence lets a
        restart skip the conformer search and read conf/<name>_low directly.

        The file is written by the L1 search, so its name follows the L1
        backend also when the L0 search (another backend under profiles) asks.
        """
        return f'conf/{self.get_name()}_low{self.log_ext(self.get_job_name(0))}'

    def completed_conformers(self):
        """Number of conformers of a finished search, or 0 if it did not finish.

        conf/<name>_low<ext> is written only after every conformer was checked,
        so the conformer jobs in kinbot.db are the complete search whatever the
        number of starting geometries (ring conformers) or random samples was.
        A job that crashed before saving its result leaves a gap; it is marked
        failed here instead of hiding the conformers after it.
        """
        if not os.path.exists(self.low_log()):
            if not is_proton(self.species.atom, self.species.charge, self.species.mult):
                return 0
            low = next(self.db.select(name=f'conf/{self.get_name()}_low', sort='-id', limit=1), None)
            if low is None or not low.data.get('proton_reference'):
                return 0
        add = 'semi_emp_' if self.semi_emp else ''
        # conf/<name>_low belongs to the L1 search; its count does not apply
        # to the L0 (_semi_emp_) search, which is found by name instead.
        nconf = None
        if not self.semi_emp:
            low_rows = list(self.db.select(name=f'conf/{self.get_name()}_low'))
            nconf = low_rows[-1].data.get('nconf') if low_rows else None
        if nconf:
            found = {i for i in range(int(nconf))
                     if self.db.count(name=self.get_job_name(i, add=add))}
        else:
            # Searches finished before the count was recorded: scan the names.
            prefix = self.get_job_name(0, add=add)[:-self.zf]
            pattern = re.compile(re.escape(prefix) + r'(\d+)$')
            found = set()
            for row in self.db.select(include_data=False):
                match = pattern.match(str(row.get('name', '')))
                if match:
                    found.add(int(match.group(1)))
        if not found:
            return 0
        count = max(found) + 1
        self.conf_status = [-1 if i in found else 1 for i in range(count)]
        return count

    def copy_low_log(self, lowest_job):
        """Copy the selected conformer's outputs to conf/<name>_low<ext>.

        For a saddle point the imaginary mode of a Sella job is in
        <job>_vib.xyz, which the L2 comparison reads from the _low copy.
        """
        source = lowest_job + self.log_ext(lowest_job)
        if os.path.isfile(source):
            copyfile(source, self.low_log())
        elif is_proton(self.species.atom, self.species.charge, self.species.mult):
            # The gas-phase proton has no worker log to copy.
            low = next(self.db.select(name=lowest_job, sort='-id', limit=1), None)
            if low is not None and low.data.get('proton_reference'):
                return
        else:
            logger.warning('%s is missing; %s not written, so a restart will '
                           'check every conformer again.', source, self.low_log())
        if os.path.isfile(lowest_job + '_vib.xyz'):
            copyfile(lowest_job + '_vib.xyz', self.low_vib())

    def low_vib(self):
        return f'conf/{self.get_name()}_low_vib.xyz'

    def get_job_name(self, idx, cyc=0, add=''):
        name = str(self.get_name())

        if cyc == 0:
            job = 'conf/' + name + '_' + add + str(idx).zfill(self.zf)
        else:
            job = 'conf/' + name + '_r' + str(idx).zfill(self.zf) + '_' + str(self.cyc_conf_index[idx]).zfill(self.zf)
        return job
