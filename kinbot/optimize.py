from kinbot.species_routing import routing_name, conformer_name
import os
import copy
import logging
import subprocess
import time

import rmsd
import numpy as np

from kinbot import frequencies
from kinbot.exceptions import is_proton
from kinbot import geometry
from kinbot import symmetry
from kinbot.conformer_records import update_member, hessian_record, ConformerDataError, finite_energy
from kinbot.stereo_identity import optical_scope, configured_geometry_allowed
from kinbot.conformers import Conformers
from kinbot.calculation import (load_calculation_record, selected_calculation_job,
                               publish_optimization_result, geometry_reference,
                               array_fingerprint)
from kinbot.hindered_rotors import HIR, recover_hir_model
from kinbot.molpro import Molpro
from kinbot.orca import Orca
from kinbot import reader_gauss, reader_qchem, reader_sella
from kinbot.stationary_pt import StationaryPoint
from kinbot import constants

logger = logging.getLogger('KinBot')


def same_ts_geometry(reference, refined, mode=None, refined_mode=None):
    """Apply the ordinary TS bond-length and, when available, mode checks."""
    return ((mode is not None and refined_mode is not None
             and geometry.matrix_corr(mode, refined_mode) > 0.9
             and geometry.equal_geom(reference, refined, 0.3))
            or geometry.equal_geom(reference, refined, 0.2))


def valid_ts_frequencies(freq, threshold):
    """Retain the ordinary TS tolerance for one small extra imaginary mode."""
    values = np.asarray(freq)
    return not (np.count_nonzero(values < 0) >= 3
                or np.count_nonzero(values < -threshold) >= 2
                or np.count_nonzero(values < 0) == 0)


class Optimize:
    """
    This class does the following:

    1. Conformational search of the species
    2. High level optimization and freq calc of the species
    3. Hindered rotor scans
    4. Repeat steps 2-3 as long as lower energy structures are found
    """

    def __init__(self, species, par, qc, wait=0, just_high=False,
                 defer_hir=False, conformers_only=False):
        """
        just_high: ony do high_level calculation
        """
        self.species = species
        bimol_endpoint = par.get('bimol') and just_high
        self.species.conformer_representation = ('MC-RRHO' if par.get('multi_conf_tst', 0) and not bimol_endpoint
                                                else 'selected conformer')
        self.species.optical_population = par.get('optical_population', 'specified')

        try:
            delattr(self.species, 'cycle_chain')
        except AttributeError:
            logger.debug(f"{self.species.chemid} has no cycle_chain attribute "
                         f"to delete")
        if self.species.wellorts or par['cluster']:
            self.species.characterize(bond_mx=self.species.bond)
        else:
            self.species.characterize()
        # qc_opt submits every vdW complex under its IRC name, since
        # different reactions can yield complexes with the same fragments.
        self.name = str(self.species.name) if just_high else routing_name(self.species)
        if not self.species.wellorts:
            optical_scope(self.species, self.species.optical_population)
        from kinbot.optical import bind_assumption
        bind_assumption(self.species, par)
        self.par = par
        self.qc = qc
        # wait for all calculations to finish before returning
        self.wait = wait

        self.shigh = -1
        self.just_high = just_high
        self.defer_hir = defer_hir
        self.conformers_only = bool(par.get('bimol') and conformers_only)
        if self.conformers_only:
            self.name = conformer_name(species, True)

        if not self.just_high:
            # status of the various parts
            # -1: not yet started
            #  0: running
            #  1: finished
            # -999:failed
            self.scycconf = -1
            self.ssemi_empconf = -1
            self.sconf = -1
            self.shir = -1
        else:
            # Do not perform conformer search for vdW wells
            self.scycconf = 1
            self.ssemi_empconf = 1
            self.sconf = 1
            self.shir = 1

        # restart counter: number of times the high-level and hir calculations
        # has been restarted in case a lower energy structure has been found
        self.restart = 0

        self.skip_conf_check = 0  # initialize

    def _ensure_selected_hessian(self):
        """Prepare projection from the selected source, recovering old caches."""
        if getattr(self, '_projection_failure', None):
            return False
        try:
            return self._read_selected_hessian()
        except (ValueError, OSError, subprocess.SubprocessError) as error:
            # Keep the accepted stationary calculation if its optional Hessian
            # cannot be recovered. Do not combine full harmonic frequencies
            # with additional torsional partition functions.
            reason = f'no usable selected-geometry Hessian: {error}'
            logger.warning('%s: %s; retaining harmonic frequencies and omitting '
                           'hindered rotors.', self.name, reason)
            self._projection_failure = reason
            self.shir = 1
            hir = getattr(self.species, 'hir', None)
            if hir is not None:
                hir.projection_failure = reason
            self.species.rotor_projection = {
                'method': 'harmonic_fallback', 'internal_rank': 0,
                'rotors': [{'rotor_index': i, 'projected': False, 'reason': reason}
                           for i in range(len(self.species.dihed))],
            }
            return False

    def _read_selected_hessian(self):
        job = selected_calculation_job(self)
        if getattr(self, '_projection_source', None) == job:
            return True
        hess = np.asarray(self.qc.read_qc_hess(job, self.species.natom))
        shape = (3 * self.species.natom, 3 * self.species.natom)
        if hess.shape != shape or not np.all(np.isfinite(hess)):
            recovery = self.qc.qc_freq(self.species, job,
                                       high_level=self.par['high_level'])
            status = self.qc.check_qc(recovery)
            if status == 'error':
                raise ValueError(f'Selected-geometry frequency recovery failed: {recovery}')
            if status != 'normal':
                return False
            rows = list(self.qc.db.select(name=recovery))
            if not rows:
                raise ValueError(f'Frequency recovery has no result record: {recovery}')
            row = rows[-1]
            if not np.allclose(row.positions, self.species.geom, rtol=0., atol=1.e-6):
                raise ValueError(f'Frequency recovery changed the selected geometry: {recovery}')
            hess = np.asarray(self.qc.read_qc_hess(recovery, self.species.natom))
            if hess.shape != shape or not np.all(np.isfinite(hess)):
                raise ValueError(f'Frequency recovery produced no usable Hessian: {recovery}')
            load_calculation_record(self.species, self.qc, recovery)
            self.selected_job = job = recovery
        self.species.hess = hess.tolist()
        self.species.hessian_source_job = job
        reference = geometry_reference(self.species)
        weighted = self.qc.hessian_is_massweighted(job)
        reference.update(hessian_source_job=job, hessian_sha256=array_fingerprint(hess),
                         hessian_massweighted=weighted,
                         hessian_unit=('hartree / (bohr^2 * amu)' if weighted else 'hartree / bohr^2'))
        self.species.optical_hessian_reference = reference
        self._projection_source = job
        return True

    def do_optimization(self):
        from kinbot.stereo_routing import StereoRoutingError
        try:
            return self._do_optimization()
        except (StereoRoutingError, ConformerDataError) as error:
            # Invalid calculation data invalidate this optimization,
            # not independent reactions already generated by KinBot.
            logger.warning('%s: rejecting this optimization because %s', self.name, error)
            self.shigh = -999
            return 0

    def _refinement_status(self, job):
        status = self.qc.check_qc(job)
        if status == 0 and self.qc.for_job(job).submitted_job_has_ended(job):
            logger.warning('%s: the submitted optimization left the queue '
                           'without a complete result.', job)
            return 'error'
        return status

    def _do_optimization(self):
        # An atom has no vibrational mode and a diatomic has only its stretch.
        # A rotor scan cannot remove either molecule's internal vibrations.
        scan_rotors = (self.par['rotor_scan'] and not self.par['multi_conf_tst']
                       and self.species.natom > 2 and not self.defer_hir)
        while 1:
            # do the conformational search
            if self.par['conformer_search'] == 1:
                # L0 pre-screening is for wells; saddle conformers use L1.
                l0_conformer_search = (self.par['l0_conformer_search'] == 1
                                       and not self.species.wellorts)
                if self.scycconf == -1 and self.sconf == -1:
                    logger.info('\tStarting conformational search of '
                                f'{self.name}')
                    self.species.confs = Conformers(self.species, self.par, self.qc)

                # first do the cyclic part of the molecule
                if self.scycconf == -1:
                    # start the ring conf search
                    if len(self.species.cycle_chain) > 0:
                        # there are rings in the molecule, do a search
                        self.species.confs.generate_ring_conformers(copy.deepcopy(self.species.geom))
                        # set the cyclic conf status to running
                        self.scycconf = 0
                    else:
                        # there are no rings in the molecule, continue from the current geometry
                        self.species.confs.cyc_conf_geoms = [copy.deepcopy(self.species.geom)]
                        # no ring conf search has to be done, set status to finished
                        self.scycconf = 1
                if self.scycconf == 0:
                    # ring conf search is running, check if finished
                    status, self.species.confs.cyc_conf_geoms = self.species.confs.check_ring_conformers()
                    if status:
                        # ring conf search is finished
                        self.scycconf = 1
                # First pre-screen well conformers at L0 if requested.
                if l0_conformer_search:
                    if self.ssemi_empconf == -1 and self.scycconf == 1:
                        logger.info('\tL0 conformer search is starting '
                                    f'for {self.name}')
                        # semi empirical part has not started yet
                        self.species.semi_emp_confs = Conformers(self.species, self.par, self.qc, semi_emp=1)
                        for geom in self.species.confs.cyc_conf_geoms:
                            # take all the geometries from the cyclic part
                            # generate the conformers for the current geometry
                            self.species.semi_emp_confs.generate_conformers(0, geom)
                        # set conf status to running
                        self.ssemi_empconf = 0
                    if self.ssemi_empconf == 0:
                        # Poll on subsequent calls as well as immediately after submission.
                        (status, lowest_conf, geom, self.semi_emp_low_energy,
                         self.semi_emp_conformers, self.semi_emp_energies,
                         _, self.semi_emp_valid) = \
                            self.species.semi_emp_confs.check_conformers(wait=self.wait)
                        if status == 1:
                            if lowest_conf is not None:
                                logger.info("\tL0 lowest-energy "
                                            f"conformer for species {self.name}"
                                            f" is number {lowest_conf}")
                            self.ssemi_empconf = 1
                else:
                    self.ssemi_empconf = 1
                if self.ssemi_empconf == 1 and self.scycconf == 1:
                    # do open chain part if cyclic (if there were any) and semi empirical (if requested) parts are done
                    if self.sconf == -1:
                        # open chain part has not started yet
                        # if semi empirical conformer were searched for, start from those,
                        # else start from cyclic conformers
                        if l0_conformer_search:
                            valid = [(geom, energy) for geom, energy, status in zip(
                                self.semi_emp_conformers, self.semi_emp_energies,
                                self.semi_emp_valid) if status == 0]
                            if valid:
                                # check_conformers supplies E + ZPE for this list.
                                minimum = min(energy for _, energy in valid)
                                seeds = [geom for geom, energy in valid
                                         if (energy - minimum) * constants.AUtoKCAL
                                         < self.par['l0_conformer_threshold']]
                                # The dihedrals were already sampled semi-empirically,
                                # so each surviving geometry is optimized as given.
                                self.species.confs.nconfs = 1
                                for geom in seeds:
                                    self.species.confs.generate_conformers(-999, geom)
                                logger.info("\tThere are {} structures below the {} kcal/mol threshold for species {} in the L0 search.". \
                                             format(len(seeds), self.par['l0_conformer_threshold'], self.name))
                            else:
                                # Seeding L1 with the ring conformers alone would
                                # skip the dihedral search entirely. Run the
                                # regular search instead.
                                logger.warning('No valid L0 conformers for %s; '
                                               'falling back to the standard conformer search.', self.name)
                                print_warning = True
                                for geom in self.species.confs.cyc_conf_geoms:
                                    self.skip_conf_check = self.species.confs.generate_conformers(
                                        0, geom, print_warning=print_warning)
                                    print_warning = False
                        else:
                            print_warning = True
                            for geom in self.species.confs.cyc_conf_geoms:
                                # take all the geometries from the cyclic part
                                # generate the conformers for the current geometry
                                self.skip_conf_check = self.species.confs.generate_conformers(0, geom, print_warning=print_warning)
                                print_warning = False
                        # set conf status to running
                        self.sconf = 0
                    if self.sconf == 0:
                        # conformational search is running
                        # check if the conformational search is done
                        if self.skip_conf_check == 0 \
                                or self.par['multi_conf_tst'] \
                                or self.par['print_conf'] \
                                or self.par['calc_aie']:
                            status, lowest_conf, geom, self.species.low_energy, conformers, energies, frequency_vals, valid =\
                                    self.species.confs.check_conformers(wait=self.wait)
                            if status == 1:
                                self.species.conformer_geom, self.species.conformer_energy, \
                                        self.species.conformer_zeroenergy, \
                                        self.species.conformer_freq, self.species.conformer_index = \
                                        self.species.confs.find_unique(conformers, 
                                        energies, 
                                        frequency_vals, 
                                        valid,
                                        self.par['multi_conf_tst_temp'],
                                        self.par['multi_conf_tst_boltz'])
                                logger.info(f'\tLowest energy conformer for species {self.name} is number {lowest_conf}')
                                if self.par['multi_conf_tst'] or self.par['print_conf'] or self.par['calc_aie']:
                                    logger.info(f'\tAt {self.par["multi_conf_tst_temp"]} K '
                                                f'with {100*self.par["multi_conf_tst_boltz"]}% '
                                                f'cutoff the unique conformers for species {self.name} '
                                                f'are {self.species.conformer_index}')
                                # save lowest energy conformer as species geometry
                                self.species.geom = geom
                                # save lowest energy conformer energy
                                self.species.energy = self.species.low_energy
                                # set conf status to finished
                                self.sconf = 1
                        elif self.skip_conf_check == 1 and self.restart == 0:
                            self.species.geom, self.species.energy, self.species.zpe = self.species.confs.lowest_conf_info()
                            logger.info('\tEnergy and geometry updated based on conf/{}_low file.'.format(self.name))
                            self.sconf = 1

            else:
                # no conf search necessary, set status to finished
                self.sconf = 1
            # Reverse searches open the selected L1 product before L2 or rotor calculations.
            if getattr(self, 'conformers_only', False):
                return 0
            if self.sconf == 1:  # conf search is finished
                # if the conformers were already done in a previous run
                if (self.par['conformer_search'] == 1 and not self.just_high
                        and self.restart == 0 and self.shigh == -1):
                    status, lowest_conf, self.species.geom, self.species.low_energy, conformers, energies, frequency_vals, valid = \
                        self.species.confs.check_conformers(wait=self.wait)
                    if status == 1:
                        # Load the accepted L1 record before L2/HIR starts.
                        # Later polls must not restore an earlier geometry or
                        # replace the rotor-projected frequencies with raw ones.
                        load_calculation_record(self.species, self.qc,
                                                selected_calculation_job(self))
                        if self.par.get('bimol') and not self.par['high_level']:
                            self.restart = self.species.confs.hir_restart_count
                            if self.restart:
                                # This L1 calculation already finished. Start
                                # with its scans, not another optimization of
                                # an older sample under a reused restart name.
                                self.shigh = 1

                while self.restart <= self.par['rotation_restart']:
                    # do the high level calculations
                    if self.par['high_level'] == 1 or self.restart > 0:
                        if self.shigh == -1:
                            if not self.par['high_level']:
                                # A low HIR point is constrained, not yet a new
                                # stationary conformer. Refine it at L1 too.
                                name = self.species.name
                                suffix = f'_hir_restart_{self.restart}'
                                if self.species.wellorts:
                                    self.qc.qc_opt_ts(self.species, self.species.geom,
                                                      high_level=0, ext=suffix)
                                else:
                                    self.qc.qc_opt(self.species, self.species.geom,
                                                   high_level=0, ext='_well' + suffix)
                                self._hir_refinement_job = self.log_name(0) + suffix
                            elif self.species.wellorts:
                                name = self.species.name
                                self.qc.qc_opt_ts(self.species, self.species.geom, high_level=1)
                                if self.par['multi_conf_tst']:
                                    for ci, conindx in enumerate(self.species.conformer_index):
                                        self.qc.qc_opt_ts(self.species, 
                                                          self.species.conformer_geom[ci], 
                                                          high_level=1,
                                                          ext=f'_{str(conindx).zfill(4)}_high',
                                                          )
                            else:
                                if self.just_high:
                                    name = self.species.name
                                    self.qc.qc_opt(self.species, self.species.geom, high_level=1, do_vdW=True)
                                else:
                                    name = routing_name(self.species)
                                    if getattr(self.species, 'cycloadduct_minimum_job', None):
                                        job = self._cycloadduct_l2_job(self.species.geom)
                                        self._ring_l2_jobs = {-1: job}
                                        self.qc.qc_opt(self.species, self.species.geom, high_level=1,
                                                       ext=job[len(name):])
                                    else:
                                        self.qc.qc_opt(self.species, self.species.geom, high_level=1)
                                if self.par['multi_conf_tst']:
                                    for ci, conindx in enumerate(self.species.conformer_index):
                                        geom = self.species.conformer_geom[ci]
                                        ext = f'_{str(conindx).zfill(4)}_high'
                                        if hasattr(self, '_ring_l2_jobs'):
                                            job = self._cycloadduct_l2_job(geom, conf=conindx)
                                            self._ring_l2_jobs[conindx] = job
                                            ext = job[len(name):]
                                        self.qc.qc_opt(self.species, geom, high_level=1, ext=ext)
                                if self.par['calc_aie']:
                                     for ci, conindx in enumerate(self.species.conformer_index):
                                        self.qc.qc_aie(self.species, 
                                                       self.species.conformer_geom[ci], 
                                                       ext=f'{str(conindx).zfill(4)}',
                                                       )
                                     logger.info('\tStarting AIE optimization(s) of {}'.format(name))
                            logger.info('\tStarting high level optimization(s) of {}'.format(name))
                            self.shigh = 0  # set the high status to running
                        if self.shigh == 0:
                            # high level calculation is running
                            # check if finished
                            job = getattr(self, '_hir_refinement_job', None) or self._l2_job()
                            status = self._refinement_status(job)
                            if status == 'error':
                                # found an error
                                logger.warning('High level optimization failed for {}'.format(self.name))
                                self.shigh = -999
                            elif status == 'normal':
                                self.compare_structures(job=job)  # accepts the explicitly requested result
                        if self.shigh == 0.5:  # the top one was tested already and was ok
                            stati = [0] * len(self.species.conformer_index)
                            for ci, conindx in enumerate(self.species.conformer_index):
                                if conindx < 0:
                                    # A terminal failure is not a job index;
                                    # log_name would resolve it to the parent.
                                    stati[ci] = 1
                                    continue
                                job = self._l2_job(conindx)
                                status = self._refinement_status(job)
                                if status not in ('normal', 'error'):
                                    continue
                                stati[ci] = 1
                                if status == 'normal':
                                    try:
                                        self.compare_structures(conf=conindx)
                                        continue
                                    except ConformerDataError as exc:
                                        # The primary L2 structure passed. A missing
                                        # property here affects only this conformer.
                                        logger.warning('Skipping L2 conformer %s because %s', job, exc)
                                update_member(self.species, conindx, accepted=False, source_job=job)
                                self.species.conformer_index[ci] = -999
                            if sum(stati) == len(self.species.conformer_index):
                                self.shigh = 1
                    else:
                        if (self.shigh == -1 and not self.par['conformer_search']
                                and not self.just_high):
                            # No later optimization supplies the L1 properties.
                            # Load them together before HIR/projection; product
                            # objects can still have an empty raw frequency list.
                            load_calculation_record(self.species, self.qc,
                                                    selected_calculation_job(self))
                        # no high-level calculations necessary, set status to finished
                        self.shigh = 1
                    if self.shigh == 1:
                        # do the HIR calculation
                        if scan_rotors:
                            if (not self.just_high
                                    and not self._ensure_selected_hessian()):
                                break
                            if self.shir == -1:
                                # hir not stated yet
                                logger.info('\tStarting hindered rotor calculations of {}'.format(self.name))
                                self.species.hir = HIR(self.species, self.qc, self.par)
                                self.species.hir.generate_hir_geoms(copy.deepcopy(self.species.geom), self.par['rigid_hir'])
                                self.shir = 0
                            if self.shir == 0:
                                # hir is running
                                # check if it is done:
                                status = self.species.hir.check_hir(wait=self.wait)
                                if status:  # Finished correctly
                                    if len(self.species.hir.hir_energies) > 0:
                                        # check if along the hir potential a structure was found with a lower energy
                                        # Preserve the original first-rotor reference
                                        # unless that scan failed or was skipped.
                                        min_en = next((
                                            self.species.hir.hir_energies[rotor][0]
                                            for rotor in range(len(self.species.dihed))
                                            if self.species.hir.is_valid_rotor(rotor)),
                                            np.inf)
                                        min_rotor = -1
                                        min_ai = -1
                                        # Search every converged point, including those on
                                        # rotors whose own reference failed: they passed the
                                        # geometry check, and a low point is a real conformer.
                                        for rotor in range(len(self.species.dihed)):
                                            for ai in range(self.species.hir.nrotation):
                                                # use a 0.1 kcal/mol cutoff for numerical noise
                                                if self.species.hir.hir_status[rotor][ai] == 0:  # do not test for fails
                                                    if self.species.hir.hir_energies[rotor][ai] < min_en - 1.6E-4:
                                                        min_en = self.species.hir.hir_energies[rotor][ai]
                                                        min_rotor = rotor
                                                        min_ai = ai
                                        if min_rotor > -1:
                                            self.restart += 1
                                            job = self.species.hir.point_job(min_rotor, min_ai)
                                            diff = (self.species.hir.hir_energies[min_rotor][0] - 
                                                    self.species.hir.hir_energies[min_rotor][min_ai]) * constants.AUtoKCAL 
                                            if self.restart < self.par['rotation_restart']:
                                                # lower energy structure found
                                                logger.warning(f'Lower energy conformer during HIR: {job}, diff = {np.round(diff, 2)} kcal/mol. Restart #{self.restart}')

                                                err, self.species.geom = self.qc.get_qc_geom(job, self.species.natom)
                                                # err, geom = self.qc.get_qc_geom(job, self.species.natom)
                                                # self.species.confs.add_new_conf_from_hir(geom)
                                                # QC owns cache/status conventions. Retire every
                                                # old scan and any reused L2 refinement source.
                                                if self.par['high_level']:
                                                    self.qc.invalidate_qc(self.log_name(1))
                                                for rotor in range(len(self.species.dihed)):
                                                    for ai in range(self.species.hir.nrotation):
                                                        self.qc.invalidate_qc(self.species.hir.point_job(rotor, ai))
                                                self._projection_source = None
                                                # set the status of high and hir back to not started
                                                self.shigh = -1
                                                self.shir = -1
                                            else:
                                                logger.warning(f'Lower energy during HIR: {job}, diff = {np.round(diff, 2)} kcal/mol. Reached max restart for this species.')
                                                self.shir = 1
                                        else:
                                            self.shir = 1
                                    else:
                                        self.shir = 1
                        else:
                            # no hir calculations necessary, set status to finished
                            self.shir = 1
                            if self.par['multi_conf_tst'] == 1:
                                logger.debug('No rotor scans performed because multi conformer TST is requested.')
                    if not self.wait or (self.shigh == 1 and self.shir == 1) or self.shigh == -999:
                        # break the loop if no waiting is required or
                        # if the hir calcs are done or
                        # if the high level calc failed
                        break
                    else:
                        time.sleep(1)
            # Complexes skip rotor scans, so shir alone can be 1 throughout L2.
            if self.shigh == 1 and self.shir == 1:
                symmetry.calculate_symmetry(self.species)

                # calculate the new frequencies with the internal rotations projected out
                if (scan_rotors and not self.just_high
                        and not getattr(self, '_projection_failure', None)):
                    recovered = recover_hir_model(self.species, self.qc, self.par,
                                                  allow_qc=True, wait=self.wait)
                    if recovered is None:
                        self.shir = 0
                        return 0
                    if not recovered:
                        fr_file = selected_calculation_job(self)
                        hess = (self.species.hess
                                if getattr(self, '_projection_source', None) == fr_file
                                else self.qc.read_qc_hess(fr_file, self.species.natom))
                        massweighted = self.qc.hessian_is_massweighted(fr_file)
                        self.species.hessian_source_job = fr_file
                        self.species.kinbot_freqs, self.species.reduced_freqs = frequencies.get_frequencies(
                            self.species, hess, self.species.geom, massweighted=massweighted)
                else:
                    self.species.kinbot_freqs = list(self.species.freq)
                    self.species.reduced_freqs = list(self.species.freq)

                # Raw frequencies remain attached to the selected calculation.
                # Thermal representations also correct accepted small imaginary
                # modes when there is no MC member writer to do it later.
                for attr in ('kinbot_freqs', 'reduced_freqs'):
                    setattr(self.species, attr, frequencies.thermochemical_frequencies(
                        getattr(self.species, attr), self.species.wellorts,
                        self.par.get('imagfreq_threshold', 50.)))

                publish_optimization_result(self)

                # write the L3 input and read the L3 energy, if available
                if self.par['L3_calc'] == 1:
                    if is_proton(self.species.atom, self.species.charge, self.species.mult):
                        self.species.l3energy = 0.
                    elif self.par['single_point_qc'] == 'molpro':
                        molp = Molpro(self.species, self.par)
                        key = self.par['single_point_key']
                        molp.create_molpro_input(do_vdW=self.just_high)
                        if self.par['queuing'] != 'local':
                            molp.create_molpro_submit(do_vdW=self.just_high)
                        status, molpro_energy = molp.get_molpro_energy(key, do_vdW=self.just_high)
                        if status:
                            self.species.l3energy = molpro_energy

                    elif self.par['single_point_qc'] == 'orca':
                        orca = Orca(self.species, self.par)
                        key = self.par['single_point_key']
                        # Keep two complexes with identical fragments separate.
                        name = self.name if self.just_high else ''
                        orca.create_orca_input(name=name)
                        if self.par['queuing'] != 'local':
                            orca.create_orca_submit(name=name)
                        status, orca_energy = orca.get_orca_energy(key, name=name)
                        if status:
                            self.species.l3energy = orca_energy

                    self.delete_files()

            if self.wait:
                if (self.shigh == 1 and self.shir == 1) or self.shigh == -999:
                    return 0
                time.sleep(1)
            else:
                return 0
            

    def delete_files(self):
        if self.par['delete_intermediate_files'] == 0:
            return 0
        if (getattr(self, 'defer_hir', False)
                or getattr(self, 'defer_cleanup', False)):
            # Bimolecular callers need these files through final IRC/export,
            # including after they resume the ordinary HIR refinement loop.
            return 0

        extensions = ['chk', 'py', 'sbatch', 'ase', 'pbs', 'com']

        # job names
        names = []
        zf = self.par['zf']
        if self.species.wellorts:
            names.append(self.name)
            names.append(self.name + '_high')
            names.append(self.name + '_IRC_F')
            names.append(self.name + '_IRC_R')
            names.append(self.name + '_IRC_F_prod')
            names.append(self.name + '_IRC_R_prod')

            if self.par['high_level'] == 1 and self.species.hir is not None:
                for count in range(self.species.hir.nrotation):
                    for rot_num in range(self.par['nrotation']):
                        names.append('hir/' + self.name + '_hir_' + str(count) + '_' + str(rot_num).zfill(2))
            if self.par['conformer_search'] == 1:
                for count in range(self.species.confs.conf):
                    names.append('conf/' + self.name + '_' + str(count).zfill(zf))
                for count in range(self.species.confs.cyc_conf):
                    for num in range(self.species.confs.cyc_conf_index[count]):
                        names.append('conf/' + self.name + '_r' + str(count).zfill(zf) + '_' + str(num).zfill(zf))
        else:
            names.append(self.name + '_well')
            names.append(self.name + '_well_high')
            if (self.par['high_level'] == 1 and self.species.hir is not None
                    and 'prod' not in self.species.name):
                for count in range(self.species.hir.nrotation):
                    for rot_num in range(self.par['nrotation']):
                        names.append('hir/' + self.name + '_hir_' + str(count) + '_' + str(rot_num).zfill(2))
            if self.par['conformer_search'] == 1 and \
               'prod' not in self.species.name:
                for count in range(self.species.confs.conf):
                    names.append('conf/' + self.name + '_' + str(count).zfill(zf))
                for count in range(self.species.confs.cyc_conf):
                    for num in range(self.species.confs.cyc_conf_index[count]):
                        names.append('conf/' + self.name + '_r' + str(count).zfill(zf) + '_' + str(num).zfill(zf))

        for name in names:
            for ext in extensions:
                # delete file
                file = '.'.join([name, ext])
                try:
                    os.remove(file)
                # except FileNotFoundError:
                except:
                    pass
        return 0


    def _l2_job(self, conf=-1):
        return getattr(self, '_ring_l2_jobs', {}).get(conf, self.log_name(1, conf=conf))

    def _cycloadduct_l2_job(self, geom, conf=-1):
        """Reuse L2 only if it was started from the selected L1 ring."""
        from kinbot.molecular_symmetry import proper_rmsd
        from itertools import count
        ordinary = self.log_name(1, conf=conf)
        if self.restart:
            return ordinary
        db = self.qc.db
        shift = geometry.perturb_geometry(np.zeros_like(geom))
        for index in count():
            job = ordinary if index == 0 else f'{ordinary[:-5]}_ring_{index}_high'
            row = next(db.select(name=job, sort='-id', limit=1), None)
            # A finished optimization can be copied onto the usual well name.
            # Compare the input that produced its current energy and frequencies.
            source = row.data.get('copied_from_job', job) if row is not None else job
            reference = next(db.select(name='stereochemistry/' + source, sort='-id', limit=1), None)
            if reference is None and row is None:
                return job
            if reference is not None and list(reference.symbols) == list(self.species.atom):
                # qc_opt perturbs its starting geometry in the laboratory frame.
                # Removing that shift lets proper rotations preserve a match.
                if proper_rmsd(reference.positions - shift, geom) < 1.e-6:
                    return job

    def log_name(self, high, conf=-1, hir=0, r=None, s=None):
        """
        Provide base file names.
        """
        if hir == 1:
            return f'hir/{self.name}_hir_{str(r)}_{str(s).zfill(2)}'

        if conf >= 0 and high:
            return f'{self.name}_{str(conf).zfill(4)}_high'  # running in the main dir
        if conf >= 0:
            return f'conf/{self.name}_{str(conf).zfill(self.par["zf"])}'

        name = str(self.name)
        if not self.species.wellorts and not self.just_high:
            name += '_well'
        if high:
            name += '_high'

        return(name)


    def _saddle_mode(self, job, fallback=None):
        """Read one complete displacement vector for each atom of the saddle."""
        try:
            mode = np.asarray(self.qc.read_imag_mode(job, self.species.natom), dtype=float)
        except FileNotFoundError as exc:
            if fallback and fallback != job:
                logger.warning('%s has no imaginary mode file. Comparing with the '
                               'original L1 saddle %s instead.', job, fallback)
                return self._saddle_mode(fallback)
            raise ConformerDataError(f'{job} has no imaginary mode file.') from exc
        except (OSError, IndexError, ValueError) as exc:
            raise ConformerDataError(f'{job} has an unreadable imaginary mode.') from exc
        if mode.shape != (self.species.natom, 3) or not np.isfinite(mode).all() or not mode.any():
            raise ConformerDataError(f'{job} has an invalid imaginary mode.')
        return mode

    def compare_structures(self, conf=-1, job=None):
        """
        Function to compare L1 and L2 strctures and decide is high is successful or not.
        If conf is >= 0, then we are testing for conformer number conf in the conf/ directory.
        """

        # creating a species for the L2
        if job is None:
            job = self._l2_job(conf)
        err, new_geom = self.qc.get_qc_geom(job, self.species.natom, wait=self.wait)
        if err or np.shape(new_geom) != (self.species.natom, 3) or not np.isfinite(new_geom).all():
            raise ConformerDataError(f'{job} has no completed geometry.')
        dummy = StationaryPoint('dummy',
                                self.species.charge,
                                self.species.mult,
                                atom=self.species.atom,
                                geom=new_geom)
        from kinbot.hydrogen_bridges import copy_ts_bridges
        copy_ts_bridges(self.species, dummy)
        dummy.bond_mx()
        dummy.calc_chemid()

        # comparing L1 and L2 geometries and imaginary mode if TS
        if self.species.wellorts and job == getattr(self, '_hir_refinement_job', None):
            # Same-level refinement of a constrained HIR point. Retain the
            # geometry/connectivity and frequency checks without another IRC.
            same_geom = same_ts_geometry(self.species, dummy)
        elif self.species.wellorts:  # for TS we need reasonable geometry agreement and normal mode correlation
            if conf < 0 and getattr(self, 'l1_reference_job', None):
                l1_file = self.l1_reference_job
            elif self.par['conformer_search'] == 0:
                l1_file = self.log_name(0)  # name of the original L1 TS file
            elif self.par['multi_conf_tst'] or self.skip_conf_check == 0:
                l1_file = self.log_name(0, conf=conf)
            else:
                l1_file = 'conf/{}_low'.format(self.log_name(0))
            imagmode = self._saddle_mode(l1_file, fallback=self.log_name(0))
            imagmode_high = self._saddle_mode(job)
            # either geom is roughly same with closely matching imaginary modes, or geometry is very close
            # maybe we need to do IRC at the high level as well...
            same_geom = same_ts_geometry(self.species, dummy, imagmode, imagmode_high)
            if self.par['multi_conf_tst'] != 1:  # for now skipping this
                p_coord = copy.deepcopy(self.species.geom)
                q_coord = copy.deepcopy(dummy.geom)
                p_atoms = self.species.atom
                q_atoms = self.species.atom
                p_cent = rmsd.centroid(p_coord)
                q_cent = rmsd.centroid(q_coord)
                p_coord -= p_cent
                q_coord -= q_cent
                rotation_method = rmsd.kabsch_rmsd
                reorder_method = rmsd.reorder_brute
                #q_review = reorder_method(p_atoms, q_atoms, p_coord, q_coord)
                #q_coord = q_coord[q_review]
                #q_atoms = q_atoms[q_review]
                result_rmsd = rotation_method(p_coord, q_coord)
                #if result_rmsd > 0.15:
                #    same_geom = 0
            else:
                result_rmsd = 'not done'
            logger.info(f'\t{self.name} high level rmsd: {result_rmsd}, '\
                        f'same(0.15): {geometry.equal_geom(self.species, dummy, 0.15)}, '\
                        f'corr: {geometry.matrix_corr(imagmode, imagmode_high):.2f}, '\
                        f'same: {same_geom}')
        else:
            same_geom = geometry.equal_geom(self.species, dummy, 0.1)
            same_geom = same_geom and configured_geometry_allowed(self.species, new_geom)

        # An annotated TS conformer must remain in this route's ensemble.
        if self.species.wellorts:
            same_geom = same_geom and configured_geometry_allowed(self.species, new_geom)

        # checking if L2 frequencies are okay
        err, freq = self.qc.get_qc_freq(job, self.species.natom)
        if err or (len(freq) == 0 and self.species.natom > 1) or not np.isfinite(freq).all():
            raise ConformerDataError(f'{job} has no completed frequencies.')
        if self.species.natom == 1:
            freq_ok = 1
        elif len(freq) == 1 and freq[0] == 0:
            freq_ok = 0
        elif self.species.wellorts == 0 and freq[0] > -1. * self.par['imagfreq_threshold']:
            freq_ok = 1
            if freq[0] < 0.:
                logger.warning(f'Negative frequency {freq[0]} cm-1 detected in '
                            f'{self.name}. Flipped to {-freq[0]}.')
                freq[0] *= -1.
        elif self.species.wellorts == 1 and valid_ts_frequencies(freq, self.par['imagfreq_threshold']):
            freq_ok = 1
        else:
            freq_ok = 0

        if same_geom and freq_ok and (self.par['multi_conf_tst'] or conf >= 0):
            rows = list(self.qc.db.select(name=job))
            data = rows[-1].data if rows else {}
            energy = finite_energy(data.get('energy'), job) * constants.EVtoHARTREE
            zpe = finite_energy(data.get('zpe'), job, 'zpe')

        if conf == -1:
            # update properties for base structure
            if same_geom and freq_ok:
                load_calculation_record(self.species, self.qc, job)
                self.selected_job = job
                if self.just_high:
                    self.species.conformer_zeroenergy = [self.species.energy + self.species.zpe]
                if self.par['multi_conf_tst'] == 0:
                    self.shigh = 1
                else:
                    self.shigh = 0.5
            else:
                # geometry diverged to other structure
                if not same_geom:
                    logger.warning('High level optimization converged to different structure for {}, related channels are deleted.'.format(self.name))
                if not freq_ok:
                    logger.warning('Wrong number of imaginary frequencies for {}, related channels are deleted.'.format(self.name))
                self.shigh = -999
        else:
            # update property of conformers
            inx = self.species.conformer_index.index(conf) 
            if same_geom and freq_ok:
                self.species.conformer_geom[inx] = new_geom
                self.species.conformer_energy[inx] = energy
                self.species.conformer_freq[inx] = freq
                self.species.conformer_zeroenergy[inx] = energy + zpe
                update_member(self.species, conf, source_job=job,
                    hessian_data=hessian_record(self.qc, job,
                        self.species.conformer_geom[inx], self.species.atom))
            else:
                update_member(self.species, conf, accepted=False,
                              source_job=job)
                self.species.conformer_index[inx] = -999
                logger.warning(f'High level optimization failed for {self.log_name(1, conf=conf)}')

        return
