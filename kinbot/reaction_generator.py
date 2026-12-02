from kinbot.species_routing import (routing_key, routing_name, same_species,
                                   matches_name,
                                   register_optimized_product, prepare_initial_product)
import os
import shutil
import time
import logging
import copy
import itertools

import numpy as np

from kinbot import constants
#from kinbot import filecopying
from kinbot import pes
from kinbot import postprocess
from kinbot import reac_family
from kinbot import cheminfo
from kinbot.irc import IRC
from kinbot.optimize import Optimize
from kinbot.reac_General import GeneralReac
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import (canonical_identity, require_supported_identity,
                                   UnsupportedStereochemistry)
from kinbot.reaction_path import prepare_stereopath, endpoint_snapshot, is_barrierless
from kinbot.product_states import InvalidDissociation, participating_fragment_states, spin_allowed
from kinbot.stereo_routing import require_same_configuration, StereoRoutingError
from kinbot.profiled_qc import MissingL1Result
from kinbot.molpro import Molpro
from ase.db import connect
from ase import Atoms
from kinbot.utils import reorder_coord


logger = logging.getLogger('KinBot')

class ReactionGenerator:
    '''
    This class generates the reactions using the qc codes
    It builds an initial guess for the ts, runs that ts towards a saddle point
    and does IRC calculations
    '''

    def __init__(self, species, par, qc, input_file):
        self.species = species
        self.par = par
        self.inp = input_file
        self.qc = qc


    def _check_unimolecular_complex(self, reaction, separated_energy):
        """A recovered IRC structure can identify fragments without a usable binding energy."""
        product = reaction.irc_prod
        err, energy = self.qc.get_qc_energy(product.name)
        zpe_err, zpe = self.qc.get_qc_zpe(product.name)
        if err or zpe_err:
            logger.warning('%s: no completed product energy. Keeping the separated '
                           'products without a vdW well.', product.name)
            reaction.do_vdW = False
            return
        err, geom = self.qc.get_qc_geom(product.name, product.natom)
        if err:
            logger.warning('%s: no completed product geometry for the vdW well.', product.name)
            reaction.do_vdW = False
            return
        product.energy, product.geom, product.zpe = energy, geom, zpe
        _, product.freq = self.qc.get_qc_freq(product.name, product.natom)
        reaction.vdW_depth = (separated_energy - (energy + product.zpe)) * constants.AUtoKCAL
        reaction.do_vdW = reaction.vdW_depth > self.par['vdW_detection']
        logger.info('%s: vdW well depth %.2f kcal/mol. Well retained: %s.',
                    product.name, reaction.vdW_depth, reaction.do_vdW)

    def _record_bimol_status(self, reaction, **updates):
        """Save calculation progress only for promoted bimolecular candidates."""
        if self.par['bimol'] and hasattr(reaction, 'search_parent'):
            from kinbot.bimol import update_bimol_status
            update_bimol_status(reaction, **updates)

    def _log_bimol_ts_failure(self, reaction):
        """Report the worker's reason, including on a completed-run restart."""
        rows = list(self.qc.db.select(name=reaction.instance_name))
        data = rows[-1].data if rows else {}
        logger.info('\tReaction search failed for %s: %s', reaction.instance_name,
                    data.get('error') or 'TS calculation failed; no reason was saved. Check the worker output.')
        frequencies = data.get('frequencies')
        if frequencies is not None and len(frequencies):
            logger.info('\tChecked frequencies for %s (cm-1): %s',
                        reaction.instance_name,
                        ', '.join(f'{float(value):.3f}' for value in frequencies))

    def _record_bimol_product_failure(self, reaction, job):
        """Record the product failure without invalidating its completed IRC."""
        if not self.par['bimol']:
            return
        rows = list(self.qc.db.select(name=job))
        data = rows[-1].data if rows else {}
        error = data.get('error') or 'Product optimization failed; check the worker output.'
        spectrum = data.get('frequencies')
        values = [] if spectrum is None else [float(value) for value in spectrum]
        logger.info('%s: %s Frequencies (cm-1): %s', job, error, values)
        self._record_bimol_status(reaction, final_status='product_optimization_failed',
            error=error, failed_product_job=job, failed_product_frequencies=values)

    def _advance_irc(self, index, reaction, barrier):
        """Advance an IRC and assign its endpoints when both jobs finish."""
        if (self.par['bimol']
                and getattr(reaction, 'final_irc_processed', False)):
            self._finish_bimol_hir(index, reaction)
            return
        reaction.irc = IRC(reaction, self.par)
        irc_status = reaction.irc.check_irc()
        failed_irc = ('missing' in irc_status or (self.par['bimol'] and 'error' in irc_status))
        if 0 in irc_status and not failed_irc:
            level = reaction.irc.qc.theory_level.upper() if self.par['bimol'] else 'L1'
            quantity = ('TS energy relative to the input reactants'
                        if self.par['bimol'] and not getattr(reaction, 'initial_reactant_connected', True)
                        else 'Rxn barrier')
            logger.info('\t%s is (%.2f kcal/mol) at %s for %s',
                        quantity, barrier, level, reaction.instance_name)
            logger.info('\tStarting IRC calculations for %s',
                        reaction.instance_name)
            reaction.irc.do_irc_calculations(irc_status)
            return
        if 'running' in irc_status:
            return
        quantity = ('TS energy relative to the input reactants'
                    if self.par['bimol'] and not getattr(reaction, 'initial_reactant_connected', True)
                    else 'Rxn barrier')
        logger.info('\t%s is %.2f kcal/mol for %s', quantity, barrier, reaction.instance_name)
        # A previous product geometry must not rescue an interrupted IRC.
        result = 0 if failed_irc else reaction.irc.irc2stationary_pt()
        if result == 0:
            if failed_irc:
                logger.warning('%s: IRC or product optimization failed '
                               '(forward %s, reverse %s).', reaction.instance_name, *irc_status)
            elif self.par['bimol']:
                logger.info('\tIRC did not identify two distinct endpoints for %s',
                            reaction.instance_name)
            else:
                logger.info('\tNo expected product found for %s', reaction.instance_name)
            self.species.reac_ts_done[index] = -999
            if self.par['bimol']:
                from kinbot.bimol import update_bimol_status
                update_bimol_status(
                    reaction, final_irc_valid=False,
                    final_status='final_irc_failed')
            return
        if self.par['bimol']:
            reaction.initial_reactant_connected = result.initial_reactant_connected
            reaction.irc_reactant = result.reactant
            reaction.irc_reactant_direction = result.reactant_direction
            reaction.irc_prod = result.product
            reaction.irc_prod_direction = result.product_direction
            reaction.product_matches_expected = (
                result.product_matches_expected)
            from kinbot.bimol import (update_bimol_status,
                                      update_ts_topology_from_irc)
            update_ts_topology_from_irc(reaction)
            if (self.par['rotor_scan'] and not self.par['multi_conf_tst']
                    and hasattr(reaction, 'prepare_hir_rotors')):
                reaction.prepare_hir_rotors()
            from kinbot import symmetry
            from kinbot.stereochemistry import (assign_optical_metadata,
                                                 conformer_symmetry)
            symmetry.calculate_symmetry(reaction.ts)
            symmetry_data = assign_optical_metadata(reaction.ts)
            reaction.ts.conformer_symmetry = conformer_symmetry(reaction.ts)
            update_bimol_status(
                reaction, final_irc_valid=True,
                initial_reactant_connected=reaction.initial_reactant_connected,
                product_matches_expected=result.product_matches_expected,
                actual_bond_changes=reaction.actual_bond_changes,
                symmetry=symmetry_data,
                conformer_symmetry=reaction.ts.conformer_symmetry,
                final_status='final_irc_valid')
            reaction.final_irc_processed = True
            reaction.final_irc_geometry = np.asarray(reaction.ts.geom).copy()
            self._finish_bimol_hir(index, reaction)
            return
        else:
            reaction.irc_prod = result
        self.species.reac_ts_done[index] = 2

    def _advance_bimol_ts_selection(self, index, reaction):
        """Select a final TS and load all properties from its one source job."""
        from kinbot.bimol import (build_bimolecular_ts, check_l1_ts_refinement,
                                  load_selected_species_properties,
                                  update_bimol_status)

        if reaction.ts_opt is None:
            try:
                build_bimolecular_ts(reaction, self.qc)
            except ValueError as exc:
                logger.warning('%s', exc)
                self.species.reac_ts_done[index] = -999
                update_bimol_status(
                    reaction, l1_valid=False,
                    final_status='ts_property_error', error=str(exc))
                return
            if hasattr(reaction, 'search_candidate'):
                try:
                    check_l1_ts_refinement(reaction, self.par)
                except ValueError as exc:
                    logger.warning('%s', exc)
                    self.species.reac_ts_done[index] = -999
                    update_bimol_status(
                        reaction, l1_valid=False,
                        final_status='l1_refinement_rejected', error=str(exc))
                    return
            reaction.ts_opt = Optimize(
                reaction.ts, self.par, self.qc, defer_hir=True)
            reaction.ts_opt.defer_cleanup = True
        reaction.ts_opt.do_optimization()
        if reaction.ts_opt.shigh == -999:
            logger.warning('Final TS optimization failed for %s',
                           reaction.instance_name)
            self.species.reac_ts_done[index] = -999
            update_bimol_status(
                reaction, l1_valid=False,
                final_status='ts_conformer_failed')
            return
        if reaction.ts_opt.shir != 1:
            return
        try:
            source = load_selected_species_properties(
                reaction.ts_opt, self.qc)
        except ValueError as exc:
            logger.warning('%s', exc)
            self.species.reac_ts_done[index] = -999
            update_bimol_status(
                reaction, l1_valid=False,
                final_status='ts_property_error', error=str(exc))
            return
        reaction.ts_source_job = source
        self.species.reac_ts_done[index] = 6
        update_bimol_status(
            reaction, l1_valid=True, selected_ts_job=source,
            final_status='selected_ts_ready')

    def _advance_bimol_hir(self, reaction):
        """Resume ordinary optimization/HIR after IRC establishes TS bonds."""
        if (not self.par['rotor_scan'] or self.par['multi_conf_tst']):
            return True
        from kinbot.calculation import selected_calculation_job
        optimization = reaction.ts_opt
        if optimization.defer_hir:
            optimization.defer_hir = False
            optimization.shir = -1
        optimization.do_optimization()
        if optimization.shigh == -999:
            return True  # The caller rejects this TS and can try another pose.
        if optimization.shir != 1:
            self._record_bimol_status(reaction, final_status='final_hir_running')
            return False
        reaction.ts_source_job = selected_calculation_job(optimization)
        harmonic = bool(getattr(optimization, '_projection_failure', None)
                        or getattr(getattr(reaction.ts, 'hir', None),
                                   'projection_failure', None))
        self._record_bimol_status(
            reaction, final_hir_rotor=getattr(reaction, 'hir_rotor', None),
            selected_ts_job=reaction.ts_source_job,
            final_status=('final_hir_harmonic' if harmonic else 'final_hir_valid'))
        return True

    def _finish_bimol_hir(self, index, reaction):
        """Export only after IRC has checked the geometry accepted by HIR."""
        if not self._advance_bimol_hir(reaction):
            return
        if reaction.ts_opt.shigh == -999:
            self.species.reac_ts_done[index] = -999
            reaction.final_irc_processed = False
            self._record_bimol_status(reaction, final_irc_valid=False,
                                     final_status='ts_hir_refinement_failed')
            return
        if not np.allclose(reaction.ts.geom, reaction.final_irc_geometry,
                           rtol=0., atol=1.e-6):
            from kinbot.bimol import final_irc_job_name
            reaction.final_irc_name = final_irc_job_name(reaction)
            reaction.final_irc_processed = False
            reaction.final_irc_attempted = True
            logger.info('Checking IRC again for %s after HIR refinement.',
                        reaction.instance_name)
            self._record_bimol_status(reaction, final_irc_valid=False,
                selected_ts_job=reaction.ts_source_job,
                final_status='awaiting_refined_ts_irc')
            return
        self.species.reac_ts_done[index] = 2

    def _classify_bimol_complexes(self, reaction):
        """Prepare RC/PC records at the same level as final fragments."""
        if getattr(reaction, 'vdw_classified', False):
            return
        from kinbot.bimol import has_complete_irc_endpoint

        def endpoint_optimization(endpoint):
            parameters = self.par
            level = 'l2' if self.par['high_level'] else 'l1'
            if has_complete_irc_endpoint(self.qc, endpoint.name, level):
                # The final IRC already optimized this endpoint at the final level.
                # Use the ordinary completed-result path instead of doing
                # the same optimization and frequencies a second time.
                parameters = dict(self.par, high_level=0)
            elif not self.par['high_level']:
                logger.warning(
                    '%s: omitting the complex because the L1 endpoint lacks '
                    'a converged optimization with energy, ZPE and frequencies.',
                    endpoint.name)
                return None
            optimization = Optimize(endpoint, parameters, self.qc, just_high=True)
            optimization.do_optimization()
            return optimization

        reaction.do_vdW = (len(reaction.prod_opt) == 2
                           and 'hom_sci' not in reaction.instance_name)
        reaction.do_reac_vdW = (getattr(reaction, 'initial_reactant_connected', True)
                                or len(reaction.reactant_opt) == 2)
        if reaction.do_vdW:
            reaction.irc_prod_opt = endpoint_optimization(reaction.irc_prod)
            reaction.do_vdW = reaction.irc_prod_opt is not None
        if reaction.do_reac_vdW:
            reaction.irc_reactant_opt = endpoint_optimization(reaction.irc_reactant)
            reaction.do_reac_vdW = reaction.irc_reactant_opt is not None
        reaction.vdw_classified = True

    def _advance_observed_reactants(self, index, reaction):
        """Prepare the actual left IRC endpoint when it is another chemical well."""
        if getattr(reaction, 'initial_reactant_connected', True):
            return True
        from kinbot.bimol import has_complete_irc_endpoint, load_selected_species_properties
        from kinbot.bimol_products import ProductSpinSelection, check_product_spins, spin_copy
        from kinbot.calculation import load_calculation_record
        from kinbot.species_routing import reusable_cached_product
        try:
            others = [opt for other in self.species.reac_obj
                      for attr in ('prod_opt', 'reactant_opt')
                      for opt in getattr(other, attr, [])]
            if not hasattr(reaction, 'reactant_spin_search'):
                reaction.reactant_spin_search = ProductSpinSelection(reaction.irc_reactant)
                reaction.reactant_opt = []
            selection = reaction.reactant_spin_search
            if selection.needed:
                if not selection.advance(self.qc, self.par, others):
                    return False
                reaction.reactant_opt = selection.selected_optimizations()
                self._record_bimol_status(reaction, reactant_spin_selection=selection.evidence)
                return True
            if not hasattr(reaction, 'observed_reactants'):
                reaction.observed_reactants, _ = endpoint_snapshot(
                    reaction.irc_reactant).start_multi_molecular()
            for position, reference in enumerate(reaction.observed_reactants):
                if position >= len(reaction.reactant_opt):
                    point = spin_copy(reference, reference.mult)
                    reusable = next((opt for opt in others if same_species(point, opt.species)), None)
                    endpoint_job = reaction.irc_reactant.name
                    level = 'l2' if self.par['high_level'] else 'l1'
                    complete = (len(reaction.observed_reactants) == 1
                                and has_complete_irc_endpoint(self.qc, endpoint_job, level))
                    if reusable is not None:
                        reaction.reactant_opt.append(reusable)
                    elif complete:
                        point.name = endpoint_job
                        load_calculation_record(point, self.qc, endpoint_job)
                        parameters = dict(self.par, high_level=0)
                        reaction.reactant_opt.append(Optimize(point, parameters, self.qc, just_high=True))
                    else:
                        point = reusable_cached_product(self.qc, point)
                        self.qc.qc_opt(point, point.geom)
                        job = routing_name(point) + '_well'
                        status = self.qc.check_qc(job)
                        if status == 'error':
                            raise ValueError(f'{job}: observed reactant fragment optimization failed.')
                        if status != 'normal':
                            return False
                        load_calculation_record(point, self.qc, job)
                        reaction.reactant_opt.append(Optimize(point, self.par, self.qc))
                optimization = reaction.reactant_opt[position]
                if (optimization.shigh != 1 or optimization.shir != 1) and optimization.shigh != -999:
                    optimization.do_optimization()
                if optimization.shigh == -999:
                    raise ValueError(f'{reference.name}: observed reactant refinement failed.')
                if optimization.shigh != 1 or optimization.shir != 1:
                    return False
                load_selected_species_properties(optimization, self.qc)
                ProductSpinSelection._check_product(reference, optimization.species)
            check_product_spins([opt.species for opt in reaction.reactant_opt], reaction.irc_reactant)
            return True
        except (ValueError, StereoRoutingError) as error:
            logger.warning('%s: observed reactant could not be prepared: %s', reaction.instance_name, error)
            self.species.reac_ts_done[index] = -999
            self._record_bimol_status(reaction, final_status='observed_reactant_failed', error=str(error))
            return False

    def _advance_product_spins(self, index, reaction):
        """Resolve ambiguous fragment spins before assigning product jobs."""
        from kinbot.bimol_products import ProductSpinSelection
        try:
            if not hasattr(reaction, 'product_spin_search'):
                reaction.product_spin_search = ProductSpinSelection(reaction.irc_prod)
            selection = reaction.product_spin_search
            if not selection.needed:
                return False
            others = []
            for other in self.species.reac_obj:
                for attr in ('prod_opt', 'reactant_opt'):
                    others.extend(getattr(other, attr, []))
                search = getattr(other, 'product_spin_search', None)
                if search is not None:
                    others.extend(getattr(search, 'optimizations', {}).values())
            if not selection.advance(self.qc, self.par, others):
                return True
            reaction.irc_product_reference = endpoint_snapshot(reaction.irc_prod)
            reaction.prod_opt = selection.selected_optimizations()
            reaction.products = [opt.species for opt in reaction.prod_opt]
            reaction.irc_fragments = [copy.copy(point) for point in reaction.products]
            reaction.product_spin_selection = selection.evidence
            reaction.prod_done = 1
            self._record_bimol_status(reaction, product_spin_selection=selection.evidence)
            # The selected Optimize objects already contain the final properties;
            # stage 4 can finish complex classification without repeating them.
            self.species.reac_ts_done[index] = 4
        except (ValueError, StereoRoutingError) as error:
            logger.warning('%s: product spin assignment unresolved: %s',
                           reaction.instance_name, error)
            self.species.reac_ts_done[index] = -999
            self._record_bimol_status(reaction, final_status='product_spin_unresolved',
                                     error=str(error))
        return True

    def _finalize_bimol_complexes(self, reaction):
        """Classify complexes using finalized, same-level property records."""
        if getattr(reaction, 'vdw_finalized', False):
            return
        if reaction.do_vdW:
            product_energy = sum(
                optimization.species.energy + optimization.species.zpe
                for optimization in reaction.prod_opt)
            complex_species = reaction.irc_prod_opt.species
            reaction.vdW_depth = (
                product_energy - complex_species.energy
                - complex_species.zpe) * constants.AUtoKCAL
            reaction.do_vdW = (
                reaction.vdW_depth > self.par['vdW_detection'])
            logger.info('\tProduct complex depth for %s: %.2f kcal/mol.',
                        reaction.instance_name, reaction.vdW_depth)
        if reaction.do_reac_vdW:
            fragments = ([opt.species for opt in reaction.reactant_opt]
                         if not getattr(reaction, 'initial_reactant_connected', True)
                         else [self.species.fragA, self.species.fragB])
            reactant_energy = sum(fragment.energy + fragment.zpe for fragment in fragments)
            complex_species = reaction.irc_reactant_opt.species
            reaction.reac_vdW_depth = (
                reactant_energy - complex_species.energy
                - complex_species.zpe) * constants.AUtoKCAL
            reaction.do_reac_vdW = (
                reaction.reac_vdW_depth > self.par['vdW_detection'])
            logger.info('\tReactant complex depth for %s: %.2f kcal/mol.',
                        reaction.instance_name, reaction.reac_vdW_depth)
        reaction.vdw_finalized = True

    def generate(self):
        '''
        Creates the input for each reaction, runs them, and tests for success.
        If successful, it creates the barrier and product objects.
        It also then does the conformational search, and finally, the hindered rotor scans.
        To make the code the most efficient, all of these happen in parallel, in a sense that
        the jobs are not waiting for each other. E.g., one reaction can still be in the stage
        of TS search, while the other can be already at the hindered rotor scan. This way,
        all cores are occupied efficiently.

        The switching between the various stages are done via the reac_ts_done variable.
        0: initiate the TS search
        1: check barrier height and errors in TS
        2: submit product optimization
        3: submit the frequency calculation
        4: do the optimization of the ts and the products
        5: follow up on the optimizations
        6: bimolecular final TS selected and waiting for global clustering
        7: bimolecular final IRC
        8: geometrically unique fallback retained until final IRC succeeds

        If at any times the calculation fails, reac_ts_done is set to -999.
        If all steps are successful, reac_ts_done is set to -1.
        '''
        if self.par['bimol']:
            from kinbot.bimol import prepare_bimolecular_reactions
            prepare_bimolecular_reactions(self.species, self.par, self.qc)

        deleted = []
        if len(self.species.reac_inst) > 0:
            alldone = 1
        else:
            alldone = 0

        for ro in self.species.reac_obj:
            ro.prod_done = 0
            ro.valid_prod = []

        frag_unique = []

        while alldone:
            for index, instance in enumerate(self.species.reac_inst):
                obj = self.species.reac_obj[index]
                try:
                    if matches_name(obj.instance_name, self.par['skip_reactions']) \
                            and self.species.reac_ts_done[index] != -999:
                        logger.info(f'\tRemoving reaction {obj.instance_name}.')
                        self.species.reac_ts_done[index] = -999
                    # START REACTION SEARCH
                    if self.species.reac_ts_done[index] == 0 and self.species.reac_step[index] == 0:
                        # verify after restart if search has failed in previous kinbot run
                        status = self.qc.check_qc(obj.instance_name)
                        if status == 'error':
                            if self.par['bimol']:
                                self._log_bimol_ts_failure(obj)
                            else:
                                logger.info('\tRxn search failed for {} - had error status on previous round.'
                                             .format(obj.instance_name))
                            self.species.reac_ts_done[index] = -999
                    if is_barrierless(self.species.reac_type[index]) and self.species.reac_ts_done[index] == 0:
                        obj.irc_prod = obj.get_barrierless_product()
                        self.species.reac_ts_done[index] = 2

                    if self.species.reac_ts_done[index] == 0:  # ts search is ongoing
                        if obj.scan == 0:  # don't do a scan of a bond
                            if self.species.reac_step[index] == obj.max_step + 1:
                                status, freq = self.qc.get_qc_freq(obj.instance_name, self.species.natom)
                                if status == 0 and (np.count_nonzero(np.array(freq) < 0) >= 3  # Three or more imag frequencies
                                                    or np.count_nonzero(np.array(freq) < -1 * self.par['imagfreq_threshold']) >= 2  # More than one imaginary frequency beyond the threshold
                                                    or np.count_nonzero(np.array(freq) < 0) == 0):  # No imaginary frequencies
                                    logger.info(f'\tReaction search failed for {obj.instance_name}: '
                                                'Wrong number of imaginary frequencies.')
                                    self.species.reac_ts_done[index] = -999
                                elif status == 0:
                                    self.species.reac_ts_done[index] = 1
                                elif status == -1:
                                    logger.info(f'\tReaction search failed for {obj.instance_name}.')
                                    self.species.reac_ts_done[index] = -999
                            else:
                                self.species.reac_step[index] = reac_family.carry_out_reaction(
                                                                obj, self.species.reac_step[index], self.par['qc_command'],
                                                                bimol=self.par['bimol'])
                                if self.species.reac_step[index] == -1:
                                    self.species.reac_ts_done[index] = -999
                                    if self.par['bimol']:
                                        self._log_bimol_ts_failure(obj)
                                    else:
                                        logger.info(f'\tReaction search failed for {obj.instance_name}: '
                                                    'No usable structure.')

                        elif obj.scan == 1:  # do a bond scan

                            if (self.species.reac_step[index] == self.par['scan_step'] + 1):
                                status, freq = self.qc.get_qc_freq(obj.instance_name, self.species.natom)
                                if status == 0 and (np.count_nonzero(np.array(freq) < 0) >= 3  # More than two imag frequencies
                                                    or np.count_nonzero(np.array(freq) < -1 * self.par['imagfreq_threshold']) >= 2  # More than one imaginary frequency beyond the threshold
                                                    or np.count_nonzero(np.array(freq) < 0) == 0):  # No imaginary frequencies
                                    logger.info(f'\tReaction search failed for {obj.instance_name}: '
                                                'wrong number of imaginary frequencies.')
                                    self.species.reac_ts_done[index] = -999
                                elif status == 0:
                                    self.species.reac_ts_done[index] = 1
                                elif status == -1:
                                    logger.info(f'\tRxn search using scan failed for {obj.instance_name} '
                                                'in TS optimization stage.')
                                    self.species.reac_ts_done[index] = -999
                            else:
                                # First point of the scan
                                if self.species.reac_step[index] == 0:
                                    command = self.par['qc_command']
                                    self.species.reac_step[index] = reac_family.carry_out_reaction(
                                                                    obj, self.species.reac_step[index], command,
                                                                    bimol=self.par['bimol'])
                                    if self.species.reac_step[index] == -1:
                                        self.species.reac_ts_done[index] = -999
                                        logger.info('\tRxn search failed for {} because of 0 0 0 geometry.'
                                                     .format(obj.instance_name))
                                # Middle points of the scan
                                if (self.species.reac_step[index] < self.par['scan_step'] and obj.family_name):
                                    backend = self.qc.for_job(obj.instance_name)
                                    status = backend.check_qc(obj.instance_name, ts_step=True)
                                    if status in ('error', 'missing'):
                                        logger.info('\tRxn search using scan failed for {} in step {}'
                                                     .format(obj.instance_name, self.species.reac_step[index]))
                                        self.species.reac_ts_done[index] = -999
                                    elif status == 'normal':
                                        err, energy = self.qc.get_qc_energy(obj.instance_name)
                                        if err < 0:
                                            logger.warning('%s: scan step %d has no energy.',
                                                           obj.instance_name, self.species.reac_step[index])
                                            self.species.reac_ts_done[index] = -999
                                        elif err == 0:
                                            self.species.reac_scan_energy[index].append(energy)
                                            logger.debug(f'Scan energy for {obj.instance_name} in step {self.species.reac_step[index]}:')
                                            logger.debug(f'{self.species.reac_scan_energy[index][-1]} Hartree.')
                                            # need at least 3 points for a maximum
                                            if len(self.species.reac_scan_energy[index]) >= 3:
                                                ediff = np.diff(self.species.reac_scan_energy[index])
                                                if ediff[-1] < 0 and ediff[-2] > 0:  # max
                                                    logger.info(f'\tMaximum found for {obj.instance_name}.')
                                                    e_in_kcal = [constants.AUtoKCAL * (self.species.reac_scan_energy[index][ii] -
                                                                   self.species.reac_scan_energy[index][0])
                                                                   for ii in range(len(self.species.reac_scan_energy[index]))]
                                                    e_in_kcal = np.round(e_in_kcal, 2)
                                                    logger.info(f'\tEnergies: {e_in_kcal}')
                                                    logger.debug(f'Derivatives: {ediff}')
                                                    self.species.reac_step[index] = self.par['scan_step']  # ending the scan
                                                if len(ediff) >= 3:
                                                    if any([edf == 0 for edf in ediff[-2:]]):
                                                        logger.warning(f'Calculation failed in the bond scan of {obj.instance_name}.')
                                                        self.species.reac_ts_done[index] = -999
                                                        continue
                                                    if 10. * (ediff[-3] / ediff[-2]) < (ediff[-2] / ediff[-1]):  # sudden change in slope
                                                        logger.info(f'\tSudden change in slope for {obj.instance_name}.')
                                                        logger.info(f'\tRelative energies (kcal/mol): {self.species.reac_scan_energy[index]}')
                                                        logger.debug(f'Derivatives: {ediff}')
                                                        self.species.reac_step[index] = self.par['scan_step']  # ending the scan

                                            # scan continues, and if reached scan_step, then goes for full optimization
                                            self.species.reac_step[index] = reac_family.carry_out_reaction(
                                                                            obj, self.species.reac_step[index], command,
                                                                            bimol=self.par['bimol'])
                                            if self.species.reac_step[index] == -1:
                                                self.species.reac_ts_done[index] = -999
                                                logger.info('\tRxn search failed for {} because of 0 0 0 geometry.'
                                                             .format(obj.instance_name))
                                else:  # the last step was reached, and no max or inflection was found
                                    status = self.qc.check_qc(obj.instance_name)
                                    if status == 'running':
                                        continue
                                    logger.info('\tRxn search using scan failed for {}, no saddle guess found.'
                                                .format(obj.instance_name))
                                    db = connect('{}/kinbot.db'.format(os.getcwd()))
                                    # error line, H atom is just placeholder
                                    db.write(Atoms('H'), name=obj.instance_name, data={'status': 'error'})
                                    # this is copied here so that a non-AM1 file is in place
                                    if self.qc.qc == 'fc':
                                        shutil.copy(f'{os.getcwd()}/{routing_name(self.species)}_well_sella.log', f'{os.getcwd()}/{obj.instance_name}_sella.log')
                                    else:
                                        try:
                                            shutil.copy(f'{os.getcwd()}/{routing_name(self.species)}_well.log', f'{os.getcwd()}/{obj.instance_name}.log')
                                        except:  # if sella was used
                                            shutil.copy(f'{os.getcwd()}/{routing_name(self.species)}_well_sella.log', f'{os.getcwd()}/{obj.instance_name}_sella.log')
                                    self.species.reac_ts_done[index] = -999

                    elif self.species.reac_ts_done[index] == 1:
                        status = self.qc.check_qc(obj.instance_name)
                        if status == 'running':
                            continue
                        elif status == 'error':
                            logger.info('\tRxn search failed (QC calculation error) for {}'
                                         .format(obj.instance_name))
                            self.species.reac_ts_done[index] = -999
                        else:
                            if self.par['bimol']:
                                self._advance_bimol_ts_selection(index, obj)
                                continue
                            # check the barrier height:
                            ts_status, ts_energy = self.qc.get_qc_energy(obj.instance_name)
                            ts_zpe_status, ts_zpe = self.qc.get_qc_zpe(obj.instance_name)
                            if self.species.reac_type[index] in constants.mp2_list \
                                    and self.qc.qc != 'fc':
                                ending = 'well_mp2'
                                thresh = self.par['barrier_threshold']  # need to fix for mp2 specific
                            else:
                                ending = 'well'
                                thresh = self.par['barrier_threshold']
                            well = f'{routing_name(self.species)}_{ending}'
                            sp_status, sp_energy = self.qc.get_qc_energy(well)
                            sp_zpe_status, sp_zpe = self.qc.get_qc_zpe(well)
                            results = (ts_status, ts_zpe_status, sp_status, sp_zpe_status)
                            if -1 in results:
                                logger.warning('%s: cannot compute the L1 barrier relative to %s. '
                                               'Skipping this reaction.', obj.instance_name, well)
                                self.species.reac_ts_done[index] = -999
                                continue
                            if 1 in results:
                                continue
                            barrier = (ts_energy + ts_zpe - sp_energy - sp_zpe) * constants.AUtoKCAL
                            if barrier > thresh:
                                logger.info('\tRxn barrier too high ({0:.2f} kcal/mol) at L1 for {1}'
                                             .format(barrier, obj.instance_name))
                                self.species.reac_ts_done[index] = -999
                                self._record_bimol_status(
                                    obj, l1_valid=False, l1_barrier=barrier,
                                    final_status='l1_barrier_rejected')
                            else:
                                obj.l1_barrier = barrier
                                self._advance_irc(index, obj, barrier)

                    elif self.species.reac_ts_done[index] == 7:
                        selected_barrier = (
                            obj.ts.energy + obj.ts.zpe
                            - sum(fragment.energy + fragment.zpe for fragment in (
                                self.species.fragA, self.species.fragB))) \
                            * constants.AUtoKCAL
                        obj.l1_barrier = selected_barrier
                        self._advance_irc(index, obj, selected_barrier)

                    elif self.species.reac_ts_done[index] == 2:
                        if self.par['bimol'] and not self._advance_observed_reactants(index, obj):
                            continue
                        if self.par['bimol'] and self._advance_product_spins(index, obj):
                            continue
                        # obj.valid_prod: list marking fragments for deletion (if breaks apart or changes)
                        # frag_unique: list of unique fragments across all reactions for this well
                        # obj.products: list of products for given reaction, which includes changes and further dissociation
                        if obj.prod_done == 0:  # not started optimization yet
                            # A one-fragment endpoint is reused as the product
                            # object; its later reset_order() must not reorder the
                            # graph used to annotate the original TS coordinates.
                            obj.irc_product_reference = endpoint_snapshot(obj.irc_prod)
                            # identify bimolecular products and wells from IRC - do it once
                            if self.species.reac_type[index] == 'h2_elim_barrierless':
                                # H2 loss must carry the parent spin as
                                # well as its charge; ordinary parity defaults
                                # alone would let a triplet produce two singlets.
                                obj.products = participating_fragment_states(obj.irc_prod)
                            else:
                                obj.products, _ = obj.irc_prod.start_multi_molecular(vary_charge=True)
                            self._debug_fraglist_freqs(f"{obj.instance_name}:after_start_multi_molecular", obj.products)
                            origin = ('declared bond changes' if is_barrierless(
                                self.species.reac_type[index]) else 'the end of IRC')
                            if self.species.charge == 0:
                                logger.info(f'\tBased on {origin}, reaction {obj.instance_name} leads to products '
                                            f'{[fr.chemid for fr in obj.products]} {["".join(fr.atom) for fr in obj.products]}')
                            else:
                                logger.info(f'\tBased on {origin}, reaction {obj.instance_name} leads to products '
                                            f'{[fr.chemid for fr in obj.products]} {["".join(fr.atom) for fr in obj.products]} '
                                            '(including all possible charge distributions)')

                            for product in obj.products:
                                require_supported_identity(product)
                            self.equate_identical(obj.products)
                            self._debug_fraglist_freqs(f"{obj.instance_name}:after_start_multi_molecular", obj.products)
                            obj.valid_prod = len(obj.products) * [True]

                            # make the geom of products in frag_unique the one from the multi_molecular (not optimized)
                            self.equate_unique(obj.products, frag_unique)
                            obj.products = self.initial_product_copies(obj.products)
                            obj.products = [prepare_initial_product(self.qc, product)
                                            for product in obj.products]
                            self._debug_fraglist_freqs(f"{obj.instance_name}:after_start_multi_molecular", obj.products)
                            obj.prod_done = 1

                        product_cache_failed = False
                        for frag in obj.products:
                            try:
                                self.qc.qc_opt(frag, frag.geom, initial_product=not
                                    getattr(frag, '_initial_product_complete', False))
                            except StereoRoutingError as error:
                                logger.warning('%s: product calculation cannot be reused: %s. '
                                               'Omitting this channel; saved calculations retained.',
                                               obj.instance_name, error)
                                self.species.reac_ts_done[index] = -999
                                self._record_bimol_status(obj,
                                    final_status='product_reuse_failed', error=str(error))
                                product_cache_failed = True
                                break
                            suffix = '_well' if getattr(frag, '_initial_product_complete', False) else '_product'
                            e, _ = self.qc.get_qc_geom(routing_name(frag) + suffix, frag.natom) # check if finished without updating geom
                            if e == 1:  # it's running
                                continue

                        if product_cache_failed:
                            continue

                        # initial fragment calculations finished, reading results...
                        hom_sci_energy = 0
                        products_orig = [self.initial_product_copies([product])[0]
                                         for product in obj.products]
                        ndone = 0
                        for fragii, frag in enumerate(products_orig):
                            if same_species(frag, self.species):
                                logger.info(f'Product in {obj.instance_name} is identical to the reactant. Reaction deleted.')
                                self.species.reac_ts_done[index] = -999
                                break
                            # do not look at already invalid fragments again
                            elif not obj.valid_prod[fragii]:
                                ndone += 1
                                continue
                            initial_product = not getattr(frag, '_initial_product_complete', False)
                            source_job = routing_name(frag) + ('_product' if initial_product else '_well')
                            requested_fragment = copy.copy(frag)
                            # OpenBabel handles cannot be deep-copied; only freeze
                            # the arrays that define the requested configuration.
                            for field in ('atom', 'geom', 'bond', 'bond01', 'bonds', 'rads'):
                                if hasattr(frag, field):
                                    setattr(requested_fragment, field, copy.deepcopy(getattr(frag, field)))
                            e, frag.geom, frag.atom = self.qc.get_qc_geom(
                                source_job,
                                frag.natom,
                                reorder=True)
                            if e < 0 and self.par['bimol'] and initial_product:
                                from kinbot.bimol_scission import recover_addition_minimum
                                recovered = recover_addition_minimum(
                                    self.species, obj, requested_fragment, self.par, self.qc)
                                if recovered is not None:
                                    obj.products[fragii], accepted_job = recovered
                                    self._record_bimol_status(obj, failed_product_job=source_job,
                                        recovered_product_job=accepted_job)
                                    logger.info('%s: %s failed; reusing L1 minimum %s.',
                                                obj.instance_name, source_job, accepted_job)
                                    continue
                            if e < 0:
                                logger.info(f'\tProduct optimization failed for {obj.instance_name}, product {frag.chemid}')
                                if self.species.reac_type[index] == 'h2_elim_barrierless':
                                    formula = Atoms(symbols=requested_fragment.atom).get_chemical_formula()
                                    warning = (f'{obj.instance_name}: optimization of {formula} '
                                               f'(charge {frag.charge:+d}, multiplicity {frag.mult}) '
                                               f'failed in {source_job}. KinBot ranks the remaining '
                                               'complete product combinations.')
                                    logger.warning(warning)
                                    obj.product_warnings = getattr(obj, 'product_warnings', []) + [warning]
                                    obj.valid_prod[fragii] = False
                                else:
                                    self.species.reac_ts_done[index] = -999
                                self._record_bimol_product_failure(obj, source_job)
                                ndone += 1
                            elif e == 1:
                                break
                            else:
                                ndone += 1
                                _, frag.energy = self.qc.get_qc_energy(source_job)
                                _, frag.zpe = self.qc.get_qc_zpe(source_job)
                                if is_barrierless(self.species.reac_type[index]): # TODO energy is the sum of all possible fragments
                                    hom_sci_energy += frag.energy + frag.zpe
                                # Reinitialize rads and bonds
                                frag.reset_order()
                                self._debug_fragment_freqs(f"{obj.instance_name}:after_start_multi_molecular", frag)
                                # Identify the actual product after its first optimization.
                                if initial_product:
                                    frag.__dict__.pop('optical_reference', None)
                                    if self.species.reac_type[index] == 'h2_elim_barrierless':
                                        # A connected optimized product retains
                                        # its requested multiplicity, even if it
                                        # rearranged. More than one component in
                                        # its assigned graph cannot define the
                                        # single molecular partner of H2 PST.
                                        newfrags, _ = endpoint_snapshot(frag).start_multi_molecular()
                                        if len(newfrags) > 1:
                                            formulas = sorted({Atoms(symbols=p.atom).get_chemical_formula()
                                                               for p in newfrags})
                                            warning = (f'KinBot bond assignment for {source_job} identifies '
                                                f'{" + ".join(formulas)}. Two-fragment H2 PST '
                                                'cannot assign a rate to this product state; '
                                                'calculation retained and other states continue.')
                                            logger.warning(warning)
                                            obj.product_warnings = getattr(obj, 'product_warnings', []) + [warning]
                                            obj.valid_prod[fragii] = False
                                            continue
                                    else:
                                        newfrags, _ = frag.start_multi_molecular(vary_charge=True)
                                    self._debug_fraglist_freqs(f"{obj.instance_name}:newfrags_after_connectivity_change", newfrags)
                                    for product in newfrags:
                                        require_supported_identity(product)
                                    self.equate_identical(newfrags)
                                    self._debug_fraglist_freqs(f"{obj.instance_name}:newfrags_after_connectivity_change", newfrags)
                                    newfrags = self.initial_product_copies(newfrags)
                                    if len(newfrags) == 1:
                                        newfrags[0] = register_optimized_product(
                                            self.qc, requested_fragment, newfrags[0], source_job)
                                    else:
                                        self.equate_unique(newfrags, frag_unique)
                                        newfrags = self.initial_product_copies(newfrags)
                                        newfrags = [prepare_initial_product(self.qc, product)
                                                    for product in newfrags]
                                    self._debug_fraglist_freqs(f"{obj.instance_name}:newfrags_after_connectivity_change", newfrags)
                                    logger.info('Product calculation %s optimized to %s in reaction %s',
                                                source_job, [routing_name(nf) for nf in newfrags],
                                                obj.instance_name)
                                    # Replace this occurrence only: two identical
                                    # product fragments still represent two molecules.
                                    obj.products[fragii] = newfrags[0]
                                    for nf in newfrags[1:]:
                                        obj.products.append(nf)
                                        obj.valid_prod.append(True)
                                    # The new name is checked through the ordinary
                                    # workflow before its properties are selected.
                                    ndone -= 1
                                else:
                                    for fri, fr in enumerate(obj.products):
                                        if same_species(fr, requested_fragment):
                                            obj.products[fri].energy = frag.energy
                                            obj.products[fri].zpe = frag.zpe
                                            # Reorder the coordinates of frag in case the atom order is different
                                            diff = [p1 for p1, p2 in zip(obj.products[fri].atom, frag.atom) if p1 != p2]
                                            if diff != []:
                                                reorder_coord(mol_A=obj.products[fri],
                                                              mol_B=frag)
                                            obj.products[fri].geom = frag.geom

                        if ndone == len(obj.products) and self.species.reac_ts_done[index] != -999:  # all currently recognized fragments are done
                            # delete invalid ones
                            obj.products = list(np.array(obj.products)[obj.valid_prod])
                            if self.species.charge != 0:  # select the lower energy combination
                                # brute force all combinations for ions
                                combs = np.array([np.array(i) for i in itertools.product([0, 1], repeat = len(obj.products))])
                                val = 1000.
                                ens = np.array([i.energy for i in obj.products])
                                zpes = np.array([i.zpe for i in obj.products])
                                masses = np.array([i.mass for i in obj.products])
                                charges = np.array([i.charge for i in obj.products])
                                frag_symbols = [p.atom for p in obj.products]
                                h2_loss = self.species.reac_type[index] == 'h2_elim_barrierless'
                                low_e_comb = None if h2_loss else combs[0]
                                for comb in combs:
                                    comb_symbols = []
                                    for i, frag_symb in enumerate(frag_symbols):
                                        if comb[i]:
                                            comb_symbols.extend(frag_symb)
                                    if sum(comb * charges) != self.species.charge \
                                            or sum(comb * masses) != self.species.mass \
                                            or sorted(comb_symbols) != sorted(self.species.atom):
                                        continue
                                    if h2_loss and not spin_allowed(
                                            [p.mult for i, p in enumerate(obj.products) if comb[i]],
                                            self.species.mult):
                                        continue
                                    rel_energy = constants.AUtoKCAL * (sum(comb * (ens + zpes)) - \
                                                 (self.species.start_energy + self.species.start_zpe))
                                    relev_comb = [p.chemid for i, p in enumerate(obj.products) if comb[i]]
                                    if len(obj.products) > 2:
                                        logger.info(f'\tPossible ion combination and energy for {obj.instance_name} products: '
                                                    f'{", ".join([str(c) for c in relev_comb])} '
                                                    f'at {rel_energy:.1f} kcal/mol.')
                                    if sum(comb * (ens + zpes)) < val:
                                        val = sum(comb * (ens + zpes))
                                        low_e_comb = comb
                                if low_e_comb is None:
                                    logger.warning('%s: no optimized product combination preserves '
                                                   'the parent atoms, charge and multiplicity.',
                                                   obj.instance_name)
                                    self.species.reac_ts_done[index] = -999
                                    continue
                                obj.products = list(np.array(obj.products)[low_e_comb.astype(bool)])
                            obj.irc_fragments = [copy.copy(this_frag) for this_frag in obj.products]
                            prods_energy = sum([p.energy + p.zpe for p in obj.products])

                            # Select reactions potentially leading to vdW wells
                            if len(obj.products) == 2 and not is_barrierless(obj.instance_name):
                                logger.info('\tChecking vdW well for {}.'.format(obj.instance_name))
                                obj.irc_prod.characterize()
                                if not self.par['bimol']:
                                    self._check_unimolecular_complex(obj, prods_energy)
                                self._debug_fragment_freqs(f"{obj.instance_name}:irc_prod_after_get_qc_freq", obj.irc_prod)
                                for this_frag in obj.irc_fragments:
                                    self._debug_fragment_freqs(f"{obj.instance_name}:frag_after_get_qc_freq", this_frag)
                                    e, this_frag.freq = self.qc.get_qc_freq(f'{this_frag.name}_well', this_frag.natom)
                                    logger.debug(f'{this_frag.freq}')

                            if self.par['bimol']:
                                reactant = obj.irc_reactant
                                reactant.characterize()

                            if is_barrierless(self.species.reac_type[index]): # TODO energy is the sum of all possible fragments
                                hom_sci_energy = (prods_energy - self.species.start_energy - self.species.start_zpe) * constants.AUtoKCAL
                                if hom_sci_energy < self.par['barrier_threshold'] + self.par['hom_sci_threshold_add']:
                                    self.species.reac_ts_done[index] = 3
                                else:
                                    logger.info(f'\tDissociation energy is too high at {np.round(hom_sci_energy, 2)} kcal/mol for {obj.instance_name}')
                                    self.species.reac_ts_done[index] = -999
                            else:
                                self.species.reac_ts_done[index] = 3

                    elif self.species.reac_ts_done[index] == 3:
                        for frag in obj.products:
                            # Reordering in case different fragment
                            self._debug_fragment_freqs(f"{obj.instance_name}:state3_before_get_qc_geom", frag)
                            e, frag.geom, frag.atom = self.qc.get_qc_geom(
                                routing_name(frag) + '_well',
                                frag.natom,
                                reorder=True)
                            self._debug_fragment_freqs(f"{obj.instance_name}:state3_after_get_qc_geom", frag)
                            # Create a new stp instead of updating geom and atom
                            # because rads and bonds need to be changed
                            frag.reset_order()
                            self._debug_fragment_freqs(f"{obj.instance_name}:state3_after_reset_order", frag)
                            # e, frag.geom = self.qc.get_qc_geom(routing_name(frag) + '_well', frag.natom)

                        # Preserve the final bimolecular saddle through product handling.
                        if not self.par['bimol'] and not is_barrierless(self.species.reac_type[index]):
                            endpoint = obj.irc_product_reference
                            bond_mx = np.maximum(self.species.bond, endpoint.bonds[0])
                            err, geom = self.qc.get_qc_geom(obj.instance_name, self.species.natom)
                            ts = StationaryPoint(obj.instance_name, self.species.charge, self.species.mult,
                                                 atom=self.species.atom, geom=geom, wellorts=1)
                            from kinbot.hydrogen_bridges import spectator_bridges
                            ts.hydrogen_bridges = spectator_bridges(self.species, endpoint)
                            ts.optical_reference = canonical_identity(self.species)
                            err, ts.energy = self.qc.get_qc_energy(obj.instance_name)
                            err, ts.zpe = self.qc.get_qc_zpe(obj.instance_name)
                            err, ts.freq = self.qc.get_qc_freq(obj.instance_name, self.species.natom)
                            ts.distance_mx()
                            ts.bond_mx()
                            ts.bond = np.maximum(ts.bond, bond_mx)
                            # -1: broken, 0: no change, +1: formed
                            ts.reac_bond = (np.asarray(endpoint.bond) > 0).astype(int) - np.array(self.species.bond01)
                            ts.find_cycle()
                            ts.find_conf_dihedral()
                            prepare_stereopath(ts, self.species, endpoint)
                            obj.ts = ts
                            # do the ts optimization
                            obj.ts_opt = Optimize(obj.ts, self.par, self.qc)
                            obj.ts_opt.do_optimization()
                        elif is_barrierless(self.species.reac_type[index]):
                            obj.ts = copy.copy(obj.species)  # the TS will be for now the species itself
                            obj.ts.wellorts = 1

                        # do the vdW optimizations
                        if obj.do_vdW and not self.par['bimol']:
                            # do the high level optimization if requested
                            obj.irc_prod_opt = Optimize(obj.irc_prod, self.par, self.qc, just_high=True)
                            obj.irc_prod_opt.do_optimization()
                            if obj.irc_prod_opt.shigh == -999:
                                logger.info('\tVdW search failed for {}, prod_opt shigh fail for {}.'
                                                .format(obj.irc_prod.name, obj.irc_prod.chemid))
                                obj.do_vdW = False
                            # non-conformationally optimized fragments high-level qc to be added here if we want to

                        # do the products optimizations
                        temp_prod_opt = []  # holding the optimization objects temporarily
                        for product_index, st_pt in enumerate(obj.products):
                            new = 1
                            # do the products optimizations
                            # check for products of other reactions that are the same as this product
                            # in the case such products are found, use the same Optimize object for both
                            for i, inst_i in enumerate(self.species.reac_inst):
                                if not new:
                                    break
                                if i != index:
                                    obj_i = self.species.reac_obj[i]
                                    if (self.species.reac_ts_done[i] > 2
                                            or self.species.reac_ts_done[i] == -1):
                                        for j, st_pt_i in enumerate(obj_i.products):
                                            if same_species(st_pt_i, st_pt):
                                                require_same_configuration(st_pt_i, st_pt, 'product optimization reuse')
                                                if len(obj_i.prod_opt) > j:
                                                    prod_opt = obj_i.prod_opt[j]
                                                    new = 0
                                                    break
                            if new:
                                prod_opt = Optimize(st_pt, self.par, self.qc)
                                prod_opt.do_optimization()
                                if prod_opt.shigh == -999:
                                    logger.info('\tRxn search failed for {}, prod_opt shigh fail for {}.'
                                                 .format(obj.instance_name, prod_opt.species.chemid))
                                    self.species.reac_ts_done[index] = -999
                                    self._record_bimol_status(
                                        obj, final_status='product_refinement_failed')
                                    #break  # breaks so that other species is not looked at
                            temp_prod_opt.append(prod_opt)
                            # Reuse the complete selected calculation, including
                            # its conformers and HIR, rather than just its optimizer.
                            obj.products[product_index] = prod_opt.species
                        if self.species.reac_ts_done[index] != -999:
                            for tpo in temp_prod_opt:
                                obj.prod_opt.append(tpo)

                        if self.species.reac_ts_done[index] != -999:  # so we don't reset faulty calculation
                            for st_pt in obj.products:
                                # section where comparing products in same reaction occurs
                                if len(obj.prod_opt) > 0:
                                    for j, st_pt_opt in enumerate(obj.prod_opt):
                                        if same_species(st_pt, st_pt_opt.species):
                                            if len(obj.prod_opt) > j:
                                                prod_opt = obj.prod_opt[j]
                                                break

                            self.species.reac_ts_done[index] = 4

                    elif self.species.reac_ts_done[index] == 4:
                        # check up on the TS and product optimizations
                        opts_done = 1
                        fails = 0
                        # check if ts and vdW are done
                        if not is_barrierless(self.species.reac_type[index]):
                            if not obj.ts_opt.shir == 1:  # last stage in optimize
                                opts_done = 0
                                obj.ts_opt.do_optimization()
                            if obj.ts_opt.shigh == -999:
                                logger.warning('Reaction {} ts_opt_shigh failure'.format(obj.instance_name))
                                fails = 1
                            if obj.do_vdW and not self.par['bimol']:
                                if obj.irc_prod_opt.shigh == -999:
                                    logger.warning('High level vdW well optimization of {} failed'.format(obj.irc_prod.name))
                                    obj.do_vdW = False
                                if not obj.irc_prod_opt.shigh == 1:
                                    opts_done = 0
                                    obj.irc_prod_opt.do_optimization()
                        for pr_opt in obj.prod_opt:
                            if not pr_opt.shir == 1:
                                opts_done = 0
                                pr_opt.do_optimization()
                            if pr_opt.shigh == -999:
                                logger.warning('Reaction {} pr_opt_shigh failure'.format(obj.instance_name))
                                fails = 1
                            continue

                        if self.par['bimol'] and not fails and opts_done:
                            from kinbot.bimol import load_selected_species_properties
                            from kinbot.bimol_products import check_product_spins
                            try:
                                for pr_opt in obj.prod_opt:
                                    if not hasattr(pr_opt, 'selected_job'):
                                        load_selected_species_properties(
                                            pr_opt, self.qc)
                                check_product_spins(
                                    [opt.species for opt in obj.prod_opt], obj.irc_prod)
                            except ValueError as exc:
                                logger.warning('%s', exc)
                                fails = 1
                            if not fails:
                                self._classify_bimol_complexes(obj)
                                for flag, attribute in (
                                        ('do_vdW', 'irc_prod_opt'),
                                        ('do_reac_vdW', 'irc_reactant_opt')):
                                    if not getattr(obj, flag):
                                        continue
                                    optimization = getattr(obj, attribute)
                                    if optimization.shigh == -999:
                                        logger.warning(
                                            'Complex optimization failed for %s.',
                                            optimization.species.name)
                                        setattr(obj, flag, False)
                                    elif optimization.shigh != 1:
                                        optimization.do_optimization()
                                        opts_done = 0
                                    elif not hasattr(optimization,
                                                     'selected_job'):
                                        try:
                                            load_selected_species_properties(
                                                optimization, self.qc)
                                        except ValueError as exc:
                                            logger.warning('%s', exc)
                                            setattr(obj, flag, False)
                                if opts_done:
                                    self._finalize_bimol_complexes(obj)

                        if fails:
                            self.species.reac_ts_done[index] = -999
                            self._record_bimol_status(
                                obj, final_status='property_refinement_failed')
                        elif opts_done:
                            self.species.reac_ts_done[index] = 5

                    elif self.species.reac_ts_done[index] == 5:
                        # Finilize the calculations
                        st_pt = obj.prod_opt[0].species
                        if self.par['bimol']:
                            barrier = (
                                obj.ts.energy + obj.ts.zpe
                                - sum(fragment.energy + fragment.zpe
                                      for fragment in (
                                          self.species.fragA,
                                          self.species.fragB))) \
                                * constants.AUtoKCAL
                            if self.par['high_level']:
                                level = 'L2'
                                threshold = (self.par['barrier_threshold_L2']
                                             or self.par['barrier_threshold'])
                            else:
                                threshold = self.par['barrier_threshold']
                                level = 'L1'
                            obj.final_barrier = barrier
                            if not getattr(obj, 'initial_reactant_connected', True):
                                left_energy = sum(opt.species.energy + opt.species.zpe
                                                  for opt in obj.reactant_opt)
                                obj.observed_barrier = (obj.ts.energy + obj.ts.zpe - left_energy) * constants.AUtoKCAL
                                self._record_bimol_status(obj, observed_barrier=obj.observed_barrier,
                                    input_relative_energy=barrier)
                            self._record_bimol_status(
                                obj, final_barrier=barrier,
                                final_barrier_level=level)
                            if barrier > threshold:
                                logger.info(
                                    '\tFinal selected TS barrier is too high '
                                    '(%.2f kcal/mol at %s) for %s.',
                                    barrier, level, obj.instance_name)
                                self.species.reac_ts_done[index] = -999
                                self._record_bimol_status(
                                    obj, final_status='final_barrier_rejected')
                                continue
                        # kill reaction if higher than L2 threshold
                        if (not self.par['bimol']
                                and self.par['barrier_threshold_L2']
                                and self.par['high_level']
                                and not is_barrierless(obj.instance_name)):
                            # check the barrier height again at L2 if requested
                            ts_energy = self.qc.get_qc_energy(f'{obj.instance_name}_high')[1]
                            ts_zpe = self.qc.get_qc_zpe(f'{obj.instance_name}_high')[1]
                            valid = (ts_energy + ts_zpe - self.species.energy - self.species.zpe) * constants.AUtoKCAL - self.par['barrier_threshold_L2']
                            if  valid > 0. :
                                logger.info(f'\t{obj.instance_name} is higher than the L2 threshold by {np.round(valid, 2)} kcal/mol, reaction is deleted.')
                                self.species.reac_ts_done[index] = -999
                                self._record_bimol_status(
                                    obj, final_status='l2_barrier_rejected',
                                    l2_barrier_excess=float(valid))
                                continue
                        if self.par['pes']:
                            # verify if product is monomolecular, and if it is new
                            if len(obj.products) == 1:
                                st_pt = obj.prod_opt[0].species
                                chemid = routing_key(st_pt)
                                # if high level was requested, it is L2, otherwise L1
                                rel_en = (st_pt.energy + st_pt.zpe - self.species.energy - self.species.zpe) * constants.AUtoKCAL
                                logger.info(f'\tProduct {obj.instance_name} energy is {np.round(rel_en, 2)} kcal/mol.')
                                if self.par['barrier_threshold_L2'] and self.par['high_level']:
                                    new_barrier_threshold = None
                                    new_barrier_threshold_L2 = self.par['barrier_threshold_L2'] - rel_en
                                else:
                                    new_barrier_threshold = self.par['barrier_threshold'] - rel_en
                                    new_barrier_threshold_L2 = None
                                dirwell = os.path.dirname(os.getcwd())
                                jobs = open(dirwell + '/chemids', 'r').read().split('\n')
                                jobs = [ji for ji in jobs]
                                if not str(chemid) in jobs:
                                    # this well is new, add it to the jobs
                                    while 1:
                                        try:
                                            # try to open the file and write to it
                                            logger.info(f'\tLaunching new KinBot as {chemid}')
                                            pes.write_input(self.inp, obj.products[0], new_barrier_threshold, new_barrier_threshold_L2, dirwell, self.par['me'])
                                            with open(dirwell + '/chemids', 'a') as f:
                                                f.write('{}\n'.format(chemid))
                                            break
                                        except IOError:
                                            # wait a second and try again
                                            time.sleep(1)
                                            pass

                        # check for wrong number of negative frequencies
                        neg_freq = 0
                        for st_pt in obj.products:
                            if len(st_pt.reduced_freqs):
                                if -1 * self.par['imagfreq_threshold'] <= st_pt.reduced_freqs[0] <= 0.:
                                    logger.warning(f'Found negative frequency {st_pt.reduced_freqs[0]} cm-1 for a product of {obj.instance_name}. Flipped.')
                                    st_pt.reduced_freqs[0] *= -1.
                                elif st_pt.reduced_freqs[0] < -1 * self.par['imagfreq_threshold']:
                                    logger.warning(f'Found negative frequency {st_pt.reduced_freqs[0]} cm-1 for a product of {obj.instance_name}.')
                                    self.species.reac_ts_done[index] = -999
                                    self._record_bimol_status(
                                        obj, final_status='product_frequency_failed')
                                    neg_freq = 1
                        ts_freq = np.asarray(obj.ts.reduced_freqs)
                        # Declared exits use the parent well as a placeholder,
                        # not an optimized saddle with an unstable normal mode.
                        if not is_barrierless(self.species.reac_type[index]) and len(ts_freq):
                            nneg = np.count_nonzero(ts_freq < 0.)
                            if (nneg >= 3 or np.count_nonzero(
                                    ts_freq < -self.par['imagfreq_threshold']) >= 2
                                    or nneg == 0):
                                logger.warning('Wrong number of imaginary frequencies for ' + obj.instance_name)
                                logger.warning(obj.ts.reduced_freqs)
                                self.species.reac_ts_done[index] = -999
                                self._record_bimol_status(
                                    obj, final_status='ts_frequency_failed')
                                neg_freq = 1
                            elif nneg == 2:
                                idx = int(np.argsort(ts_freq)[1])
                                logger.warning(f'Flipping small secondary imaginary frequency '
                                               f'{obj.ts.reduced_freqs[idx]} cm-1 for {obj.instance_name}.')
                                obj.ts.reduced_freqs[idx] *= -1.

                        if not neg_freq:
                            from kinbot.product_complex import reassess_product_complex
                            reassess_product_complex(obj, self.par)
                            # the reaction search is finished
                            self.species.reac_ts_done[index] = -1  # this is the success code

                            # write a temporary pes input file
                            # remove old xval and im_extent files
                            if os.path.exists('{}_xval.txt'.format(self.species.chemid)):
                                os.remove('{}_xval.txt'.format(self.species.chemid))
                            if os.path.exists('{}_im_extent.txt'.format(self.species.chemid)):
                                os.remove('{}_im_extent.txt'.format(self.species.chemid))
                            if not self.par['bimol']:
                                postprocess.createPESViewerInput(
                                    self.species, self.qc, self.par)

                    elif self.species.reac_ts_done[index] == -999:
                        if (self.par['delete_intermediate_files'] == 1
                                and not getattr(obj, 'stereochemical_rejection', None)
                                and not getattr(obj, 'missing_l1_result', None)):
                            if not self.species.reac_obj[index].instance_name in deleted:
                                self.delete_files(self.species.reac_obj[index].instance_name)
                                deleted.append(self.species.reac_obj[index].instance_name)
                except InvalidDissociation as error:
                    warning = f'{obj.instance_name}: skipped this dissociation. {error}'
                    logger.warning(warning)
                    obj.product_warnings = getattr(obj, 'product_warnings', []) + [warning]
                    self.species.reac_ts_done[index] = -999
                except MissingL1Result as error:
                    logger.warning('%s: skipped reaction: %s. Calculation files retained; '
                                   'other reactions can continue.', obj.instance_name, error)
                    obj.missing_l1_result = str(error)
                    self.species.reac_ts_done[index] = -999
                except (UnsupportedStereochemistry, StereoRoutingError) as error:
                    logger.warning('%s: omitted reaction: %s. Calculation files retained; '
                                   'the exported network is incomplete.', obj.instance_name, error)
                    obj.stereochemical_rejection = str(error)
                    self.species.reac_ts_done[index] = -999

            if self.par['bimol']:
                from kinbot.bimol import release_final_ts_clusters, advance_pose_searches
                release_final_ts_clusters(self.species, self.par)
                pending_pose_search = advance_pose_searches(self.species, self.par, self.qc)
                from kinbot.bimol_scission import (advance_product_searches,
                                                  advance_addition_fallbacks)
                pending_pose_search = (advance_product_searches(
                    self.species, self.par, self.qc) or pending_pose_search)
                pending_pose_search = (advance_addition_fallbacks(
                    self.species, self.par, self.qc) or pending_pose_search)

            alldone = 1
            for index, instance in enumerate(self.species.reac_inst):
                if any(self.species.reac_ts_done[index] >= 0
                       for i in range(len(self.species.reac_inst))):
                    alldone = 1
                    break
                else:
                    alldone = 0

            # write a small summary while running
            if self.par['bimol'] and pending_pose_search:
                alldone = 1
            with open('kinbot_monitor.out', 'w') as f_out:
                for index, instance in enumerate(self.species.reac_inst):
                    if self.species.reac_ts_done[index] == -1:
                        prodstring = []
                        for pp in self.species.reac_obj[index].products:
                            prodstring.append(routing_name(pp))
                        f_out.write('{}\t{}\t{}\t{}\n'.format(self.species.reac_ts_done[index],
                                                              self.species.reac_step[index],
                                                              self.species.reac_obj[index].instance_name,
                                                              ' '.join(prodstring)))
                    else:
                        f_out.write('{}\t{}\t{}\n'.format(self.species.reac_ts_done[index],
                                                          self.species.reac_step[index],
                                                          self.species.reac_obj[index].instance_name))
            time.sleep(1)

        if self.par['bimol']:
            from kinbot.bimol import update_bimol_status
            for index, reaction in enumerate(self.species.reac_obj):
                status = self.species.reac_ts_done[index]
                if status == -1:
                    update_bimol_status(
                        reaction, l1_valid=True, final_irc_valid=True,
                        final_status='ready_for_export')
                elif status == -999:
                    updates = {
                        'l1_valid': hasattr(reaction, 'ts_source_job')}
                    if not hasattr(reaction, 'bimol_final_status'):
                        updates['final_status'] = (
                            'post_irc_failed'
                            if hasattr(reaction, 'irc_prod')
                            else 'l1_ts_failed')
                    update_bimol_status(reaction, **updates)
            from kinbot.bimol_network import BimolecularNetwork
            network = BimolecularNetwork(self.species, self.par)
            network.write_json()
            network.write_pesviewer()
            network.write_unique_ts()
            for index, reaction in enumerate(self.species.reac_obj):
                if self.species.reac_ts_done[index] == -1:
                    update_bimol_status(reaction, final_status='final_exported')
            if self.par['L3_calc'] and self.par['delete_intermediate_files']:
                # Deferred TS sources are needed through final IRC/export.
                # Cleanup now is safe and must not resume optimization or HIR.
                for index, reaction in enumerate(self.species.reac_obj):
                    if (self.species.reac_ts_done[index] == -1
                            and self.species.reac_type[index] != 'hom_sci'):
                        reaction.ts_opt.defer_hir = False
                        reaction.ts_opt.defer_cleanup = False
                        reaction.ts_opt.delete_files()

        s = []
        for index, instance in enumerate(self.species.reac_inst):
            obj = self.species.reac_obj[index]
            # Write a summary on the combinatorial exploration
            if 'combinatorial' in obj.instance_name:
                s.append('NAME\t' + obj.instance_name)

                # Write the bonds that were broken and formed
                s.append('BROKEN_BONDS\t' + '\t'.join('[{}, {}]'.format(re[0], re[1]) for re in obj.reac))
                s.append('FORMED_BONDS\t' + '\t'.join('[{}, {}]'.format(pr[0], pr[1]) for pr in obj.prod))

                # Populate the ts_bond_lengths dict with the values
                # of this reaction

                if self.species.reac_ts_done[index] == -1:
                    for i in range(self.species.natom - 1):
                        for j in range(i + 1, self.species.natom):
                            if self.species.bond[i][j] != obj.irc_prod.bonds[0][i][j]:
                                if (self.species.bond[i][j] == 0 or obj.irc_prod.bonds[0][i][j] == 0):
                                    syms = []
                                    syms.append(self.species.atom[i])
                                    syms.append(self.species.atom[j])
                                    syms = ''.join(sorted(syms))
                                    dist = np.linalg.norm(obj.ts.geom[i] - obj.ts.geom[j])
                                    s.append('TS_BOND_LENGTHS\t{}\t{}'.format(syms, dist))
                # write the expected inchis

                s.append('EXPECTED_INCHIS\t' + '\t'.join(inchi for inchi in obj.prod_inchi))
                # get the inchis the reaction found
                if self.species.reac_ts_done[index] == -1:
                    inchis = obj.get_final_inchis()
                    s.append('FOUND_INCHIS\t' + '\t'.join(inchis))
                s.append('\n')
            with open('combinatorial.txt', 'w') as f:
                f.write('\n'.join(s) + '\n')

        logger.info('Reaction generation done!')

    def delete_files(self, name):
        # job names
        names = []

        names.append(name)
        names.append(name + '_high')
        names.append(name + '_IRC_F')
        names.append(name + '_IRC_R')
        names.append(name + '_IRC_F_prod')
        names.append(name + '_IRC_R_prod')
        extensions = ['.chk', '.sbatch', '.traj']

        for name in names:
            for ext in extensions:
                # delete file
                file = f'{name}{ext}'
                try:
                    os.remove(file)
                except OSError:
                    pass

    def get_stereochemistry(self, atom, geom):
        inchi = cheminfo.create_inchi_from_geom(atom, geom)
        if '/t' in str(inchi):
            stereochem = inchi.split('/t')[1].split('/')[0]
        else:
            stereochem = ''
        return stereochem

    @staticmethod
    def initial_product_copies(fragments):
        """Keep initial well reads separate from products owned by Optimize.

        The shared initial fragments are reused when another reaction reaches
        the same product. Reloading their _well results must not overwrite an
        earlier channel's selected conformer while leaving its HIR unchanged.
        OpenBabel handles cannot be deep-copied; detach the molecular arrays
        which initial optimization and atom reordering can change.
        """
        copies = []
        seen = {}
        for fragment in fragments:
            if id(fragment) not in seen:
                initial = copy.copy(fragment)
                for field in ('atom', 'geom', 'bond', 'bond01', 'bonds', 'rads'):
                    if hasattr(fragment, field):
                        setattr(initial, field, copy.deepcopy(getattr(fragment, field)))
                seen[id(fragment)] = initial
            copies.append(seen[id(fragment)])
        return copies

    def equate_identical(self, frag):
        ''' Make identical fragments for a given reaction be exactly the same
        '''
        for ii in range(len(frag)):
            for jj in range(ii + 1, len(frag)):
                if same_species(frag[ii], frag[jj], 'identical products'):
                    frag[jj] = frag[ii]
        return

    def equate_unique(self, fragments, frag_unique):
        '''Make identical fragments across reactions be exatly the same
        '''
        for fi, frag in enumerate(fragments):
            reactant = getattr(self, 'species', None)
            if reactant is not None and same_species(frag, reactant):
                require_same_configuration(frag, reactant, 'product/reactant identity')
            if len(frag_unique) == 0:
                frag_unique.append(frag)
            elif len(frag_unique) > 0:
                new = 1
                for fragu in frag_unique:
                    if same_species(frag, fragu):
                        fragments[fi] = fragu
                        new = 0
                        break
                if new:
                    frag_unique.append(frag)
        return

    def _fmt_freqs(self, freqs, n=8):
        """Format frequency list/array for compact debug printing."""
        if freqs is None:
            return "None"
        try:
            arr = list(freqs)
        except Exception:
            return str(freqs)
        if len(arr) == 0:
            return "[]"
        head = ", ".join(f"{float(x):.2f}" for x in arr[:n])
        if len(arr) > n:
            head += f", ... (+{len(arr)-n})"
        return f"[{head}]"

    def _debug_fragment_freqs(self, tag, frag):
        """Print key identifiers and any available frequency fields for a fragment."""
        try:
            nat = getattr(frag, "natom", None)
            chemid = getattr(frag, "chemid", None)
            name = getattr(frag, "name", None)
            atom = getattr(frag, "atom", None)
            sym = "".join(atom) if atom is not None else None

            freq = getattr(frag, "freq", None)
            red = getattr(frag, "reduced_freqs", None)

            logger.debug(
                "FRAGFREQ %-22s id=%s name=%s chemid=%s natom=%s atoms=%s "
                "freq=%s reduced=%s",
                tag,
                id(frag),
                name,
                chemid,
                nat,
                sym,
                self._fmt_freqs(freq),
                self._fmt_freqs(red),
            )
        except Exception as e:
            logger.debug("FRAGFREQ %-22s (failed to print fragment freqs): %s", tag, e)

    def _debug_fraglist_freqs(self, tag, fragments):
        """Print frequencies for a list of fragments."""
        logger.debug("FRAGFREQ_LIST %s nfrags=%d", tag, len(fragments))
        for i, fr in enumerate(fragments):
            self._debug_fragment_freqs(f"{tag}[{i}]", fr)
