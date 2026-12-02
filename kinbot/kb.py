from kinbot.species_routing import routing_name, apply_input_reference, matches_name
import sys
import datetime
import copy
import logging
import json

from os.path import isfile

from kinbot import license_message
from kinbot import postprocess
from kinbot.parameters import Parameters
from kinbot.mess import MESS
from kinbot.optimize import Optimize
from kinbot.reaction_finder import ReactionFinder
from kinbot.reaction_finder_bimol import ReactionFinderBimol
from kinbot.reaction_generator import ReactionGenerator
from kinbot.stationary_pt import StationaryPoint
from kinbot.vrc_tst_scan import VTS
from kinbot.qc import QuantumChemistry
from kinbot.utils import make_dirs, clean_files
from kinbot.config_log import config_log
from kinbot.run_format import ensure_current_run
from kinbot.stereo_identity import require_supported_identity, log_input_stereochemistry, UnsupportedStereochemistry
from kinbot.fairchem_utils import SavedHydrogenError
from kinbot.stereo_routing import StereoRoutingError


def _bimol_preparation_failed(qc, job, reason):
    """Make a failed reactant calculation visible to the calling script."""
    log = logging.getLogger('KinBot')
    rows = list(qc.db.select(name=job))
    data = rows[-1].data if rows else {}
    log.error('%s: %s', reason, data.get('error') or 'see the worker output')
    spectrum = data.get('frequencies')
    if spectrum is not None and len(spectrum):
        log.error('Frequencies for %s (cm-1): %s', job,
                  ', '.join(f'{float(value):.3f}' for value in spectrum))
    raise SystemExit(1)


def main():
    try:
        return _main()
    except (StereoRoutingError, UnsupportedStereochemistry, SavedHydrogenError) as error:
        logging.getLogger('KinBot').error('KinBot stopped: %s', error)
        raise SystemExit(1) from None


def _main():
    if sys.version_info.major < 3 or sys.version_info.minor < 8:
        print('KinBot only runs with python 3.8 or higher. You have python '
              f'{sys.version_info.major}.{sys.version_info.minor}. '
              'Please update python to run KinBot!')
        sys.exit(-1)

    try:
        input_file = sys.argv[1]
    except IndexError:
        print('To use KinBot, supply one argument being the input file!')
        sys.exit(-1)

    ensure_current_run(create=True)
    print(license_message.message)
    global logger
    logger = config_log('KinBot')
    # initialize the parameters for this run
    masterpar = Parameters(input_file, show_warnings=True)
    par = masterpar.par
    input_file = masterpar.input_file
    # set up the logging environment
    if par['verbose']:
        logger = config_log('KinBot', level='debug')

    # write the license message and the parameters to the log file
    logger.info('Input parameters')
    par_str = "\n\t".join([str(p) + ": " + str(par[p])for p in par])

    logger.info(par_str)
    # time stamp of the KinBot start
    logger.info('Starting KinBot')

    make_dirs(par)

    if par['bimol'] == 0:
        # initialize the reactant
        well0 = StationaryPoint('well0',
                                par['charge'],
                                par['mult'],
                                smiles=par['smiles'],
                                structure=par['structure'])
        well0.short_name = 'w1'
        # write the initial reactant geometry to a file for visualization
        with open('initial_geometry.xyz', 'w') as geom_out:
            geom_out.write('{}\n\n'.format(well0.natom))
            for i, at in enumerate(well0.atom):
                x, y, z = well0.geom[i]
                geom_out.write('{} {:.6f} {:.6f} {:.6f}\n'.format(at, x, y, z))
            geom_out.write('\n\n')

        # characterize the initial reactant
        well0.characterize()
        require_supported_identity(well0)
        apply_input_reference(well0, par)
        log_input_stereochemistry(well0, par, logger)
        if par['cluster']:
            well0.make_hbonds()
            while 1:
                frags, maps = well0.start_multi_molecular(bond_mx=well0.bond)
                if len(frags) > 1:
                    p1, p2 = well0.make_extra_bond(frags[:2], maps[:2])
                    logger.info(f'Added extra bond between {p1} and {p2}')
                else:
                    break
#        well0.characterize()
        well0.name = routing_name(well0)
        start_name = well0.name
        if matches_name(well0.name, par['skip_chemids']):
            logger.info('This chemid is skipped, nothing to do here')
            logger.info('Finished KinBot at {}'.format(datetime.datetime.now()))
            print("Done!")
            return

        # initialize the qc instance
        qc = QuantumChemistry(par)
        if par['do_clean']:
            clean_files(qc=par['qc'])

        # start the initial optimization of the reactant
        logger.info('Starting optimization of initial well...')
        qc.qc_opt(well0, well0.geom)
        err, well0.geom = qc.get_qc_geom(routing_name(well0) + '_well',
                                         well0.natom, wait=1)
        logger.debug(f'Initial well opt error {err}.')
        if err < 0:
            logger.error('Error with initial structure optimization.')
            return
        err, well0.freq = qc.get_qc_freq(routing_name(well0) + '_well',
                                         well0.natom, wait=1)
        logger.debug(f'Initial well freq error {err}, frequencies are {well0.freq}.')
        if err < 0:
            logger.error('Error with initial structure frequencies.')
            return
        minimum_frequency = min(well0.freq, default=0.)
        if len(well0.freq) and well0.freq[0] <= 0:
            logger.warning(f'First frequency is {well0.freq[0]} for initial structure.')
            well0.freq[0] *= -1.
        if len(well0.freq) > 1 and well0.freq[1] <= 0:
            logger.error(f'Second frequency is {well0.freq[1]} for initial structure.')
            return

        # characterize again and look for differences
        input_well = well0
        initial_frequencies = list(well0.freq)
        starting_reference = getattr(well0, 'optical_reference', None)
        well0 = StationaryPoint('well0',
                                par['charge'],
                                par['mult'],
                                atom=copy.deepcopy(well0.atom),
                                geom=copy.deepcopy(well0.geom))
        # Rebuilding connectivity must not discard the checked QC frequencies.
        well0.freq = initial_frequencies
        for field in ('isotopes', 'formal_charges'):
            if hasattr(input_well, field):
                setattr(well0, field, copy.deepcopy(getattr(input_well, field)))
        well0.short_name = 'w1'
        well0.characterize()
        if well0.chemid != input_well.chemid and not par['cluster']:
            raise StereoRoutingError(
                f'The first well changed connectivity during optimization. Inspect {start_name}_well '
                'in kinbot.db. To search from that structure, use its optimized coordinates '
                'in a new directory.')
        if well0.hydrogen_bridges and minimum_frequency < -par['imagfreq_threshold']:
            raise StereoRoutingError(f'The optimized bridged ion has an imaginary frequency of '
                                     f'{minimum_frequency:.1f} cm-1 and cannot serve as the initial minimum.')
        apply_input_reference(well0, dict(par, stereo_reference=starting_reference))
        if par['cluster']:
            well0.make_hbonds()
            while 1:
                frags, maps = well0.start_multi_molecular(bond_mx=well0.bond)
                if len(frags) > 1:
                    well0.make_extra_bond(frags[:2], maps[:2])
                else:
                    break
#        well0.characterize()
        well0.name = routing_name(well0)
        if well0.name != start_name and not par['cluster']:
            logger.error('The first well optimized to a structure different from the input.')
            return

        # do an MP2 optimization of the reactant,
        # to compare some scan barrier heigths to
        if (par['families'] == ['all'] or \
                'birad_recombination_R' in par['families'] or \
                'r12_cycloaddition' in par['families'] or \
                'r14_birad_scission' in par['families'] or \
                'R_Addition_MultipleBond' in par['families'] or \
                (par['skip_families'] != ['none'] and
                ('birad_recombination_R' not in par['skip_families'] or
                'r12_cycloaddition' not in par['skip_families'] or
                'r14_birad_scission' not in par['skip_families'] or
                'R_Addition_MultipleBond' not in par['skip_families'])) or \
                par['reaction_search'] == 0):
            logger.debug('Starting MP2 optimization of initial well...')
            qc.qc_opt(well0, well0.geom, mp2=1)
            err, geom = qc.get_qc_geom(routing_name(well0) + '_well_mp2', well0.natom, 1)

        # characterize again and look for differences
        well0.characterize()
        if par['cluster']:
            well0.make_hbonds()
            while 1:
                frags, maps = well0.start_multi_molecular(bond_mx=well0.bond)
                if len(frags) > 1:
                    well0.make_extra_bond(frags[:2], maps[:2])
                else:
                    break
#        well0.characterize()
        well0.name = routing_name(well0)

        err, well0.energy = qc.get_qc_energy(routing_name(well0) + '_well', 1)
        err, well0.zpe = qc.get_qc_zpe(routing_name(well0) + '_well', 1)
        # to save the starting energy to make thresholds consistent
        well0.start_energy = well0.energy
        well0.start_zpe = well0.zpe

        well_opt = Optimize(well0, par, qc, wait=1)
        well_opt.do_optimization()
        if well_opt.shigh == -999:
            logger.error('Error with high level optimization of initial structure.')
            return

        if par['reaction_search'] == 1:
            logger.info('Starting reaction search...')
            rf = ReactionFinder(well0, par, qc)
            rf.find_reactions()
            rg = ReactionGenerator(well0, par, qc, input_file)
            rg.generate()

        if par['vrc_tst_scan'] or par['vrc_tst_noscan']:
            logger.info('Setting up scans for VRC-TST...')
            vts = VTS(well0, par, qc)
            vts.calculate_correction_potentials()
            # this move to pes.py
            # wait for molpro
            # read the molpro
            # apply symmtery
            # call util create_mpl ... --> .py which can be used to plot the correction
            #rotd = RotdPy(vts, par)
            #rotd.make_input

    # BIMOLECULAR REACTANTS
    elif par['bimol'] == 1:
        from kinbot.bimol import validate_search_kwargs
        bimol_settings = validate_search_kwargs(par['bimol_search_kwargs'])
        fragments = {'frag_a': None, 'frag_b': None} 
        # initialize the reacting fragments
        charge = 0
        for ii, frag in enumerate(fragments):
            fragments[frag] = StationaryPoint(frag,
                                              par['charge'][ii],
                                              par['mult'][ii],
                                              structure=par['structure'][ii])
            fragments[frag].characterize()
            require_supported_identity(fragments[frag])
            fragments[frag].name = routing_name(fragments[frag])
            charge += par['charge'][ii]
         
        # this is just formally a well
        well0 = StationaryPoint('bimolecular',
                                par['charge'],
                                par['mult'][2],
                                smiles=par['smiles'],
                                structure=par['structure'],
                                fragA=fragments['frag_a'],
                                fragB=fragments['frag_b'],
                                bimol_extra_distance=bimol_settings['encounter_extra_distance'],
                                )
        well0.characterize()
        well0.short_name = 'w1'
        well0.chemid = '_'.join(sorted(str(frag.chemid) for frag in fragments.values()))
        well0.name = routing_name(well0)
 
        qc = QuantumChemistry(par)

        logger.info('\tStarting optimization of fragments...')
        for frag in fragments.values():
            qc.qc_opt(frag, frag.geom)
            err, frag.geom = qc.get_qc_geom(routing_name(frag) + '_well',
                                            frag.natom, wait=1)
            if err < 0:
                _bimol_preparation_failed(qc, routing_name(frag) + '_well',
                    f'Reactant preparation failed for {frag.name}; reaction search was not started')
            err, frag.freq = qc.get_qc_freq(routing_name(frag) + '_well',
                                            frag.natom, wait=1)
            if err < 0:
                _bimol_preparation_failed(qc, routing_name(frag) + '_well',
                    f'Cannot read reactant frequencies for {frag.name}')
            if frag.freq and frag.freq[0] <= 0. and frag.freq[0] >= -20.:
                logger.warning(f'Found imaginary frequency {frag.freq[0]} for {frag.name}. It is flipped.')
                frag.freq[0] *= -1.
            elif frag.freq and frag.freq[0] < -20.:
                logger.error(f'Found imaginary frequency {frag.freq[0]} for {frag.name}.')
                raise SystemExit(1)
            if len(frag.freq) > 1 and frag.freq[1] <= 0:
                logger.error(f'Found two imaginary frequencies {frag.freq[1]} for {frag.name}.')
                raise SystemExit(1)
            # characterize again and look for differences
            frag.characterize()
            if frag.name != routing_name(frag):
                logger.error(f'Reactant {frag} optimized to a structure different from the input.')
                raise SystemExit(1)

        well0.energy = 0.
        well0.zpe = 0.
        well0.fragA = fragments['frag_a']  # update
        well0.fragB = fragments['frag_b']  # update
        well0.structure = [well0.fragA.structure, well0.fragB.structure]  # update, used in reactions
        for frag in fragments.values():
            err, frag.energy = qc.get_qc_energy(routing_name(frag) + '_well', 1)
            err, frag.zpe = qc.get_qc_zpe(routing_name(frag) + '_well', 1)
            well0.energy += frag.energy
            well0.zpe += frag.zpe

            frag_opt = Optimize(frag, par, qc, wait=1)
            frag_opt.do_optimization()
            if frag_opt.shigh == -999:
                logger.error(f'Error with high level optimization for {frag.name}.')
                raise SystemExit(1)
            from kinbot.bimol import load_selected_species_properties
            try:
                load_selected_species_properties(frag_opt, qc)
            except ValueError as exc:
                logger.error('%s', exc)
                raise SystemExit(1)

        well0.fragA = fragments['frag_a']  # update
        well0.fragB = fragments['frag_b']  # update
        well0.energy = 0.
        well0.zpe = 0.
        for frag in fragments.values():
            well0.energy += frag.energy
            well0.zpe += frag.zpe

        if par['reaction_search'] == 1:
            logger.info('\tStarting bimolecular reaction search...')
            rf = ReactionFinderBimol(well0, par, qc)
            rf.find_reactions()
            rg = ReactionGenerator(well0, par, qc, input_file)
            rg.generate()

    if par['me'] > 0:  # it will be 2 for kinbots when the mess file is needed but not run
        if par['bimol']:
            from kinbot.bimol_mess import BimolecularMESS
            if not par['reaction_search']:
                from kinbot.bimol_network import BimolecularNetwork
                BimolecularNetwork(well0, par).write_json()
            with open('bimol_network.json') as handle:
                mess = BimolecularMESS(par, json.load(handle))
        else:
            mess = MESS(par, well0)
        mess.write_input(qc)

    # Preserve the completed search even if the separate rate calculation fails.
    postprocess.create_summary_file(well0, qc, par)
    postprocess.createPESViewerInput(well0, qc, par)
    postprocess.creatMLInput(well0, qc, par)

    if par['me'] == 1 and par['me_code'] == 'mess':
        logger.info('Starting Master Equation calculations')
        mess.run()

    clean_files(diagnostic=True, qc=par['qc'])
    logger.info('KinBot finished.')
    try:
        print("Done!")
    except OSError:
        pass
    return


if __name__ == "__main__":
    main()
