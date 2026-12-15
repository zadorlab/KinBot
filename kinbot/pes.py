from kinbot.mess_mirrors import complete_mirror_channels, _POP, _EDGE, _PATH
from kinbot.mess_networks import _HEADER, split_model
from kinbot.mess_racemates import _KEYS, _ROUTE
from kinbot.species_routing import matches_name, expand_pes_names, apply_input_reference, mess_filename
from kinbot.species_routing import routing_name, connectivity_name, is_species_name, prepare_pes_directory, configured_result_identity
"""
This is the main class to run KinBot to explore
a full PES instead of only the reactions of one well
"""
import sys
import logging
import os
import re
import shlex
import stat
import shutil
import datetime
import time
import subprocess
import json
import itertools
from pathlib import Path
from dataclasses import dataclass
from typing import Any
import networkx as nx
import numpy as np
import getpass

from copy import deepcopy
from ase.db import connect
from kinbot.run_format import ensure_current_run
from kinbot.profiled_qc import validate_theory_restart
from kinbot.stereo_identity import log_input_stereochemistry, UnsupportedStereochemistry
from kinbot.stereo_routing import StereoRoutingError
from ase.atoms import Atoms

from kinbot import kb_path
from kinbot.exceptions import is_proton
from kinbot import constants
from kinbot.calculation import single_point_energy
from kinbot import license_message
from kinbot import pp_settings
from kinbot.parameters import Parameters
from kinbot.stationary_pt import StationaryPoint
from kinbot.fragments import Fragment
from kinbot.mess import MESS, finalize_mc_mess, mark_pst_route
from kinbot.reaction_path import read_summary_paths, compare_pathways, is_barrierless, h2_saddle_classes
from kinbot.uncertaintyAnalysis import UQ
from kinbot.config_log import config_log
from kinbot.molecular_symmetry import proper_rmsd
from kinbot.utils import queue_command
from kinbot.vrc_tst_surfaces import VRC_TST_Surface 


class PESInputError(ValueError):
    """A required well calculation or MESS input is incomplete or incompatible."""


def select_summary_reaction(reactions, candidate, stereopaths):
    """Keep the preferred route in each endpoint/path class; return discarded rows."""
    replace = []
    keep_candidate = True
    reactant, name, products, energy = candidate[:4]
    if not is_barrierless(name) and not stereopaths.get(name):
        raise ValueError(f'Missing reaction-path metadata for calculated saddle {name}.')
    for index, previous in enumerate(reactions):
        same_endpoints = ((reactant == previous[0] and sorted(products) == sorted(previous[2]))
                          or (products == [previous[0]] and previous[2] == [reactant]))
        if not same_endpoints:
            continue
        decision = compare_pathways(previous[1], stereopaths.get(previous[1]), previous[3],
                                    name, stereopaths.get(name), energy,
                                    candidate_complex=len(candidate) == 6)
        if decision == 'replace':
            replace.append(index)
        elif decision == 'keep':
            keep_candidate = False
    discarded = [reactions[index] for index in replace]
    reactions[:] = [row for index, row in enumerate(reactions) if index not in replace]
    if keep_candidate:
        reactions.append(candidate)
    else:
        discarded.append(candidate)
    return discarded


def remove_unused_complexes(discarded, reactions, wells, do_vdW, parent):
    """Remove only rejected complex names, preserving still-connected wells."""
    def complex_name(reaction):
        return reaction[1] + reaction[5].split('vdW')[1]

    used = {complex_name(row) for row in reactions if len(row) == 6}
    used.update(row[0] for row in reactions)
    used.update(p for row in reactions for p in row[2])
    for row in discarded:
        if len(row) != 6:
            continue
        name = complex_name(row)
        if name in used:
            continue
        if name in wells:
            index = wells.index(name)
            wells.pop(index)
            do_vdW.pop(index)
        parent.pop(name, None)
        for product, source in list(parent.items()):
            if source == name:
                remaining = [r for r in reactions if sorted(r[2]) == sorted(row[2])]
                parent[product] = (complex_name(remaining[0]) if remaining and len(remaining[0]) == 6
                                   else remaining[0][0] if remaining else row[0])


def main():
    try:
        return _main()
    except (StereoRoutingError, UnsupportedStereochemistry, PESInputError) as error:
        logging.getLogger('KinBot').error('KinBot stopped: %s', error)
        raise SystemExit(1) from None


def _main():
    if sys.version_info.major < 3:
        print(f'KinBot only runs with python 3.10 or higher. You have python {sys.version_info.major}.{sys.version_info.minor}. Bye!')
        sys.exit(-1)
    elif sys.version_info.minor < 10:
        print(f'KinBot only runs with python 3.10 or higher. You have python {sys.version_info.major}.{sys.version_info.minor}. Bye!')
        sys.exit(-1)

    try:
        input_file = sys.argv[1]
    except IndexError:
        print('To use the pes script, supply one argument being the input file!')
        sys.exit(-1)

    # TODO: write information about the arguments
    # change this to nice argument parsers with
    # dashes etc.
    no_kinbot = 0
    task = 'all'
    names = []
    if len(sys.argv) > 2:
        if sys.argv[2] == 'no-kinbot':
            no_kinbot = 1
        else:
            print('Only the no-kinbot argument is accepted in this case')
            sys.exit(-1)
    if len(sys.argv) > 3:
        # possible tasks are:
        # 1. all: This is the default showing all pathways
        # 2. lowestpath: show the lowest path between the species
        # corresponding to the names
        # 3. allpaths: show all paths between the species
        # corresponding to the names
        # 4. wells: show all reactions of one wells
        # corresponding to the names
        task = sys.argv[3]
        if task not in ['all', 'lowestpath', 'allpaths', 'wells']:
            print('The format is pes [input] [task] [names] and task should be one of "all", "lowestpath", "allpaths", or "wells".')
            sys.exit(-1)
        names = sys.argv[4:]

    ensure_current_run(create=not no_kinbot)

    # print the license message to the console
    print(license_message.message)
    global logger
    logger = config_log('KinBot', mode='pes')

    # initialize the parameters
    par = Parameters(input_file, show_warnings=True).par

    # set up the logging environment
    if par['verbose']:
        logger = config_log('KinBot', mode='pes', level='debug')

    msg = 'Starting the PES search at {}'.format(datetime.datetime.now())
    logger.info(msg)

    if par['bimol']:
        from kinbot.bimol import prepare_reactants
        well0 = prepare_reactants(par)
        if no_kinbot:
            ensure_current_run(routing_name(well0))
        write_bimolecular_input(input_file, well0, par)
    else:
        well0 = StationaryPoint('well0',
                                par['charge'],
                                par['mult'],
                                smiles=par['smiles'],
                                structure=par['structure'])
        well0.characterize()
        apply_input_reference(well0, par)
        log_input_stereochemistry(well0, par, logger)
        if no_kinbot:
            ensure_current_run(routing_name(well0))
        write_input(input_file, well0, par['barrier_threshold'], par['barrier_threshold_L2'], os.getcwd(), par['me'])

    # add the initial well to the chemids
    with open('chemids', 'w') as f:
        f.write(routing_name(well0) + '\n')

    # create a directory for the L3 single point calculations
    # directory has the name of the code, e.g., molpro
    try:
        os.mkdir(par['single_point_qc'])
    except OSError:
        pass

    # jobs that are running
    running = []
    # jobs that are finished
    finished = []
    # jobs that are waiting 
    waiting = []
    # list of all jobs
    jobs = []
    # dict of the pid's for all jobs
    pids = {}
    a = 0
    b = 0
    c = 0

    if 'none' not in par['keep_chemids']:
        par['keep_chemids'] = expand_pes_names(os.getcwd(), par['keep_chemids'])
        with open('chemids', 'w') as f:
            for keep in par['keep_chemids']:
                f.write(keep + '\n')
                write_input_keep(input_file, keep, os.getcwd())

    if 'none' in par['skip_chemids'] and 'none' in par['keep_chemids']:
        logger.info('No KinBot runs to be skipped.')
    if 'none' in par['keep_chemids']:
        logger.info('All valid explored KinBot runs are kept.')

    while 1:
        j = len(jobs)
        if j != a:
            logger.info('{0} {1} {2}'.format("len(jobs): ", j, "\n"))
        a = j
        with open('chemids', 'r') as f:
            jobs = f.read().split('\n')
            jobs = [ji for ji in jobs if ji != '']

        if len(jobs) > j:
            logger.info('Picked up new jobs: ' + ' '.join(jobs[j:]))

        k = len(running)
        l = len(finished)
        if b != k:
            logger.info('{0} {1} {2}'.format("len(running): ", len(running), "\n"))
        b = k
        if c != l:
            logger.info('{0} {1} {2}'.format("len(finished): ", len(finished), "\n"))
        c = l
        if len(finished) == len(jobs):
            time.sleep(2)
            if len(finished) == len(jobs):
                break

        while (len(running) < par['simultaneous_kinbot'] and
               len(running) + len(finished) < len(jobs)):
            # start a new job
            job = jobs[len(running) + len(finished)]
            kb = 1
            logger.info('Job: {}'.format(job))
            if matches_name(job, par['skip_chemids']) and 'none' not in par['skip_chemids']:
                kb = 0
            if not matches_name(job, par['keep_chemids']) and 'none' not in par['keep_chemids']:
                kb = 0 
            logger.info(f'kb: {kb} for {job}')
            if kb == 1:
                pid = 0
                if not no_kinbot:
                    pid = submit_job(job, par)  # kinbot is submitted here
                else:
                    validate_theory_restart(par, job)
                    get_wells(job)
                pids[job] = pid
                t = datetime.datetime.now()
                logger.info(f'Started job {job} at {t}. PID = {pid}')
                running.append(job)
            elif kb == 0:
                logger.info('Skipping KinBot for {}'.format(job))
                finished.append(job)
            else:
                logger.info('kb value not 0 or 1')

        # check if a thread is done
        for job in running:
            if not check_status(job, pids[job]):
                t = datetime.datetime.now()
                logger.info('Finished job {} at {}'.format(job, t))
                finished.append(job)
                if not no_kinbot:
                    # write a temporary pes file
                    # remove old xval and im_extent files
                    try:
                        os.remove('{}_xval.txt'.format(par['title']))
                    except OSError:
                        pass
                    try:
                        os.remove('{}_im_extent.txt'.format(par['title']))
                    except OSError:
                        pass
        # remove the finished threads
        for job in finished:
            if job in running:
                running.remove(job)
        if not no_kinbot:
            # write a summary of what is running and finished
            summary_lines = []
            summary_lines.append('Total\t\t{}'.format(len(jobs)))
            summary_lines.append('Running\t\t{}'.format(len(running)))
            summary_lines.append('Finished\t{}'.format(len(finished)))
            summary_lines.append('')
            summary_lines.append('Running:')
            for job in running:
                summary_lines.append('\t{}'.format(job))
            summary_lines.append('')
            summary_lines.append('Finished:')
            for job in finished:
                summary_lines.append('\t{}'.format(job))
            waiting = jobs[len(running) + len(finished):]
            summary_lines.append('')
            summary_lines.append('Waiting:')
            for job in waiting:
                summary_lines.append('\t{}'.format(job))
            with open('pes_summary.txt', 'w') as f:
                f.write('\n'.join(summary_lines) + '\n')
            time.sleep(1)

    if 'none' not in par['keep_chemids']:
        jobs = par['keep_chemids']
    # A skipped adduct was never searched, even if it also appears in the keep list.
    if par['bimol'] or 'none' in par['keep_chemids']:
        jobs = [job for job in jobs if not matches_name(job, par['skip_chemids'])]

    if not jobs:
        raise PESInputError('No wells remain after applying the requested species selection.')
    # A converged adduct can have a well energy before its reaction search finishes.
    required_summaries = jobs if par['bimol'] else jobs[:1]
    for job in required_summaries:
        if not os.path.isfile(f'{job}/summary_{job}.out'):
            raise PESInputError(f'Missing reaction summary for {job}. '
                                f'Inspect {job}/kinbot.log before rerunning PES.')
    if par['bimol']:
        # The initial pair has its own capture model. Ordinary PES reads wells
        # with scalar charge/spin and must not read that pair as one molecule.
        jobs = [job for job in jobs if job != routing_name(well0)]
        logger.info('Initial bimolecular network and rates remain in %s; '
                    'subsequent molecular reactions are processed separately.',
                    routing_name(well0))
        if jobs:
            saved = Parameters(os.path.join(jobs[0], jobs[0] + '.json')).par
            child_par = deepcopy(par)
            _molecular_profiles(child_par)
            for key in ('structure', 'smiles', 'charge', 'mult', 'stereo_reference',
                        'optical_population', 'barrier_threshold', 'barrier_threshold_L2'):
                child_par[key] = saved[key]
            postprocess(child_par, jobs, task, names, well0.mass, bimol_continuation=True)
    else:
        postprocess(par, jobs, task, names, well0.mass)
    # make molpro inputs for all keys above
    # place submission script in the directory for offline submission
    # read in the molpro energies for the keys in the above three dicts
    # for key in newdict.keys():
    #      print(key)
    # if all energies are there
    # do something like postprocess, but with new energies
    # postprocess_L3(saddle_zpe, well_zpe, prod_zpe, saddle_energy, well_energy, prod_energy, conn)

    # Notify user the search is done
    logger.info('PES search done!')
    try:
        print('PES search done!')
    except OSError:
        pass


def write_bimolecular_input(input_file, species, par):
    """Preserve two fragments for the first PES worker, unlike molecular children."""
    from kinbot.species_routing import same_species
    from kinbot.bimol import prepare_reactants
    from kinbot.stereo_routing import StereoRoutingError

    directory = prepare_pes_directory(os.getcwd(), species)
    filename = directory / (routing_name(species) + '.json')
    validate_theory_restart(par, directory)
    if filename.exists():
        previous = prepare_reactants(Parameters(filename).par)
        if (previous.mult != species.mult or any(
                old.charge != new.charge or old.mult != new.mult
                or not same_species(old, new)
                for old, new in zip((previous.fragA, previous.fragB),
                                    (species.fragA, species.fragB)))):
            raise StereoRoutingError(f'{filename}: the initial reactant pair changed.')
    parameters = deepcopy(par)
    parameters.update(title=routing_name(species), pes=1, input_file=str(input_file))
    if par['me'] in (1, 2):
        # Parameters has converted epsilon to inverse centimetres. Record
        # that unit so workers do not convert the collision energy again.
        parameters['epsilon_unit'] = 'cm-1'
    # This initial worker owns the bimolecular rate calculation. Descendant
    # wells retain ordinary PES's me=2 files for later network assembly.
    with open(filename, 'w') as handle:
        json.dump(parameters, handle, indent=4, sort_keys=True)


def add_well(input_file, parent, product, par, input_product=None):
    """Queue an optimized molecule using its energy to set the search limit.

    Existing reactions can retain their original starting geometry through
    input_product; associations use the final optimized geometry directly.
    """
    if not par.get('pes'):
        return False
    import fcntl

    name = routing_name(product)
    relative_energy = (product.energy + product.zpe - parent.energy
                       - parent.zpe) * constants.AUtoKCAL
    if par['barrier_threshold_L2'] and par['high_level']:
        threshold, threshold_l2 = None, par['barrier_threshold_L2'] - relative_energy
    else:
        threshold, threshold_l2 = par['barrier_threshold'] - relative_energy, None
    root = os.path.dirname(os.getcwd())
    # A bimolecular search and a molecular descendant can discover the same
    # molecule concurrently. Both must hold the existing list's lock until
    # its input has been prepared and its name appended.
    with open(os.path.join(root, 'chemids'), 'r+') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        jobs = handle.read().splitlines()
        if name in jobs:
            return False
        while True:
            try:
                write_input(input_file, input_product if input_product is not None else product,
                            threshold, threshold_l2, root, par['me'])
                handle.seek(0, os.SEEK_END)
                handle.write(name + '\n')
                handle.flush()
                break
            except IOError:
                time.sleep(1)
    logging.getLogger('KinBot').info(
        'Added molecule %s to the PES search (relative E + ZPE %.2f kcal/mol).',
        name, relative_energy)
    return True


def get_wells(job):
    """
    Add discovered molecules from reaction summaries and association records
    """
    ensure_current_run(job)
    try:
        summary = open(job + '/summary_' + job + '.out', 'r').readlines()
    except OSError:
        summary = []
    with open('chemids', 'r') as f:
        jobs = f.read().split('\n')
    jobs = [ji for ji in jobs if ji != '']

    new_wells = []
    for line in summary:
        if (line.startswith('SUCCESS') or line.startswith("HOMOLYTIC_SCISSION")):
            #Unpack the succesfull lines
            if 'vdW' not in line :
                success, ts_energy, reaction_name, *prod = line.split()
            elif 'vdW' in line : #Unpack differently when a vdW well is in line
                success, ts_energy, reaction_name, *prod, vdW_energy, vdW_direction = line.split()
            
            if (len(prod) == 1 and
                    prod[0] not in jobs and
                    prod[0] not in new_wells):
                new_wells.append(prod[0])
    # Association summaries have no saddle column. Read their actual product
    # states from the existing network instead of pretending they are TS rows.
    network_file = os.path.join(job, 'bimol_network.json')
    if os.path.isfile(network_file):
        from kinbot.stereo_routing import guard_pes_input
        with open(network_file) as handle:
            network = json.load(handle)
        nodes = {node['id']: node for node in network['nodes']}
        for association in network.get('associations', []):
            product = nodes[association['product']]
            if product['kind'] != 'well':
                # As for ordinary separated products, retain the complete
                # channel without launching a fragment-only PES search.
                continue
            data = product['stationary_point']
            point = StationaryPoint('association product', data['charge'], data['mult'],
                atom=data['atom'], geom=np.asarray(data['geometry']))
            point.characterize()
            scope = data['thermochemistry'].get('optical_population_scope') or {}
            apply_input_reference(point, dict(stereo_reference=scope.get('identity'),
                                             optical_population=scope.get('population', 'specified')))
            name = routing_name(point)
            filename = os.path.join(name, name + '.json')
            if not os.path.isfile(filename):
                logging.getLogger('KinBot').warning(
                    'Association product %s has no prepared PES input; rerun PES '
                    'without no-kinbot to prepare its reaction search.', name)
                continue
            ensure_current_run(name)
            parameters = Parameters(filename).par
            validate_theory_restart(parameters, name)
            guard_pes_input(point, filename)
            if name not in jobs and name not in new_wells:
                new_wells.append(name)
    if len(new_wells) > 0:
        with open('chemids', 'a') as f:
            f.write('\n'.join(new_wells) + '\n')
    

def postprocess(par, jobs, task, names, mass, *, bimol_continuation=False):
    """
    postprocess a pes search
    par: parameters of the search
    jobs: all of the kinbot jobs that were run
    temp: this is a temporary output file writing
    """
    for job in jobs:
        ensure_current_run(job)
        validate_theory_restart(par, job)
    batch_jobs = set()

    # Use the same conformer for the energy reference and the first MESS well.
    parent = {}
    rotor_references = {}
    reference = get_energy(
        jobs, jobs[0], 0, par['high_level'], conf=par['conformer_search'],
        rotor_scan=par['rotor_scan'], optical_population=par.get('optical_population', 'specified'),
        par=par, with_l3=True, batch_jobs=batch_jobs, well_sources=parent,
        rotor_references=rotor_references)
    base_energy, base_zpe, (l3done, base_l3energy) = reference
    # list of lists with four elements
    # 0. reactant chemid
    # 1. reaction name
    # 2. products chemid list
    # 3. reaction barrier height
    reactions = []
    stereopaths = {}
    network_warnings = []

    wells = []
    failedwells = []
    bimol_products = []

    #list of booleans, length is number of wells
    #True if the well is a vdW well
    do_vdW = []

    # read all the jobs
    for ji in jobs:
        try:
            with open(f"{ji}/summary_{ji}.out", newline='\n') as source:
                summary = source.readlines()
        except (OSError, UnicodeError) as error:
            if bimol_continuation:
                raise PESInputError(f'Could not read the reaction summary for {ji}: {error}') from error
            failedwells.append(ji)
            continue
        stereopaths.update(read_summary_paths(summary))
        replacements = {}
        site_labels = {}
        successful = {line.split()[2] for line in summary if line.startswith('SUCCESS ')}
        for line in summary:
            if line.startswith('# kinbot_h2_saddles '):
                _, _, proposal, label, *saddles = line.split()
                included = [name for name in saddles if name in successful
                            and not matches_name(name, par['skip_reactions'])]
                if included:
                    replacements[proposal] = included
                    site_labels[proposal] = label
        for saddle, sites in h2_saddle_classes(replacements, site_labels).items():
            stereopaths[saddle] = (stereopaths[saddle], sites)
        network_warnings.extend(f'! WARNING: {ji}: {line.removeprefix("# WARNING: ").strip()}'
                                for line in summary if line.startswith('# WARNING: '))
        # read the summary file from after corporate message
        for line in summary[5:]:
            if line.startswith("SUCCESS"):
                #Unpack the succesfull lines
                if 'vdW' not in line :
                    ts_energy, reaction_name, *products = line.split()[1:]
                elif 'vdW' in line : #Unpack differently when a vdW well is in line
                    ts_energy, reaction_name, *products, vdW_energy, vdW_direction = line.split()[1:]
                    vdW_well = f"{reaction_name}{vdW_direction.split('vdW')[1]}"
                if reaction_name in replacements or matches_name(reaction_name, par['skip_reactions']):
                    continue

                reactant = ji
                #products this is the chemid of the product
                if len(par['keep_chemids']) > 1:
                    if len(products) == 1 and products[0] not in par['keep_chemids']:
                        pass 
                # calculate the barrier based on the new energy base
                barrier = 0. - base_energy - base_zpe

                # overwrite energies with mp2 energy if needed
                if any([mm in reaction_name for mm in constants.mp2_list]) \
                       and not par['high_level'] \
                       and par['qc'] != 'fc':
                    mp2_energies = get_energy(jobs, jobs[0], 0, par['high_level'], 
                                              mp2=1, conf=par['conformer_search'], rotor_scan=par['rotor_scan'], optical_population=par.get('optical_population', 'specified'), par=par)
                    base_energy_mp2, base_zpe_mp2 = mp2_energies
                    barrier = 0. - base_energy_mp2 - base_zpe_mp2

                if is_barrierless(reaction_name):
                    # Assign the separated-product energy once the PES level is known.
                    barrier = None
                else:
                    ts_energy, ts_zpe = get_energy(jobs, reaction_name, 1, par['high_level'],
                                               conf=par['conformer_search'], rotor_scan=par['rotor_scan'], optical_population=par.get('optical_population', 'specified'), par=par)
                    barrier += ts_energy + ts_zpe
                    barrier *= constants.AUtoKCAL
                if reactant not in wells:
                    wells.append(reactant)
                    do_vdW.append(False)
                
                if len(products) == 1:
                    product = products[0]
                    if product not in wells:
                        wells.append(product)
                        do_vdW.append(False)
                else:
                    prod_name = '_'.join(sorted(products))
                    if 'vdW' in line:
                        if vdW_well not in wells:
                            wells.append(vdW_well)
                            do_vdW.append(True)
                            parent[vdW_well] = reactant
                            if prod_name not in parent:
                                parent[prod_name] = vdW_well
                    if prod_name not in bimol_products:
                        if prod_name not in parent:
                            parent[prod_name] = reactant
                        bimol_products.append('_'.join(sorted(products)))
                candidate = [reactant, reaction_name, products, barrier]
                if 'vdW' in line:
                    candidate.extend([vdW_energy, vdW_direction])
                discarded = select_summary_reaction(reactions, candidate, stereopaths)
                remove_unused_complexes(discarded, reactions, wells, do_vdW, parent)
                if candidate in reactions and len(candidate) == 6:
                    parent[prod_name] = vdW_well


        # copy the xyz files
        copy_from_kinbot(ji, 'xyz')
    # create a batch submission for all L3 jobs
    l3_differences = {}

    well_energies = {}
    well_l3energies = {}
    for index, well in enumerate(wells):
        energy, zpe, (status, l3energy) = reference if well == jobs[0] else get_energy(
            jobs, well, do_vdW[index], par['high_level'], conf=par['conformer_search'],
            rotor_scan=par['rotor_scan'], optical_population=par.get('optical_population', 'specified'),
            par=par, with_l3=True, batch_jobs=batch_jobs, well_sources=parent,
            rotor_references=rotor_references)
        well_energies[well] = ((energy + zpe) - (base_energy + base_zpe)) * constants.AUtoKCAL
        if not status:
            l3done = 0  # not all L3 calculations are done
        else:
            l3_differences[well] = (l3energy - energy) * constants.AUtoKCAL
            well_l3energies[well] = ((l3energy + zpe) - (base_l3energy + base_zpe)) * constants.AUtoKCAL
    prod_energies = {}
    prod_l3energies = {}
    direct = [r for r in reactions if is_barrierless(r[1])]
    # A filtered path can exclude the mirror saddle. Keep its PST option
    # until we know which reactions the user selected.
    if par['me'] and task == 'all':
        direct = _required_scissions(direct, reactions)
    pst_products = {'_'.join(sorted(r[2])) for r in direct}
    if not par.get('me_skip_vdW'):
        pst_products.update('_'.join(sorted(r[2])) for r in reactions if len(r) == 6)
    for prods in bimol_products:
        energy = 0. - (base_energy + base_zpe)
        l3energy = 0. - (base_l3energy + base_zpe)
        difference = 0.
        fragments = _fragment_energies(jobs, prods, par, parent, prods in pst_products, batch_jobs)
        for pr_energy, pr_zpe, (status, l3e) in fragments:
            energy += pr_energy + pr_zpe
            if not status:
                l3done = 0  # not all L3 calculations are done
            else:
                difference += l3e - pr_energy
                l3energy += l3e + pr_zpe
        l3_differences[prods] = difference * constants.AUtoKCAL
        prod_energies[prods] = energy * constants.AUtoKCAL
        prod_l3energies[prods] = l3energy * constants.AUtoKCAL

    ts_l3energies = {}
    for reac in reactions:
        if not is_barrierless(reac[1]):
            if len(reac) > 4:#vdW 
                vdW_well = f"{reac[1]}{reac[5].split('vdW')[1]}"
                reac[4] = well_energies[vdW_well]
            if not par['L3_calc']:
                continue
            energy, zpe, (status, l3energy) = get_energy(
                jobs, reac[1], 1, par['high_level'], conf=par['conformer_search'],
                par=par, with_l3=True, batch_jobs=batch_jobs)
            if not status:
                l3done = 0
            else:
                l3_differences[reac[1]] = (l3energy - energy) * constants.AUtoKCAL
                ts_l3energies[reac[1]] = ((l3energy + zpe) - (base_l3energy + base_zpe)) * constants.AUtoKCAL

    logger.info('l3done status {}'.format(l3done))
    if par['L3_calc'] and par['queuing'] != 'local':
        directory = Path(par['single_point_qc'])
        directory.mkdir(exist_ok=True)
        _write_l3_batch(directory, par['queuing'], batch_jobs)

    if l3done == 1 and par['L3_calc']:
        logger.info('Energies are updated to L3 in ME and PESViewer.')
        well_energies = well_l3energies
        prod_energies = prod_l3energies
        for reac in reactions:  # swap out the barrier
            if not is_barrierless(reac[1]):
                reac[3] = ts_l3energies[reac[1]]
            if len(reac) > 4: #vdW 
                vdW_well = f"{reac[1]}{reac[5].split('vdW')[1]}"
                reac[4] = well_l3energies[vdW_well]

        logger.info('L3 energies in kcal/mol, incl. ZPE')
        for well in wells:
            logger.info('{}   {:.2f}'.format(well, well_l3energies[well]))
        for prod in bimol_products:
            logger.info('{}   {:.2f}'.format(prod, prod_l3energies[prod]))
        for ts in ts_l3energies:
            logger.info('{}   {:.2f}'.format(ts, ts_l3energies[ts]))
    else:
        from kinbot.theory import calculation_label
        level = 'L2' if par['high_level'] else 'L1'
        logger.info(f'Energies used are at the {level} ({calculation_label(par)}) level of theory.')

        
    # if L3 was done and requested, everything below is done with that
    for reac in reactions:
        if is_barrierless(reac[1]):
            products = reac[2]
            if len(products) == 1:
                reac[3] = well_energies[products[0]]
            else:
                reac[3] = prod_energies['_'.join(sorted(products))]
    conn, bars = get_connectivity(wells, bimol_products, reactions)
    # filter according to tasks
    filtered_stpts = filter_stat_points(par, wells, bimol_products, reactions, conn,
                                        bars, well_energies, task, names, stereopaths)
    wells, products, reactions, highlight = filtered_stpts

    barrierless = []
    vdW = []
    rxns = []
    for rxn in reactions:
        if is_barrierless(rxn[1]):
            # in rxn: [reactant, reaction_name, products, barrier]
            barrierless.append([rxn[0], rxn[1], rxn[2], rxn[3]])
        elif len(rxn) > 4:  # vdW for now, find better condition latter?
            # in rxn: [reactant, reaction_name, products, barrier, vdW_energy, vdW_direction]
            vdW.append([rxn[0], rxn[1], rxn[2], rxn[3], rxn[4], rxn[5]])
        else:
            rxns.append([rxn[0], rxn[1], rxn[2], rxn[3]])

    # The PESViewer input is the primary deliverable of a PES run; write it
    # before any optional post-processing so that nothing downstream can
    # prevent it from appearing. Plotting itself is PESViewer's job.
    logger.info('Writing the PESViewer input (pesviewer.inp).')
    create_pesviewer_input(par,
                           wells,
                           products,
                           rxns,
                           barrierless,
                           vdW,
                           well_energies,
                           prod_energies,
                           highlight)

    logger.info('Writing rotdPy inputs for barrierless channels.')
    create_rotdpy_inputs(par,
                         barrierless,
                         vdW)

    if par['me'] and bimol_continuation and not wells:
        logger.info('No molecular reactions remain below the PES limits; no descendant '
                    'MESS calculation is needed. Initial bimolecular rates remain in '
                    'the reactant-pair directory.')
        os.makedirs('me', exist_ok=True)
        with open('me/mess_networks.json', 'w') as handle:
            json.dump([], handle)
    elif par['me']:
        logger.info('Writing the MESS input.')
        create_mess_input(par,
                          deepcopy(wells),
                          products,
                          deepcopy(rxns),
                          deepcopy(barrierless),
                          deepcopy(vdW),
                          well_energies,
                          prod_energies,
                          parent,
                          mass,
                          l3done, warnings=network_warnings, rotor_references=rotor_references,
                          well_directories=jobs)

    if par['L3_calc'] and par['single_point_qc'].lower() == 'molpro':
        if l3done and par['high_level']:
            check_l3_l2(l3_differences)
        if Path('molpro').is_dir():
            t1_analysis(par['single_point_key'])


def filter_stat_points(par, wells, products, reactions, conn, bars, well_energies, task,
           names, stereopaths=None):
    """Filter the wells, products and reactions according to their task and name."""
    # list of reactions to highlight
    highlight = []
    # 1. all: This is the default showing all pathways
    # 2. lowestpath: show the lowest path between the species
    # corresponding to the names
    # 3. allpaths: show all paths between the species
    # corresponding to the names
    # 4. wells: show all reactions of one wells
    # corresponding to the names
    # 5. temperature
    # 6. threshold_reapply: apply the barrier threshold
    # cutoff at the highest level that was done

    # filter the reactions according to the task
    if task == 'all':
        filtered_reactions = reactions
    elif task == 'lowestpath':
        all_rxns = get_all_pathways(wells, products, reactions, names, conn)
        # this is the maximum energy along the minimun energy pathway
        min_energy = None
        min_rxn = None
        for rxn_list in all_rxns:
            barriers = [ri[3] for ri in rxn_list]
            if min_energy is None:
                min_energy = max(barriers)
                min_rxn = rxn_list
            else:
                if max(barriers) < min_energy:
                    min_energy = max(barriers)
                    min_rxn = rxn_list
        filtered_reactions = list(min_rxn)
        # Select the network route as before, then retain its independently
        # classified parallel channels. Their different TS energies belong in
        # the final MESS Union, even though only one won the minimax search.
        paths = stereopaths or {}
        def species_pair(rxn):
            return frozenset((rxn[0], '_'.join(sorted(rxn[2]))))
        def keep_parallel(rxn):
            return paths.get(rxn[1]) is not None or 'h2_elim_barrierless' in rxn[1]
        selected_edges = {species_pair(rxn) for rxn in filtered_reactions if keep_parallel(rxn)}
        selected_names = {rxn[1] for rxn in filtered_reactions}
        for rxn in reactions:
            if (rxn[1] not in selected_names and keep_parallel(rxn)
                    and species_pair(rxn) in selected_edges):
                filtered_reactions.append(rxn)
                selected_names.add(rxn[1])
    elif task == 'allpaths':
        all_rxns = get_all_pathways(wells, products, reactions, names, conn)
        filtered_reactions = []
        for rxnlist in all_rxns:
            for rxn in rxnlist:
                new = 1
                for r in filtered_reactions:
                    if r[1] == rxn[1]:
                        new = 0
                if new:
                    filtered_reactions.append(rxn)
        # this is the maximum energy along the minimun energy pathway
        min_energy = None
        min_rxn = None
        for rxn_list in all_rxns:
            barriers = [ri[3] for ri in rxn_list]
            if min_energy is None:
                min_energy = max(barriers)
                min_rxn = rxn_list
            else:
                if max(barriers) < min_energy:
                    min_energy = max(barriers)
                    min_rxn = rxn_list
        for rxn in min_rxn:
            highlight.append(rxn[1])
    elif task == 'well':
        if len(names) == 1:
            filtered_reactions = []
            for rxn in reactions:
                prod_name = '_'.join(sorted(rxn[2]))
                if names[0] == rxn[0] or names[0] == prod_name:
                    filtered_reactions.append(rxn)
        else:
            logger.error('Only one name should be given for a well filter')
            logger.error('Received: ' + ' '.join(names))
            sys.exit(-1)
    elif task == 'temperature':
        if len(names) == 1:
            try:
                # read the temperature
                temperature = float(names[0])
            except ValueError:
                logger.error('A float is needed for a temperature filter')
                logger.error('Received: ' + ' '.join(names))
                sys.exit(-1)
            filtered_reactions = []
            # iterate the wells
            wells, filtered_reactions = filter_boltzmann(wells[0],
                                                         [wells[0]],
                                                         reactions,
                                                         filtered_reactions,
                                                         well_energies,
                                                         temperature)
        else:
            logger.error('Only one argument should be given for a temperature filter')
            logger.error('Received: ' + ' '.join(names))
            sys.exit(-1)
    elif task == 'l2threshold':
        filtered_reactions = []
        for rxn in reactions:
            if rxn[3] < par['barrier_threshold']:
                filtered_reactions.append(rxn)
    else:
        logger.error('Could not recognize task ' + task)
        sys.exit(-1)

    # filter the wells
    filtered_wells = []
    for well in wells:
        for rxn in filtered_reactions:
            prod_name = '_'.join(sorted(rxn[2]))
            if well == rxn[0] or well == prod_name:
                if well not in filtered_wells:
                    filtered_wells.append(well)
            if "IRC" in well and (len(rxn) == 6):
                vdW_name = f"{rxn[1]}{rxn[5].split('vdW')[1]}"
                if well == vdW_name:
                    if well not in filtered_wells:
                        filtered_wells.append(well)

    # filter the products
    filtered_products = []
    for prod in products:
        for rxn in filtered_reactions:
            prod_name = '_'.join(sorted(rxn[2]))
            if prod == prod_name:
                if prod not in filtered_products:
                    filtered_products.append(prod)

    return filtered_wells, filtered_products, filtered_reactions, highlight


def filter_boltzmann(well, wells, reactions, filtered_reactions,
                     well_energies, temperature):
    """
    Filter the reactions based on branching fractions at a given temperature
    """
    well_energy = well_energies[well]
    # all the reactions that include this well
    one_well_rxns = []
    # iterate all reactions
    for rxn in reactions:
        # check if this reactions belongs to the current well
        if rxn[0] == well or rxn[2][0] == well:
            one_well_rxns.append(rxn)
    # list containing the branching fractions for this well
    branching = []
    for rxn in one_well_rxns:
        # calculate the boltzmann factor
        value = np.exp(-(rxn[3] - well_energy) * 1000 / 1.9872036 / temperature)
        branching.append(value)
    # calculate the actual branching fractions
    br_sum = sum(branching)
    branching = np.array(branching) / br_sum
    for i, rxn in enumerate(one_well_rxns):
        # only add a reaction if the branching fraction is below 1%
        if branching[i] > 0.01:
            new = 1
            for r in filtered_reactions:
                if r[1] == rxn[1]:
                    new = 0
            if new:
                filtered_reactions.append(rxn)
                if not rxn[0] in wells:
                    wells.append(rxn[0])
                    wells, filtered_reactions = filter_boltzmann(rxn[0],
                                                                 wells,
                                                                 reactions,
                                                                 filtered_reactions,
                                                                 well_energies,
                                                                 temperature)
                if len(rxn[2]) == 1:
                    if not rxn[2][0] in wells:
                        wells.append(rxn[2][0])
                        wells, filtered_reactions = filter_boltzmann(rxn[2][0],
                                                                     wells,
                                                                     reactions,
                                                                     filtered_reactions,
                                                                     well_energies,
                                                                     temperature)
    return wells, filtered_reactions


def get_connectivity(wells, products, reactions):
    """
    Create two matrices:
    conn: connectivity (1 or 0) between each pair of stationary points
    bars: barrier height between each pair of stationary points
          0 if not connected
    """
    conn = np.zeros((len(wells) + len(products), len(wells) + len(products)), dtype=int)
    bars = np.zeros((len(wells) + len(products), len(wells) + len(products)))
    for rxn in reactions:
        reac_name = rxn[0]
        prod_name = '_'.join(sorted(rxn[2]))
        i = get_index(wells, products, reac_name)
        j = get_index(wells, products, prod_name)
        barrier = min(bars[i][j], rxn[3]) if conn[i][j] else rxn[3]
        conn[i][j] = 1
        conn[j][i] = 1
        bars[i][j] = barrier
        bars[j][i] = barrier
    return conn, bars


def get_all_pathways(wells, products, reactions, names, conn):
    """
    Get all the pathways in which all intermediate species
    are wells and not bimolecular products
    """
    if len(names) == 2:
        # the maximum length between two stationary points
        # is the number of wells+2
        max_length = 5
        n_mol = len(wells) + len(products)
        start = get_index(wells, products, names[0])
        end = get_index(wells, products, names[1])
        # make a graph out of the connectivity
        # nodes of the graph
        nodes = [i for i in range(n_mol)]
        G = nx.Graph()
        G.add_nodes_from(nodes)
        # add the edges of the graph
        for i, ci in enumerate(conn):
            for j, cij in enumerate(ci):
                if cij > 0:
                    G.add_edge(i, j)
        # list of reaction lists for each pathway
        paths = nx.all_simple_paths(G, start, end, cutoff=max_length)
        rxns = []
        for path in paths:
            if is_pathway(wells, products, path, names):
                # Preserve parallel stereochemical routes along each graph edge.
                choices = [[rxn for rxn in reactions if
                            {rxn[0], '_'.join(sorted(rxn[2]))} ==
                            {get_name(wells, products, i), get_name(wells, products, j)}]
                           for i, j in zip(path[:-1], path[1:])]
                rxns.extend(list(route) for route in itertools.product(*choices))
        return rxns
    else:
        logger.error('Cannot find a lowest path if the number of species is not 2')
        logger.error('Found species: ' + ' '.join(names))


def get_index(wells, products, name):
    try:
        i = wells.index(name)
    except ValueError:
        try:
            i = products.index(name) + len(wells)
        except ValueError:
            logger.error('Could not find reactant ' + name)
            sys.exit(-1)
    return i


def get_name(wells, products, i):
    if i < len(wells):
        name = wells[i]
    else:
        name = products[i - len(wells)]
    return name


def get_pathway(wells, products, reactions, ins, names):
    """
    Return the list of reactions between the species in
    the names, according to the instance ins
    """
    # list of reactions
    rxns = []
    for index, i in enumerate(ins[:-1]):
        j = ins[index + 1]
        rxns.append(get_reaction(wells, products, reactions, i, j))
    return rxns


def get_reaction(wells, products, reactions, i, j):
    """
    method to get a reaction in the reactions list
    according to the indices i and j which correspond
    to the index in wells or products
    """
    name_1 = get_name(wells, products, i)
    name_2 = get_name(wells, products, j)
    for rxn in reactions:
        reac_name = rxn[0]
        prod_name = '_'.join(sorted(rxn[2]))
        if ((name_1 == reac_name and name_2 == prod_name) or
                (name_2 == reac_name and name_1 == prod_name)):
            return rxn
    return None


def is_pathway(wells, products, ins, names):
    """
    Method to check if the instance ins
    corresponds to a pathway between the species
    in the names list
    """
    # check of all intermediate species are wells
    if all([insi < len(wells) for insi in ins[1:-1]]):
        name_1 = get_name(wells, products, ins[0])
        name_2 = get_name(wells, products, ins[-1])
        # check if the names correspond
        if ((name_1 == names[0] and name_2 == names[1]) or
                (name_2 == names[0] and name_1 == names[1])):
            return 1
    return 0


def copy_from_kinbot(well, dirname):
    files = os.listdir(f'{well}/{dirname}')
    if not os.path.exists(dirname):
        os.mkdir(dirname)
    for f in files:
        target = os.path.join(dirname, f)
        # L3 jobs can also be running in the main PES directory.
        if os.path.exists(target) and (f.endswith('.out') or (
                dirname == 'gauss' and f.endswith('.log')) or (
                dirname == 'orca' and f.endswith('_property.txt'))):
            continue
        try:
            shutil.copy(os.path.join(well, dirname, f), target)
        except OSError:
            continue


def get_rxn(prods, rxns):
    for rxn in rxns:
        if prods == '_'.join(sorted(rxn[2])):
            return rxn


def create_short_names(wells, products, reactions, barrierless, vdW):
    """
    Create a short name for all the wells, all the
    bimolecular products and all the transition states
    """
    # short names of the wells
    # key: chemid
    # value: short name
    well_short = {}
    # short names of the products
    # key: sorted chemids with underscore
    # value: short name
    pr_short = {}
    # short names of the fragments
    # key: chemid
    # value: short name
    fr_short = {}
    # short name of the ts's
    # key: reaction name (chemid, type and instance)
    # value: short name
    ts_short = {}
    # short name of the barrierless reactions
    # key: reaction number
    # value: reaction number
    nobar_short = {}
    for well in wells:
        if well not in well_short:
            short_name = 'w_' + str(len(well_short) + 1)
            well_short[well] = short_name

    for prod in products:
        if prod not in pr_short:
            short_name = 'pr_' + str(len(pr_short) + 1)
            pr_short[prod] = short_name
        for frag in prod.split('_'):
            if frag not in fr_short:
                short_name = 'fr_' + str(len(fr_short) + 1)
                fr_short[frag] = short_name

    for rxn in reactions:
        if rxn[1] not in ts_short:
            short_name = 'rxn_' + str(len(ts_short) + 1)
            ts_short[rxn[1]] = short_name

    n = 1
    for rxn in barrierless:
        nobar_name = 'nobar_' + str(n)
        key = rxn[0] + '_' + '_'.join(sorted(rxn[2]))
        nobar_short[key] = nobar_name
        n = n + 1
    
    for vdw in vdW:
        if f"{vdw[1]}{vdw[5].split('vdW')[1]}" not in well_short:
            short_name = 'w_' + str(len(well_short) + 1)
            well_short[f"{vdw[1]}{vdw[5].split('vdW')[1]}"] = short_name
        nobar_name = 'nobar_' + str(n)
        key = vdw[1] + vdw[5].split('vdW')[1] + '_' + '_'.join(sorted(vdw[2]))
        nobar_short[key] = nobar_name
        n = n + 1
        

    return well_short, pr_short, fr_short, ts_short, nobar_short


def _missing_mess_file(directory, name, count, kind, need_pst=False):
    """Return the first missing or incomplete sample of a worker's model."""
    for index in range(count):
        filename = mess_filename(name, index) if kind == 'Bimolecular' else f'{name}_{index:04d}.mess'
        path = Path(directory) / filename
        try:
            text = path.read_text()
        except (OSError, UnicodeError):
            return path
        headers = list(_HEADER.finditer(text))
        if not headers or headers[0][1] != kind:
            return path
        if kind in ('Well', 'Barrier') and ('{zeroenergy}' not in text
                or not text.rstrip().splitlines()[-1].strip().startswith('End')):
            return path
        if kind == 'Bimolecular' and len(name.split('_')) == 2:
            pair = text[:headers[1].start()] if len(headers) > 1 else text
            if '{ground_energy}' not in pair or any(
                    f'{{fr_name_{fr}}}' not in pair for fr in name.split('_')):
                return path
            if need_pst:
                if len(headers) != 2 or headers[1][1] != 'Barrier':
                    return path
                pst = text[headers[1].start():]
                if any(key not in pst for key in ('{blessname}', '{wellname}', '{prodname}',
                                                  'Core PhaseSpaceTheory', '{ground_energy}', 'End ! RRHO')):
                    return path
    return None


def _mess_source(energies, name, count, kind, need_pst=False):
    """Prefer the lowest E + ZPE for which the worker wrote every MESS sample."""
    ordered = sorted(energies, key=energies.get)
    for directory in ordered:
        missing = _missing_mess_file(directory, name, count, kind, need_pst)
        if missing is None:
            if directory != ordered[0]:
                delta = (energies[directory] - energies[ordered[0]]) * constants.AUtoKCAL
                logger.warning('%s: using the complete MESS model in %s, %.3f kcal/mol '
                               'above the lowest saved energy including ZPE.', name, directory, delta)
            return directory
        logger.debug('Missing or incomplete MESS model at %s.', missing)
    return None


def _required_scissions(direct, reactions):
    """Exclude hom_sci estimates replaced by a retained mirror saddle in MESS.

    Waiting for mirror completion would require a PST block from the fragment
    worker even when the final rate uses only the saddle. Match both sides of
    the reflection together. R → P and S → P need not be mirror reactions.
    """
    parents = {connectivity_name(r[0]) for r in direct if 'hom_sci' in r[1]}
    if not parents:
        return direct
    mirrored = set()
    for reaction in reactions:
        well, name, fragments = reaction[:3]
        if (len(fragments) != 2 or is_barrierless(name)
                or connectivity_name(well) not in parents):
            continue
        product = '_'.join(sorted(fragments))
        try:
            # UQ changes energies and frequencies, never the stereochemistry.
            saddle = (Path(well) / f'{name}_0000.mess').read_text()
            route = _ROUTE.search(saddle) or _EDGE.search(saddle)
            if not route or route[1] != well or not _PATH.search(saddle):
                continue
            if len(reaction) == 6:
                # The saddle leads to an IRC complex. Compare the separated
                # fragments, while retaining the complex's own PST exit.
                pair = (Path(well) / mess_filename(product, 0)).read_text()
                keys = _KEYS.search(pair) or _POP.search(pair)
                if keys and keys[1] == product:
                    mirrored.add((route[2], keys[2]))
            elif route[3] == product:
                mirrored.add((route[2], route[4]))
        except (OSError, UnicodeError):
            # Leave incomplete models to the usual MESS input checks.
            continue
    return [r for r in direct if 'hom_sci' not in r[1]
            or (r[0], '_'.join(sorted(r[2]))) not in mirrored]


def _pst_routes(barrierless, complexes, min_vdW):
    """Keep one PST exit per originating well and separated pair."""
    routes = {}
    for reaction in itertools.chain(barrierless, complexes):
        reactant, name, fragments = reaction[:3]
        product = '_'.join(sorted(fragments))
        if len(reaction) == 6:
            label = name + reaction[5].split('vdW')[1]
            well = min_vdW[label]
            family = 'vdW'
        else:
            label = well = reactant
            family = 'h2_elim_barrierless' if 'h2_elim_barrierless' in name else 'hom_sci'
        routes.setdefault(product, {}).setdefault(well, (label, family, reactant))
    return routes


def _pst_for_reactant(block, family, reactant):
    # A different worker can supply the preferred fragment conformers. The
    # loose TS still has the spin multiplicity of the dissociating molecule
    # (last digit of its connectivity ID), for every MC-TST combination.
    if is_species_name(reactant):
        mult = connectivity_name(reactant)[-1]
        block = re.sub(r'(ElectronicLevels\[1/cm\]\s+1\s+0\.\s+)\d+',
                       lambda match: match[1] + mult, block)
    return mark_pst_route(block, family)


def create_mess_input(par, wells, products, reactions, barrierless, vdW,
                      well_energies, prod_energies, parent, mass, l3done, warnings=(), *,
                      rotor_references=None, well_directories=()):
    """Assemble the selected wells, products and reactions at one energy level.

    parent[product] supplies both fragment models and any required PST
    barrier from the worker selected for prod_energies[product]. MC-TST
    conformers retain their energy differences from the selected structure.
    """

    barrierless = _required_scissions(barrierless, itertools.chain(reactions, vdW))
    min_vdW = find_min_vdW(vdW, well_energies)
    selected_wells = [well for well in wells if min_vdW.get(well, well) == well]
    skip_complexes = bool(par.get('me_skip_vdW', 0))
    wells = [well for well in selected_wells if not (skip_complexes and well in min_vdW)]
    exported_vdW = [] if skip_complexes else vdW
    # Keep the same selected complex as the tunneling reference in both models.
    complex_references = {}
    reactions = deepcopy(reactions)

    logger.info(f"uq value: {par['uq']}")
    for vdw in vdW:
        vdw_name = f"{vdw[1]}{vdw[5].split('vdW')[1]}"
        complex_references[vdw[1]] = min_vdW[vdw_name]
        targets = list(vdw[2]) if skip_complexes else [min_vdW[vdw_name]]
        vdW_well_reac = [vdw[0], vdw[1], targets, vdw[3]]
        if vdW_well_reac not in reactions:
            reactions.append(vdW_well_reac)
    # An interrupted worker can leave sample 0000 but no later samples.
    # Check the entire requested set before writing any solver inputs.
    routes = _pst_routes(barrierless, exported_vdW, min_vdW)
    required = [(parent[well], well, 'Well') for well in wells]
    required.extend((rxn[0], rxn[1], 'Barrier') for rxn in reactions if rxn[0] != rxn[2][0])
    product_sources = {}
    for prod in products:
        source = parent[prod]
        if source is None:
            logger.error('No worker has both fragment energies and a complete MESS '
                         'model for %s. Skipping MESS.', prod)
            return
        product_sources[prod] = parent[source] if 'IRC' in source else source
        required.append((product_sources[prod], prod, 'Bimolecular'))
    for directory, name, kind in required:
        missing = _missing_mess_file(directory, name, par['uq_n'], kind, name in routes)
        if missing is not None:
            logger.error('Missing or incomplete MESS model at %s. Skipping MESS.', missing)
            return
    # A replacement rotor model must also be complete for every UQ sample.
    rotor_sources = {
        well: [directory for directory in well_directories
               if _missing_mess_file(directory, well, par['uq_n'], 'Well') is None]
        for well in wells if rotor_references and well in rotor_references
    }
    short_names = create_short_names(wells, products, reactions, barrierless, exported_vdW)
    well_short, pr_short, fr_short, ts_short, nobar_short = short_names

    # list of the strings to write to mess input file
    s = []

    # Create the header block for MESS
    frame = '######################\n' 
    divider = '! ****************************************\n'
    
    dummy = StationaryPoint('dummy',
                            par['charge'],
                            par['mult'],
                            smiles=par['smiles'],
                            structure=par['structure'])

    mess = MESS(par, dummy)
    uq = UQ(par)

    if l3done:
        lot = 'L3'
    else:
        lot = mess.calculation_label()

    header_file = f'{kb_path}/tpl/mess_header.tpl'
    with open(header_file) as f:
        tpl = f.read()

    for uq_iter in range(par['uq_n']):
        mess_iter = "{0:04d}".format(uq_iter)

        e_well = par['epsilon'] * uq.calc_factor('epsilon', uq_iter)
        s_well = par['sigma'] * uq.calc_factor('sigma', uq_iter)
        enrelfact = par['EnergyRelaxationFactor'] * uq.calc_factor('enrelfact', uq_iter)
        enrelpow = par['EnergyRelaxationPower'] * uq.calc_factor('enrelpow', uq_iter)

        header = tpl.format(TemperatureList=' '.join([str(ti) for ti in par['TemperatureList']]),
                            PressureList=' '.join([str(pi) for pi in par['PressureList']]),
                            EnergyStepOverTemperature=par['EnergyStepOverTemperature'],
                            ExcessEnergyOverTemperature=par['ExcessEnergyOverTemperature'],
                            ModelEnergyLimit=par['ModelEnergyLimit'],
                            CalculationMethod=par['CalculationMethod'],
                            ChemicalEigenvalueMax=par['ChemicalEigenvalueMax'],
                            Reactant=well_short[wells[0]],
                            EnergyRelaxationFactor=round(enrelfact, 2),
                            EnergyRelaxationPower=round(enrelpow, 2),
                            EnergyRelaxationExponentCutoff=par['EnergyRelaxationExponentCutoff'],
                            e_coll=round(constants.epsilon[par['collider']], 2),
                            s_coll=constants.sigma[par['collider']],
                            m_coll=constants.mass[par['collider']],
                            e_well=round(e_well, 2),
                            s_well=round(s_well, 2),
                            m_well=mass,
                            LevelOfTheory=lot
                            )

        s = []  # mess string after header

        well_energies_current = deepcopy(well_energies)
        prod_energies_current = deepcopy(prod_energies)
            
        # write the wells
        s.append(frame + '# WELLS\n' + frame)
        for well in selected_wells:
            energy = well_energies[well] + uq.calc_factor('energy', uq_iter)
            well_energies_current[well] = energy
            # Retain UQ shifts and random-draw order for omitted complexes.
            if well not in wells:
                continue
            name = well_short[well] + ' ! ' + well
            path = Path(parent[well]) / f'{well}_{mess_iter}.mess'
            block = path.read_text()
            if rotor_references and well in rotor_references:
                from kinbot.well_rotors import select_pes_rotor
                block, correction = select_pes_rotor(block, path.name, rotor_sources[well],
                    rotor_references[well], use_l3=l3done and par['L3_calc'])
                energy += correction * constants.AUtoKCAL
                well_energies_current[well] = energy
            s.append(block.format(name=name, zeroenergy=round(energy, 2)))
            s.append(divider)

        # write the products and barrierless reactions
        s.append(frame + '# BIMOLECULAR PRODUCTS\n' + frame)
        for prod in products:
            energy = prod_energies[prod] + uq.calc_factor('energy', uq_iter)
            prod_energies_current[prod] = energy
            path = Path(product_sources[prod]) / mess_filename(prod, uq_iter)
            _, blocks, _ = split_model(path.read_text() + '\nEnd ! end kinetics\n')
            fragments = blocks[0]
            fr_names = {f'fr_name_{fr}': fr_short[fr] + ' ! ' + fr for fr in prod.split('_')}
            s.append(fragments.format(name=pr_short[prod] + ' ! ' + prod,
                                      ground_energy=round(energy, 2), **fr_names))
            # A saved pair may also contain a loose barrier. Emit it only for
            # retained PST connections, using the same pair for all of them.
            for well, (label, family, reactant) in routes.get(prod, {}).items():
                pst = _pst_for_reactant(blocks[1], family, reactant)
                s.append(pst.format(blessname=nobar_short[f'{label}_{prod}'],
                                    wellname=well_short[well], prodname=pr_short[prod],
                                    ground_energy=round(energy, 2)))
            s.append(divider)

        # write the barrier
        s.append(frame + '# BARRIERS\n' + frame)
        _, population_blocks, _ = split_model('\n'.join(s) + '\nEnd ! end kinetics\n')
        population_models = {_HEADER.search(block)[2].split()[0]: block
                             for block in population_blocks
                             if _HEADER.search(block)[1] != 'Barrier'}
        barrier_blocks = []
        for rxn in reactions:
            if rxn[0] == rxn[2][0]:  # Avoid writing identity reactions.
                continue
            with open("reactionList.log", 'a') as f:
                f.write(f'rxn\n')
            name = [ts_short[rxn[1]]]
            name.append(well_short[rxn[0]])
            if len(rxn[2]) == 1:
                name.append(well_short[rxn[2][0]])
            else:
                name.append(pr_short['_'.join(sorted(rxn[2]))])
            name.append('!')
            name.append(rxn[1])
            energy = rxn[3] + uq.calc_factor('barrier', uq_iter)
            welldepth1 = energy - well_energies_current[rxn[0]] 
            if welldepth1 < 0 and par['correct_submerged'] == 1 and not par['multi_conf_tst']:  # submerged, not allowed in MESS
                # tunneling block for submerged is cleaned later
                energy = well_energies_current[rxn[0]]
                logger.warning(f'Submerged barrier corrected for {name}')
            if len(rxn[2]) == 1:
                welldepth2 = energy - well_energies_current[rxn[2][0]] 
                if welldepth2 < 0 and par['correct_submerged'] == 1 and not par['multi_conf_tst']:  # submerged, not allowed in MESS
                    energy = well_energies_current[rxn[2][0]]
                    logger.warning(f'Submerged barrier corrected for {name}')
            if rxn[1] in complex_references:
                right_energy = well_energies_current[complex_references[rxn[1]]]
            else:
                right_energy = (well_energies_current[rxn[2][0]] if len(rxn[2]) == 1
                                else prod_energies_current['_'.join(sorted(rxn[2]))])
            # Recompute both depths after any representative correction.
            welldepth1 = energy - well_energies_current[rxn[0]]
            welldepth2 = energy - right_energy
            cutoff = min(welldepth1, welldepth2)
            with open(rxn[0] + '/' + rxn[1] + '_' + mess_iter + '.mess') as f:
                barrier = f.read().format(name=' '.join(name),
                         zeroenergy=round(energy, 2),
                         cutoff=round(cutoff, 2),
                         welldepth1=round(welldepth1, 2),
                         welldepth2=round(welldepth2, 2),
                         )
            if rxn[1] in complex_references:
                target = population_models[name[2]]
                # Workers describe their IRC complex. Final assembly can use
                # another selected complex or the separated fragments instead.
                for route, population, label in (
                        (_EDGE, _POP, 'kinbot_mirror_endpoints'),
                        (_ROUTE, _KEYS, 'kinbot_racemic_route')):
                    if route.search(barrier):
                        pair = population.search(target)
                        if pair is None:
                            raise ValueError(f'{rxn[1]}: missing product stereoisomer metadata')
                        barrier = route.sub(lambda match: '! ' + label + ' ' +
                                            ' '.join(match.groups()[:2] + pair.groups()), barrier)
                if skip_complexes:
                    barrier = ('! me_skip_vdW=1: complex and its exit omitted; '
                               'inner-TS tunneling depths retain the selected complex reference.\n'
                               + barrier)
            barrier_blocks.append(barrier)
        for barrier in barrier_blocks:
            s.append(barrier)
            s.append('!****************************************')
        s.append(divider)
        s.append('End ! end kinetics\n')

        if not os.path.exists('me'):
            os.mkdir('me')

        contents = complete_mirror_channels(''.join(line + '\n' for line in warnings) + header + '\n'.join(s))
        # Resolve MC offsets and check the final bound-well energies after
        # mirror-model replacement. Separated fragments are not a well floor.
        contents = finalize_mc_mess(contents, par['correct_submerged'])
        with open(f'me/mess_{mess_iter}.inp', 'w') as f:
            f.write(contents)

        from kinbot.mess_networks import write_network_inputs
        write_network_inputs(mess, contents, uq_iter)

        #uq.format_uqtk_data() 
    if par['me']:
        mess.run()
    return


def create_rotdpy_inputs(par, bless, vdW) -> None:
    """
    Function that creates an input file for rotdPy.
    barrierless and vdW are lists of reactions.
    barrierless reactions:
    [reactant, reaction_name, products, barrier]
    vdW reactions:
    [reactant, reaction_name, products, barrier, vdW_energy, vdW_direction]
    """

    folder = "rotdPy"
    if not os.path.exists(folder):
        # Create a new directory because it does not exist
        os.makedirs(folder)
    # Avoids modifying barrierless outside of the function
    barrierless = list(bless)

    # format the vdW reactions to be added to the barrierless list.
    for reac in vdW:
        reactant, reaction_name, products, barrier, vdW_energy, vdW_direction = reac
        # reaction_name = f"{reaction_name}{vdW_direction.split('vdW')[1]}"
        barrier = vdW_energy
        barrierless.append([reactant, reaction_name, products, barrier])

    for index, reac in enumerate(barrierless):
        reactant, reac_name, products, barrier = reac
        selected = lambda settings: matches_name(
            reac_name, settings.get(reactant, settings.get(connectivity_name(reactant), [])))
        if not selected(par['vrc_tst_scan']) and not selected(par['vrc_tst_noscan']):
            continue
        if selected(par['vrc_tst_noscan']):
            noscan = True
        else:
            noscan = False
        logger.info(f"Creating rotdPy input for reaction {reac_name}")
        if len(products) != 2:
            logger.warning("The creation of rotdPy inputs requires bimolecular products.")
            logger.warning(f"Skiping rotdPy input creation for reac {reac_name}.")
            raise KeyError(f'{reac_name} is not a bimolecular process.')

        json_file = f"{reactant}/vrctst/corr_{reac_name}.json"
        if not os.path.isfile(json_file):
            logger.warning(f"Results of scan for 1D correction not found for rotdPy job {reac_name}")
            raise KeyError(f"Results of scan for 1D correction not found for rotdPy job {reac_name}")

        with open(json_file, 'r') as jf:
            pp_info: dict[str, Any] = json.load(jf)

        vrc_tst_start: float = pp_info['dist'][0]
        inf_energy: float = pp_info['e_inf_samp']

        fragments = []
        states = pp_info.get('frags_routing')
        if not isinstance(states, list) or len(states) != 2:
            raise ValueError(f'{json_file}: VRC correction data require the current fragment identities and electronic states')
        for frag_num in range(2):
            state = states[frag_num]
            fragments.append(Fragment(frag_num=frag_num,
                                      max_frag=2,
                                      symbols=pp_info['frags_atom'][frag_num],
                                      geom=pp_info['frags_geom'][frag_num],
                                      ra=pp_info['ra'][frag_num],
                                      equiv=pp_info['unique'][frag_num],
                                      par=par,
                                      parent=str(reactant),
                                      charge=state['charge'],
                                      mult=pp_info['frags_mult'][frag_num]))
            fragment = fragments[-1]
            apply_input_reference(fragment, state)
            if (routing_name(fragment) != state['routing_key']
                    or fragment.mult != state['multiplicity']):
                raise ValueError(f'{json_file}: VRC fragment geometry disagrees with its saved state')
        if sorted(routing_name(fragment) for fragment in fragments) != sorted(products):
            raise ValueError(f'{json_file}: VRC fragments disagree with the requested configured endpoints')

        fragnames: list[str] = Fragment.get_fragnames()

        # Set the pivot points on each fragments and create the surfaces
        surfaces: list[VRC_TST_Surface] = []
        faces_weights: list[list[int]] = []
        selected_faces: list[list[int]] = []
        fw: list[list[int]]
        sf: list[list[int]]
        surfs: list[VRC_TST_Surface]

        for dist in par['rotdpy_dist']:
            if dist < vrc_tst_start and not noscan:
                logger.info(f"Removing sampling surface {dist} for reaction {reac_name}")
                continue
            else:
                (fw, sf, surfs) = pp_settings.create_all_surf_for_dist(
                    dist=dist,
                    equiv_ra=pp_info['unique'],
                    fragments=fragments,
                    par=par)
                # for sur in surfs:
                #     if any(sur.dist_matrix <= pp_info['smallest']):
                #         logger.warning(f'Surface {sur.id} is not on the reaction coordinate.')
                surfaces.extend(surfs)
                faces_weights.extend(fw)
                selected_faces.extend(sf)

        # Creating the strings to print input file

        # Surfaces block:
        Surfaces_block: str = ''
        for index, surf in enumerate(surfaces):
            Surfaces_block = Surfaces_block + (repr(surf)) + ',\n\n'
            if surf == surfaces[-1]:
                Surfaces_block = Surfaces_block[:-3]

        # Corrections block
        tpl_1d_corr = f'{kb_path}/tpl/rotdPy_1d_corr.tpl'
        with open(tpl_1d_corr, 'r') as f:
            fr = f.read()
        kb_1d_correction: str = fr.format(scan_ref=pp_info['scan_ref'],
                                          e_trust=pp_info['e_high'],
                                          r_trust=pp_info['dist'],
                                          e_sample=pp_info['e_samp'],
                                          r_sample=pp_info['dist'])

        # Calc_block:
        tpl_rotdPy_calc = f'{kb_path}/tpl/rotdPy_calc.tpl'
        with open(tpl_rotdPy_calc, 'r') as f:
            fr = f.read()
        rotdPy_calc: str = fr.format(code='molpro',
                                     method=par['vrc_tst_sample_method'],
                                     basis=par['vrc_tst_sample_basis'],
                                     mem=par['rotdPy_mem'],
                                     whoami=getpass.getuser(),
                                     queue=par['queuing'],
                                     max_jobs=2000)

        template_file_path = f'{kb_path}/tpl/rotdPy.tpl'
        if noscan:
            min_dist = min(par['rotdpy_dist']) - max(par['pp_length']['X']) * constants.BOHRtoANGSTROM
        else:
            min_dist = par['vrc_tst_scan_points'][0]
        with open(template_file_path) as template_file:
            tpl: str = template_file.read()
        new_input: str = tpl.format(
            f1=repr(fragments[0]),
            f2=repr(fragments[1]),
            job_name=reac_name,
            Surfaces_block=Surfaces_block,
            selected_faces=selected_faces,
            faces_weights=faces_weights,
            frag_names='[' + ', '.join(fragnames) + ']',
            calc_block=rotdPy_calc,
            min_dist=min_dist,
            corrections_block=kb_1d_correction,
            inf_energy=inf_energy)

        with open(f"{folder}/{reac_name}.py", 'w') as f:
            f.write(new_input)

        # Erase the fragments for this reaction
        Fragment._instances = []


def is_unique_vdW(well, vdW):
    # Return boolean
    if 'prod' not in well:
        return True

    # Find well's reaction
    for idx, vdw in enumerate(vdW):
        vdw_name = vdw[1] + vdw[-1].split('vdW')[1]
        if vdw_name == well:
            products = '_'.join(sorted(vdw[2]))
            break

    # Compare products with other reactions
    other_vdW = vdW[:idx]
    if idx+1 < len(vdW):
        other_vdW.extend(vdW[idx+1:])
    for vdw in other_vdW[:idx]:
        other_prod = '_'.join(sorted(vdw[2]))
        if other_prod == products:
            return False
    # No other reaction with a vdW well lead to the same prod.
    return True


def find_min_vdW(vdW: list, well_energies: dict) -> dict:
    """Use one lowest-energy complex for each configured fragment set.

    This retains the existing single-complex approximation, independently of
    discovery order. Pathway selection remains a separate operation.
    """
    groups = {}
    for vdw in vdW:
        name = vdw[1] + vdw[-1].split('vdW')[1]
        products = tuple(sorted(vdw[2]))
        groups.setdefault(products, set()).add(name)
    result = {}
    for names in groups.values():
        selected = min(names, key=lambda name: (well_energies[name], name))
        result.update(dict.fromkeys(names, selected))
    return result


def create_pesviewer_input(par, wells, products, reactions, barrierless, vdW,
                           well_energies, prod_energies, highlight):
    """
    highlight: list of reaction names that need a red highlight
    """
    # delete the im_extent and xval files
    try:
        os.remove('{}_xval.txt'.format(par['title']))
    except OSError:
        pass

    if highlight is None:
        highlight = []

    # Dictionary
    # Key: 'vdW_name'
    # Value: 'min_vdW_name' 
    min_vdW = find_min_vdW(vdW, well_energies)

    well_lines = []
    for well in wells:
        if is_unique_vdW(well, vdW):
            energy = well_energies[well]
            well_lines.append('{} {:.2f}'.format(well, energy))
        else:
            energy = well_energies[min_vdW[well]]
            line = '{} {:.2f}'.format(min_vdW[well], energy)
            if line not in well_lines:
                well_lines.append(line)

    bimol_lines = []
    for prods in products:
        energy = prod_energies[prods]
        bimol_lines.append('{} {:.2f}'.format(prods, energy))

    ts_lines = []
    for rxn in reactions:
        high = ''
        if rxn[1] in highlight:
            high = 'red'
        prod_name = '_'.join(sorted(rxn[2]))
        ts_lines.append('{} {:.2f} {} {} {}'.format(rxn[1],
                                                    rxn[3],
                                                    rxn[0],
                                                    prod_name,
                                                    high))
    barrierless_lines = []
    prev_prod = []
    for index, rxn in enumerate(barrierless):
        prod_name = '_'.join(sorted(rxn[2]))
        barrierless_lines.append('{name} {react} {prod}'.format(name='nobar_' + str(index),
                                                                    react=rxn[0],
                                                                    prod=prod_name))
    
    for index, rxn in enumerate(vdW):
        high = ''
        if rxn[1] in highlight:
            high = 'red'
        vdW_name = f"{rxn[1]}{rxn[5].split('vdW')[1]}"
        prod_name = '_'.join(sorted(rxn[2]))
        
        ts_lines.append('{} {:.2f} {} {} {}'.format(rxn[1],
                                                    rxn[3],
                                                    rxn[0],
                                                    min_vdW[vdW_name],
                                                    high))
        line = '{name} {react} {prod}'.format(name='nobar_' + str(index + len(barrierless)),
                                                                react=min_vdW[vdW_name],
                                                                prod=prod_name)
        if line not in barrierless_lines:
            barrierless_lines.append(line)
            

    well_lines = '\n'.join(well_lines)
    bimol_lines = '\n'.join(bimol_lines)
    ts_lines = '\n'.join(ts_lines)
    barrierless_lines = '\n'.join(barrierless_lines)

    # write everything to a file
    fname = 'pesviewer.inp'
    template_file_path = f'{kb_path}/tpl/{fname}.tpl'
    with open(template_file_path) as template_file:
        template = template_file.read()
    template = template.format(id=par['title'],
                               wells=well_lines,
                               bimolecs=bimol_lines,
                               ts=ts_lines,
                               barrierless=barrierless_lines)
    with open(fname, 'w') as f:
        f.write(template)


@dataclass(frozen=True)
class _EnergyCandidate:
    energy: float
    zpe: float
    row: Any
    proton: bool
    isotopes: tuple = ()

    @property
    def total(self):
        return self.energy + self.zpe


def _energy_candidates(wells, job, ts, high_level, mp2=0, conf=0, optical_population=None):
    """Keep each worker's geometry and energies together until MESS selection."""
    if ts:
        j = job
        wells = [job.split('_')[0]]
    else:
        j = job + '_well'
    if conf and not high_level and not mp2 and 'IRC' not in job:
        j = f'conf/{job}_low'
    if mp2:
        j += '_mp2'
    if high_level:
        j += '_high'
    candidates = {}
    reference_identity = None
    hydrogen_charge = None
    for well in wells:
        if "IRC" in well:
            well = well.split("_")[0]
        if not os.path.isfile(well + '/kinbot.db'):
            logger.warning(f'Database file missing for {well}')
            continue
        ensure_current_run(well)
        logger.debug(f'Looking at {well}')
        db = connect(well + '/kinbot.db')
        rows = list(db.select(name=j))
        for row in reversed(list(rows)):  # only take the last one and ignore others
            try:
                new_energy = float(row.data.get('energy')) * constants.EVtoHARTREE
                new_zpe = float(row.data.get('zpe'))
            except (TypeError, ValueError, OverflowError):
                break
            if not np.isfinite(new_energy + new_zpe):
                break
            row_proton = False
            if not ts:
                # Check every candidate before comparing energies. Separate
                # workers cannot reuse one shortened name for different IDs.
                atoms = row.toatoms()
                symbols = list(row.symbols)
                reference = next(db.select(name='stereochemistry/'+j,
                                           sort='-id', limit=1), None)
                if reference is None:
                    reference = next(db.select(name='stereochemistry/'+job+'_well',
                                               sort='-id', limit=1), None)
                st_pt = StationaryPoint.from_ase_atoms(atoms)
                charge = (reference.data.get('input_charge', 0) if reference is not None
                          else row.data.get('charge', getattr(row, 'calculator_parameters', {}).get('charge', 0)))
                if symbols in (['H'], ['H', 'H']) or charge > 0:
                    # Restore the recorded charge and atom labels before assigning bonds.
                    from kinbot.stereo_routing import _row_species
                    st_pt = _row_species(st_pt, row, j, reference)
                    row_proton = is_proton(symbols, st_pt.charge, st_pt.mult)
                st_pt.characterize()
                chemid_wo_mult = str(st_pt.chemid)[:-1]  # For charged species
                identity = configured_result_identity(db, job, row, optical_population)
                if chemid_wo_mult != connectivity_name(job)[:-1] or identity is None:
                    break
                if list(row.symbols) == ['H'] and st_pt.mult == 1:
                    # Singlet H+ and H- have the same KinBot species number.
                    if hydrogen_charge is not None and st_pt.charge != hydrogen_charge:
                        raise PESInputError(f'{job}: the same singlet hydrogen name has charges '
                                            f'{hydrogen_charge:+d} and {st_pt.charge:+d} '
                                            'in different PES workers.')
                    hydrogen_charge = st_pt.charge
                if reference_identity is not None and identity != reference_identity:
                    raise ValueError(f'{job}: different complete stereoisomer identities '
                                     'share one calculation name across PES workers.')
                reference_identity = identity
            masses = () if ts else tuple(getattr(st_pt, 'isotopes', ()))
            candidates[well] = _EnergyCandidate(new_energy, new_zpe, row, row_proton, masses)
            break
    if not candidates:
        raise PESInputError(f'Unable to find an energy for {j}.')

    return candidates


def _selected_energy(job, candidates, source, par, batch_jobs, *, fragment=False):
    """Check L3 only after selecting the directory that supplied the ZPE."""
    selected = candidates[source]
    if not par.get('L3_calc', True):
        result = (0, -1)
    elif selected.proton:
        result = (1, 0.)
    else:
        row = selected.row
        ambiguous = any(list(other.row.symbols) != list(row.symbols) or
                        proper_rmsd(other.row.positions, row.positions) > 1.e-5
                        for well, other in candidates.items() if well != source)
        result = get_l3energy(job, par, source, row.toatoms(), ambiguous, batch_jobs,
                              keep_in_worker=fragment and ambiguous)
    return selected.energy, selected.zpe, result


def get_energy(wells, job, ts, high_level, mp2=0, conf=0,
               rotor_scan=None, optical_population=None, par=None, with_l3=False, batch_jobs=None,
               well_sources=None, rotor_references=None):
    """Read the selected energy and ZPE and optionally record the well's MESS directory."""
    candidates = _energy_candidates(wells, job, ts, high_level, mp2, conf, optical_population)
    energies = {well: item.total for well, item in candidates.items()}
    selected_well = min(energies, key=energies.get)
    if well_sources is not None and not ts:
        if par and par.get('me'):
            # Keep PESViewer available when no worker has a complete model.
            selected_well = _mess_source(energies, job, par['uq_n'], 'Well') or selected_well
        well_sources[job] = selected_well

    selected = candidates[selected_well]
    if rotor_references is not None and rotor_scan and not ts and not par['multi_conf_tst']:
        from kinbot.calculation import calculation_details
        from kinbot.theory import resolve_profiles
        from kinbot.profiled_qc import _profile_payload
        from kinbot.well_rotors import theory_key
        row = selected.row
        details = calculation_details(row)
        level = 'l2' if high_level else 'l1'
        profile = resolve_profiles(par).get(level)
        if profile:
            details.update(level=level, theory_profile=_profile_payload(profile, par))
        masses = selected.isotopes or [0] * len(row.symbols)
        rotor_references[job] = (list(zip(row.symbols, map(str, masses))), row.positions,
                                 selected.energy, selected.zpe, theory_key(details))
    if with_l3:
        return _selected_energy(job, candidates, selected_well, par, batch_jobs)
    return selected.energy, selected.zpe


def _fragment_energies(jobs, product, par, parent, need_pst, batch_jobs):
    """Rank complete pairs by the sum of both fragments' E + ZPE."""
    fragments = product.split('_')
    options = dict(conf=par['conformer_search'],
                   optical_population=par.get('optical_population', 'specified'))
    if not par['me'] or len(fragments) != 2:
        return [get_energy(jobs, name, 0, par['high_level'], **options,
                           par=par, with_l3=True, batch_jobs=batch_jobs) for name in fragments]

    candidates = {name: _energy_candidates(jobs, name, 0, par['high_level'], **options)
                  for name in dict.fromkeys(fragments)}
    # The worker writes both fragments and the loose transition state in one
    # file. A lower conformer found alone cannot replace part of that model.
    totals = {job: sum(candidates[fr][job].total for fr in fragments)
              for job in jobs if all(job in candidates[fr] for fr in fragments)}
    source = _mess_source(totals, product, par['uq_n'], 'Bimolecular', need_pst)
    if source is None and need_pst:
        # A path filter may retain only a tight saddle for this product.
        source = _mess_source(totals, product, par['uq_n'], 'Bimolecular')
    parent[product] = source
    results = {}
    for name, choices in candidates.items():
        # Without a pair model only PESViewer can use the individual minima.
        worker = source or min(choices, key=lambda w: choices[w].total)
        results[name] = _selected_energy(name, choices, worker, par, batch_jobs, fragment=True)
    return [results[name] for name in fragments]


def _l3_geometry_matches(lines, code, atoms, *, input_file=False):
    """Compare the printed coordinates with the selected structure, allowing rigid rotation."""
    from ase.data import atomic_numbers
    from ase.units import Bohr

    if input_file:
        # KinBot writes Cartesian single-point inputs with one element and three coordinates.
        starts = (i for i, line in enumerate(lines) if line.split()[:1] == [atoms[0].symbol])
    else:
        headers = {'gauss': ('input orientation:', 'standard orientation:'),
                   'orca': ('coordinates:',), 'molpro': ('atomic coordinates',)}
        starts = (i for i, line in enumerate(lines)
                  if line.strip().lower() in headers[code])
    columns = 4 if input_file else {'gauss': 6, 'orca': 5, 'molpro': 6}[code]
    matched = None
    for i in starts:
        if not input_file:
            if code == 'gauss':
                i += 5
            elif code == 'orca':
                i += 1
            else:
                i += 1
                while i < len(lines) and (not lines[i].split() or
                                          not lines[i].split()[0].isdigit()):
                    i += 1
        try:
            numbers, positions = [], []
            for line in lines[i:i + len(atoms)]:
                fields = line.split()
                # An incomplete last row leaves fewer atoms than the selected geometry.
                if len(fields) < columns:
                    break
                if input_file:
                    number = atomic_numbers[fields[0]]
                elif code == 'gauss':
                    number = int(fields[1])
                elif code == 'orca':
                    number = atomic_numbers[fields[1].capitalize()]
                else:
                    # Molpro's CHARGE excludes core electrons replaced by a
                    # pseudopotential. The ATOM label can include a site index.
                    number = atomic_numbers[fields[1].rstrip('0123456789').capitalize()]
                numbers.append(number)
                positions.append([float(v) for v in fields[-3:]])
        except (KeyError, IndexError, ValueError, OverflowError):
            if not input_file:
                return False
            continue
        if numbers != atoms.numbers.tolist() or not np.isfinite(positions).all():
            if not input_file:
                return False
            continue
        if code == 'molpro' and not input_file:
            positions = np.asarray(positions) * Bohr
        # L3 is a single point. Several geometries in its output must agree.
        if proper_rmsd(positions, atoms.positions) > 1.e-5:
            return False
        matched = True
        if input_file:
            return True
    return matched


def get_l3energy(job, par, well=None, atoms=None, ambiguous=False, batch_jobs=None, *,
                 keep_in_worker=False):
    """Read a single point for the geometry selected by electronic energy plus ZPE."""
    key = par['single_point_key']
    code = par['single_point_qc']
    root = Path(code)
    names = {'molpro': [f'{job}.out'], 'orca': [f'{job}_property.txt'],
             'gauss': [f'{job}{suffix}.log' for suffix in ('', '_high', '_well_high')]}
    directories = [Path(well) / code, root] if well is not None else [root]
    for directory in directories:
        for name in names.get(code, []):
            path = directory / name
            if not path.is_file():
                continue
            lines = path.read_text().splitlines()
            if atoms is not None:
                matches = _l3_geometry_matches(lines, code, atoms)
                if matches is False or (directory == root and ambiguous and matches is None):
                    logger.warning('Skipping %s: cannot match its coordinates to %s/%s.',
                                   path, well, job)
                    continue
            energy = single_point_energy(lines, code, key)
            if energy is not None:
                if directory != root and not (root / name).exists():
                    root.mkdir(exist_ok=True)
                    shutil.copyfile(path, root / name)
                logger.info('L3 electronic energy from %s is %s Hartree.', path, energy)
                return 1, energy
    if batch_jobs is not None:
        # Manual runs also need the selected input. Queued runs additionally
        # need its script; fetch both from the worker that supplied this geometry.
        _, ext = queue_command(par['queuing'])
        for directory in directories:
            suffixes = ('.com', '.gjf') if code == 'gauss' else ('.inp',)
            for suffix in suffixes:
                deck = directory / (job + suffix)
                if not deck.is_file():
                    continue
                if not _l3_geometry_matches(deck.read_text().splitlines(), code, atoms, input_file=True):
                    continue
                root.mkdir(exist_ok=True)
                # Different product pairs can select different conformers of
                # one fragment. Copying both inputs to root would overwrite one.
                in_worker = keep_in_worker and directory != root
                if directory != root and not in_worker:
                    shutil.copyfile(deck, root / deck.name)
                if not ext:
                    if in_worker:
                        logger.info('Use the selected fragment input at %s.', deck)
                    return 0, -1
                script = directory / f'{job}.{ext}'
                if script.is_file():
                    if directory != root and not in_worker:
                        shutil.copyfile(script, root / script.name)
                    batch_jobs.add(f'{well}/{job}' if in_worker else job)
                else:
                    logger.warning('Missing L3 submission script %s.', script)
                return 0, -1
        logger.warning('No L3 input matching the selected geometry of %s.', job)
    logger.info('L3 for %s is missing.', job)
    return 0, -1


def _write_l3_batch(directory, queue, jobs):
    cmd, ext = queue_command(queue)
    batch = directory / f'batch_L3_{queue}.sub'
    # The ORCA and PBS Molpro scripts open inputs relative to the PES directory.
    # Slurm Molpro and Gaussian scripts run alongside their inputs.
    from_parent = directory.name == 'orca' or (directory.name == 'molpro' and queue == 'pbs')
    lines = ['#!/bin/sh', 'cd "$(dirname "$0")/.." || exit 1']
    for job in sorted(jobs):
        stem = Path(job)
        folder = stem.parent if from_parent else stem.parent / directory.name
        script = f'{stem.name}.{ext}'
        if from_parent:
            script = f'{directory.name}/{script}'
        lines.append(f'(cd {shlex.quote(str(folder))} && {cmd} {shlex.quote(script)})')
    batch.write_text('\n'.join(lines) + '\n')
    batch.chmod(stat.S_IRWXU)


def check_status(job, pid):
    command = ['ps', '-u', 'root', '-N', '-o', 'pid,s,user,%cpu,%mem,etime,args']
    process = subprocess.Popen(command,
                               shell=False,
                               stdout=subprocess.PIPE,
                               stdin=subprocess.PIPE,
                               stderr=subprocess.PIPE)
    out, err = process.communicate()
    out = out.decode()
    lines = out.split('\n')
    for line in lines:
        if len(line) > 0:
            if str(pid) == line.split()[0]:
                return 1
    return 0


def submit_job(chemid, par):
    """
    Submit a kinbot run using subprocess and return the pid
    """
    ensure_current_run(chemid)
    command = ["kinbot", chemid + ".json", "&"]
    worker_options = {}
    if par.get('bimol'):
        # The pair and its molecular children must use the KinBot checkout
        # running this controller, even after changing their working directory.
        command = [sys.executable, '-m', 'kinbot.kb', chemid + '.json']
        environment = os.environ.copy()
        environment['PYTHONPATH'] = os.pathsep.join(filter(None, (
            os.path.dirname(kb_path), environment.get('PYTHONPATH'))))
        worker_options['env'] = environment
    # purge previous summary and monitor files, so that pes doesn't think
    # everything is done
    # relevant if jobs are killed
    try:
        os.system(f'rm -f {chemid}/summary_*.out')
    except OSError:
        pass
    try:
        os.system(f'rm -f {chemid}/kinbot_monitor.out')
    except OSError:
        pass

    for tmpl in ['queue_template', 'q_temp_am1', 'q_temp_mp2', 'q_temp_hi', 
                 'q_temp_l3']:
        if par[tmpl] != '':
            shutil.copyfile('{}'.format(par[tmpl]), 
                            '{}/{}'.format(chemid, par[tmpl]))
    if par['single_point_template'] != '':
        shutil.copyfile('{}'.format(par['single_point_template']), 
                        '{}/{}'.format(chemid, par['single_point_template']))
    if par['vrc_tst_scan_molpro_tpl'] != '':
        shutil.copyfile('{}'.format(par['vrc_tst_scan_molpro_tpl']), 
                        '{}/{}'.format(chemid, par['vrc_tst_scan_molpro_tpl']))
    outfile = open(f'{chemid}/kinbot.out', 'w')
    errfile = open(f'{chemid}/kinbot.err', 'w')
    process = subprocess.Popen(command,
                               cwd=chemid,
                               stdout=outfile,
                               stdin=subprocess.PIPE,
                               stderr=errfile, **worker_options)
    time.sleep(1)
    pid = process.pid
    return pid


def _molecular_profiles(parameters):
    """Keep the assigned theories when a two-fragment input becomes one molecule."""
    from dataclasses import asdict
    from kinbot.theory import resolve_profiles
    for level, profile in resolve_profiles(parameters).items():
        values = asdict(profile)
        values.pop('name')
        parameters[f'{level}_profile'] = values
    parameters['bimol'] = 0


def write_input(input_file, species, threshold, threshold_L2, root, me):
    # directory for this particular species
    directory = str(prepare_pes_directory(root, species)) + '/'
    if not os.path.exists(directory):
        os.makedirs(directory)

    # make a new parameters instance and overwrite some keys
    input_file = '{}'.format(input_file)
    par2 = Parameters(input_file).par
    if par2.get('bimol'):
        _molecular_profiles(par2)
    validate_theory_restart(par2, directory)
    # overwrite the title
    par2['title'] = routing_name(species)
    par2['charge'], par2['mult'] = int(species.charge), int(species.mult)
    par2['stereo_reference'] = getattr(species, 'optical_reference', None)
    # make a structure vector and overwrite the par structure
    structure = []
    for at in range(species.natom):
        pos = species.geom[at]
        sym = species.atom[at]
        structure += [sym, pos[0], pos[1], pos[2]]
    par2['structure'] = structure
    # delete the par smiles
    par2['smiles'] = ''
    # overwrite the barrier threshold
    par2['barrier_threshold'] = threshold
    # overwrite the barrier threshold for L2
    par2['barrier_threshold_L2'] = threshold_L2
    # set the pes option to 1
    par2['pes'] = 1
    # don't do ME for these kinbots but write the files
    if me:
        par2['me'] = 2

    file_name = directory + routing_name(species) + '.json'
    from kinbot.stereo_routing import guard_pes_input
    guard_pes_input(species, file_name)
    with open(file_name, 'w') as outfile:
        json.dump(par2, outfile, indent=4, sort_keys=True)
    return


def write_input_keep(input_file, keepchemid, root):
    directory = root + '/' + str(keepchemid) + '/'
    if not os.path.exists(directory):
        print(f'Cannot keep a well that is not already explored. Please correct the keep_chemids parameter. Bye!')
        sys.exit(-1)

    saved_input = f'{directory}{keepchemid}.json'
    ensure_current_run(directory)
    par_keep = Parameters(saved_input).par
    # make a new parameters instance and overwrite some keys
    input_file = '{}'.format(input_file)
    par_new = Parameters(input_file).par
    if par_new.get('bimol'):
        if par_keep['bimol']:
            from kinbot.bimol import prepare_reactants
            return write_bimolecular_input(input_file, prepare_reactants(par_new), par_new)
        _molecular_profiles(par_new)
        if par_new['me'] in (1, 2):
            par_new['epsilon_unit'] = 'cm-1'
    validate_theory_restart(par_new, directory)
    # overwrite the title
    par_new['title'] = str(keepchemid)
    for key in ('structure', 'smiles', 'charge', 'mult', 'stereo_reference', 'optical_population'):
        par_new[key] = par_keep[key]
    par_new['barrier_threshold'] = par_keep['barrier_threshold']
    par_new['barrier_threshold_L2'] = par_keep['barrier_threshold_L2']
    par_new['pes'] = 1
    par_new['me'] = 2

    file_name = directory + str(keepchemid) + '.json'
    with open(file_name, 'w') as outfile:
        json.dump(par_new, outfile, indent=4, sort_keys=True)
    return


def check_l3_l2(e_diffs):
    """Report electronic energy differences for the structures used in this PES."""
    logger.info('L3-L2 energy differences in kcal/mol.')
    if not e_diffs:
        logger.info('No complete L2 and L3 energy pairs to compare.')
        return
    e_diff_avg = np.round(np.average(list(e_diffs.values())), 1)
    e_diff_std = np.round(np.std(list(e_diffs.values())), 1)
    logger.info(f'Avg difference: {e_diff_avg} kcal/mol, '
                 f'Max: {np.round(max(e_diffs.values()), 1)} kcal/mol, '
                 f'Min: {np.round(min(e_diffs.values()), 1)} kcal/mol, '
                 f'STDEV: {e_diff_std} kcal/mol.')
    for st_pt, e_diff in e_diffs.items():
        if abs(e_diff - e_diff_avg) > abs(0.1 * e_diff_avg):
            logger.info(f"Outlying L2-L3 difference found for {st_pt}. "
                        f"Energy difference after subtracting the avg difference:"
                        f"{np.round(e_diff-e_diff_avg, 1)} kcal/mol.")


def t1_analysis(lot='TZ'):
    logger.info('T1 diagnostic analysis...')
    import os
    try:
        import matplotlib.pyplot as plt
        do_plot = True
    except ModuleNotFoundError:
        do_plot = False

    if 'TZ' in lot.upper():
        lot = 'TZ'
    elif 'DZ' in lot.upper():
        lot = 'DZ'
    else:
        logger.warning('Unable to perform a summary of T1 diagnostics: '
                        'Unrecognized single_point_key.')
        return
    T1s = []
    for f in os.listdir('molpro/'):
        if not f.endswith('.out'):
            continue
        with open(f'molpro/{f}') as fh:
            do_read1 = False
            do_read2 = False
            for line in fh:
                if lot in line:
                    do_read1 = True
                    do_read2 = False
                if "Starting UCCSD calculation" in line or "Starting RCCSD calculation" in line:
                    do_read2 = True
                elif do_read1 and do_read2 and 'T1 diagnostic:' in line:
                    T1s.append(float(line.split()[9]))
                    logger.info(f'{f} {line.split()[9]}')
                    break
    if T1s:
        counts, bins = np.histogram(T1s)
    else:
        logger.warning('Unable to perform a summary of T1 diagnostics: '
                        'No T1 Diagnostics results found.')
        return

    if do_plot:
        fig1, ax1 = plt.subplots()  # Histogram
        ax1.bar(bins[1:], counts, width=bins[1]*0.7)
        ax1.set_xlabel('T1 Diagnostic')
        ax1.set_ylabel('Counts')
        fig1.savefig('T1_histo.png')

        fig2, ax2 = plt.subplots()  # Cumulative counts.
        ax2.plot(sorted(T1s), range(len(T1s)))
        ax2.set_xlabel('T1 Diagnostic')
        ax2.set_ylabel('Cumulative counts')
        fig2.savefig('T1_cumul_count.png')
    else:
        logger.warning('Matplotlib not found. Unable to plot T1 diagnostics '
                        'summary.')

    logger.info(f"T1 histogram:\nBins: {bins}\nCounts: {counts}.")


if __name__ == "__main__":
    main()
