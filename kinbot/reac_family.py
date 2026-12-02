import os
import numpy as np
import logging

from kinbot import kb_path
from kinbot import modify_geom
from kinbot import geometry
from kinbot.reactions.reac_Diels_alder_addition import DielsAlder
from kinbot.profiled_qc import MissingL1Result
from kinbot.utils import get_unique_list_of_lists, plain_symbols, plain_geometry

logger = logging.getLogger('KinBot')

def carry_out_reaction(rxn, step, command, bimol=0, *, use_last_scan_point=False):
    """
    Verify what has been done and what needs to be done
    skip: boolean which tells to skip the first 12 steps in case of an instance 
        shorter than 4
    scan: boolean which tells if this is part of an energy scan along a bond 
        length coordinate
    """
    if bimol and hasattr(rxn, 'carry_out_reaction'):
        return rxn.carry_out_reaction(step)

    qc = rxn.qc.for_level('l1')
    worker_par = qc.par
    command = qc.qc_command

    ts = True
    reuse_only = worker_par.get('profiled_l1_reuse_only', 0)
    if reuse_only:
        status = qc.check_qc(rxn.instance_name)
        if status == 'running':
            return step
        if status == 'error':
            return -1
        if status != 'normal':
            raise MissingL1Result(f'{rxn.instance_name}: completed L1 TS result is '
                                    'required by profiled_l1_reuse_only; no job was submitted.')
    search_options = ({'search_from_product': True}
                      if worker_par.get('bimol') and getattr(rxn, 'search_from_product', False)
                      else {})
    from kinbot.reactions.reac_R_Addition_MultipleBond import RAdditionMultipleBond
    from kinbot.reactions.reac_r12_insertion_R import R12Insertion
    together = (bool(search_options) and qc.qc == 'fc' and not qc.use_sella
                and type(rxn) in (RAdditionMultipleBond, R12Insertion) and not reuse_only)
    if step > 0:
        status = qc.check_qc(rxn.instance_name, ts_step=True)
        if search_options and status in (0, 'error'):
            logger.warning('%s: the submitted reverse-search worker has no usable result.',
                           rxn.instance_name)
            return -1
        if status == 'missing':
            logger.warning('%s: TS search step %d left the queue without a result.',
                           rxn.instance_name, step)
            return -1
        if status != 'normal' and status != 'error':
            return step
  
    # FairChem stores theory and failure diagnostics for bimolecular jobs.
    # Constraint handling above/below still follows ordinary beta scission.
    template_bimol = bimol or (bool(search_options) and qc.qc == 'fc')
    kwargs = qc.get_qc_arguments(rxn.instance_name, rxn.species.mult, rxn.species.charge,
                                     rxn.species.nel, ts=ts, step=step, 
                                     max_step=rxn.max_step, scan=rxn.scan, **search_options)
    if step == 0 or reuse_only:
        if qc.is_in_database(rxn.instance_name):
            if qc.check_qc(rxn.instance_name) == 'normal':  # log file is present and is in the db
                err, freq = qc.get_qc_freq(rxn.instance_name, rxn.species.natom)
                if err == 0 and len(freq) > 0.:  # only final calculations have frequencies
                    err, geom = qc.get_qc_geom(rxn.instance_name, rxn.species.natom)
                    step = rxn.max_step + 1  # this shortcuts the search, jumps to the end
                    return step
                if reuse_only:
                    raise MissingL1Result(f'{rxn.instance_name}: L1 TS search is incomplete '
                                            '(final frequencies are missing); '
                                            'profiled_l1_reuse_only prevents further steps.')
            if qc.check_qc(rxn.instance_name) == 'error':  # log file is not present
                err, geom = qc.get_qc_geom(rxn.instance_name, rxn.species.natom, allow_error=1)
                if np.sum(geom) == 0:
                    return -1  # we don't want this to be repeated

        if rxn.skip and len(rxn.instance) < 4:
            step = 12
        geom = rxn.species.geom

    else:
        previous = int(step == rxn.max_step and rxn.scan and not use_last_scan_point)
        err, geom = qc.get_qc_geom(rxn.instance_name, rxn.species.natom,
                                   allow_error=not use_last_scan_point, previous=previous)
        if err == 1 and use_last_scan_point:
            return step
        if err:
            logger.warning('%s: missing geometry for TS search step %d.',
                           rxn.instance_name, step)
            return -1

    step, geom, fix, change, release = prepare_constraints(rxn, step, geom)
    if step > rxn.max_step:
        return step

    if qc.qc == 'gauss':
        code = 'gaussian'
        Code = 'Gaussian'
        kwargs['addsec'] = ''
        final_reverse_scan = search_options and rxn.scan and step == rxn.max_step
        if (not bimol or step == 0) and not qc.use_sella and not final_reverse_scan:
            # here addsec contains the constraints
            for fixi in fix:
                kwargs['addsec'] += f"{' '.join(str(f) for f in fixi)} F\n"
            for chi in change:
                kwargs['addsec'] += f"{' '.join(str(ch) for ch in chi)} F\n"
            for reli in release:
                kwargs['addsec'] += f"{' '.join(str(rel) for rel in reli)} A\n"
    elif qc.qc == 'qchem':
        code = 'qchem'
        Code = 'QChem'
        if (not bimol or step == 0) and step < rxn.max_step:
            kwargs['addsec'] = '$opt\nCONSTRAINT\n'
            for fixi in fix:
                if len(fixi) == 2:
                    fix_type = 'stre'
                    val = np.linalg.norm(geom[fixi[0] - 1] - geom[fixi[1] - 1])
                elif len(fixi) == 3:
                    fix_type = 'bend'
                    val = geometry.calc_angle(geom[fixi[0]-1], geom[fixi[1]-1], geom[fixi[2]-1]) * 180 / np.pi
                elif len(fixi) == 4:
                    fix_type = 'tors'
                    val = geometry.calc_dihedral(geom[fixi[0]-1], geom[fixi[1]-1], geom[fixi[2]-1],
                                                 geom[fixi[3]-1])[0]
                kwargs['addsec'] += f"{fix_type} {' '.join(str(f) for f in fixi)} {val}\n"
            for chi in change:
                dist = np.linalg.norm(geom[chi[0] - 1] - geom[chi[1] - 1])
                kwargs['addsec'] += f"{' '.join(str(ch) for ch in chi)} {dist}\n"
            # Each input lists active constraints afresh; released coordinates
            # need no entry in the new Q-Chem $opt block.
            kwargs['addsec'] += 'ENDCONSTRAINT\n$end\n'
        elif bimol and step == 1:
            raise NotImplementedError('Bimolecular reactions are not yet '
                                      'implemented in QChem')
    elif qc.qc == 'orca':
        code = 'orca'
        Code = 'ORCA'

    elif qc.qc == 'fc':
        code = 'fairchem'
        Code = 'Fairchem'

    if qc.theory_level is not None and step < rxn.max_step:
        kwargs = qc.merge_kwargs(kwargs)
    group_steps = together and step == 0
    if step < rxn.max_step:
        if qc.use_sella:
            kwargs.pop('addsec', None)
            kwargs.pop('opt', None)
            template_file = f'{kb_path}/tpl/ase_sella_ts_search.tpl.py'
        else:
            template_file = f'{kb_path}/tpl/ase_{qc.qc}_ts_search.tpl.py'
        template = open(template_file,'r').read()
        skw = worker_par['sella_kwargs'].copy()
        skw['internal'] = False
        reverse = None
        if group_steps:
            reverse = dict(instance=[int(i) for i in rxn.instance],
                           product_geom=plain_geometry(rxn.species.geom),
                           bond=rxn.species.bond.tolist(),
                           fixed_bonds=rxn.species.bonds[0].tolist())
            if type(rxn) is R12Insertion:
                reverse['family'] = rxn.family_name
                if hasattr(rxn, 'insertion_distances'):
                    reverse['insertion_distances'] = [float(d) for d in rxn.insertion_distances]
        template = template.format(reverse=reverse, label=rxn.instance_name, bimol=template_bimol,
                                frequency_mode=qc.frequency_mode, optimizer=qc.optimizer,
                                profiled=qc.theory_level is not None,
                                kwargs=kwargs,
                                atom=plain_symbols(rxn.species.atom),
                                geom=plain_geometry(geom),
                                ppn=min(rxn.species.nel, qc.ppn),
                                qc_command=command,
                                working_dir=os.getcwd(),
                                scan=rxn.scan,
                                auto_read_guess=(qc.qc == 'qchem' and 0 < step < rxn.max_step
                                    and not any(key.lower() == 'scf_guess'
                                                for key in worker_par['calc_kwargs'])),
                                code=code,  # Sella
                                Code=Code,  # Sella
                                fix=get_unique_list_of_lists(fix),  # Sella
                                search_from_product=bool(search_options),
                                sella_kwargs=skw,
                                fmax=worker_par['sella_fmax'],
                                steps=worker_par['sella_steps'],
                                fc_model_path=worker_par['fc_model_path'],
                                fc_task_name=worker_par['fc_task_name'],
                                fc_device=worker_par['fc_device'],
                                fc_compile=worker_par.get('fc_compile', False),
                                )
    else:
        if worker_par['calc_kwargs']:
            kwargs = qc.merge_kwargs(kwargs)
        if qc.use_sella:
            kwargs.pop('freq', None)
            kwargs.pop('opt', None)
            template_file = f'{kb_path}/tpl/ase_sella_ts_end.tpl.py'
        else:
            template_file = f'{kb_path}/tpl/ase_{qc.qc}_ts_end.tpl.py'
        template = open(template_file, 'r').read()
    
        template = template.format(label=rxn.instance_name, bimol=template_bimol,
                                frequency_mode=qc.frequency_mode, optimizer=qc.optimizer,
                                profiled=qc.theory_level is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(rxn.species.atom),
                                   geom=plain_geometry(geom),
                                   ppn=min(rxn.species.nel, qc.ppn),
                                   qc_command=command,
                                   working_dir=os.getcwd(),
                                   code=code,  # Sella
                                   Code=Code,  # Sella
                                   sella_kwargs=worker_par['sella_kwargs'],  # Sella
                                   fmax=worker_par['sella_fmax'],
                                   steps=worker_par['sella_steps'],
                                   fc_model_path=worker_par['fc_model_path'],
                                   fc_task_name=worker_par['fc_task_name'],
                                   fc_device=worker_par['fc_device'],
                                   fc_compile=worker_par.get('fc_compile', False),
                                   )
                                   
    with open('{}.py'.format(rxn.instance_name),'w') as f_out:
        f_out.write(template)

# uncommet if you want intermediate runs to be printed into files, for debugging
#    with open('{}_{}.py'.format(rxn.instance_name, step),'w') as f_out:
#        f_out.write(template)
    submitted = qc.submit_qc(rxn.instance_name, min(rxn.species.nel, qc.ppn), singlejob=0,
                             jobtype=kwargs.pop('method', None))

    return rxn.max_step if group_steps and submitted == 1 else step + submitted


def prepare_constraints(rxn, step, geom):
    """Apply the family's coordinate changes before each constrained optimization."""
    if step == 0 and isinstance(rxn, DielsAlder) and getattr(rxn, 'product_minimum_valid', True):
        geom = rxn.prepare_opening(geom)
    step, fix, change, release = rxn.get_constraints(step, geom)
    logger.debug(f'status of constraints step {step} fix {fix} chage {change} release {release}')

    if step > rxn.max_step:
        return step, geom, fix, change, release

    # apply the geometry changes here and fix the coordinates that changed
    change_starting_zero = []
    for c in change:
        if c[0] == 'L':
            c_new = [ci - 1 for ci in c[1:-1]]
            c_new = ['L'] + c_new
        else:
            c_new = [ci - 1 for ci in c[:-1]]
        c_new.append(c[-1])
        change_starting_zero.append(c_new)

    if len(change_starting_zero) > 0 and "frozen" not in rxn.instance_name:
        success, geom = modify_geom.modify_coordinates(rxn.species,
                                                       rxn.instance_name, geom,
                                                       change_starting_zero,
                                                       rxn.species.bond,
                                                       write_files=0)
        for c in change:
            fix.append(c[:-1])
        change = []
        logger.debug(f'status 2  of constraints step {step} fix {fix} chage {change} release {release}')
    elif "frozen" in rxn.instance_name:
        if step != 0:
            tmp_species = rxn.get_frozen_species(distance=rxn.scan_list[step])
            geom = tmp_species.geom
        else:
            geom = rxn.species.geom
        for c in change:
            fix.append(c[:-1])
        change = []

    return step, geom, fix, change, release
