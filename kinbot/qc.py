from kinbot.species_routing import routing_name, conformer_name, RESULT_PUBLICATION_PENDING
import os
import sys
import subprocess
import logging
import re
import json
from pathlib import Path
import shlex
import time
from datetime import datetime
import copy
import pickle
from shutil import copyfile

import numpy as np
from ase.db import connect
from kinbot.reaction_path import is_barrierless
from kinbot.run_format import ensure_current_run
from kinbot.stereo_identity import optical_scope
from ase import Atoms

from kinbot.utils import plain_symbols, plain_geometry
from kinbot import kb_path
from kinbot import constants
from kinbot import geometry
from kinbot import exceptions

logger = logging.getLogger('KinBot')


class QuantumChemistry:
    '''
    This class provides the link between KinBot and the qc code
    It choses the write options, submits the jobs and checks
    the jobs for success or failure
    '''

    def __new__(cls, par=None, *, profile_backend=False):
        from kinbot.theory import profiled_requested
        if cls is QuantumChemistry and par is not None and not profile_backend:
            from kinbot.profiled_qc import ProfiledQuantumChemistry, validate_theory_restart
            if profiled_requested(par):
                return ProfiledQuantumChemistry(par)
            validate_theory_restart(par)
        return super().__new__(cls)

    def __init__(self, par, *, profile_backend=False):
        ensure_current_run(create=True)
        self.par = par
        self.qc = par['qc'].lower()
        self.method = par['method']
        self.basis = par['basis']
        self.scan_method = par['scan_method']
        self.scan_basis = par['scan_basis']
        self.high_level_method = par['high_level_method']
        self.high_level_basis = par['high_level_basis']
        self.vts_method = par['vrc_tst_scan_method']
        self.vts_basis = par['vrc_tst_scan_basis']
        self.single_point_template = par['single_point_template']
        self.single_point_key = par['single_point_key']
        self.integral = par['integral']
        self.orcablocks = par['orcablocks']
        self.orcasimpleinput = par['orcasimpleinput']
        self.opt = par['opt']
        self.ppn = par['ppn']
        self.queuing = par['queuing']
        self.queue_name = par['queue_name']
        self.slurm_feature = par['slurm_feature']
        self.zf = par['zf']
        self.db = connect('kinbot.db')
        self.job_ids = {}
        # rows a job had when it was last submitted; its result must add one
        self._rows_at_submit = {}
        self._restored_ircs = set()
        self.irc_maxpoints = par['irc_maxpoints']
        self.irc_stepsize = par['irc_stepsize']
        self.irc_maxcycle = par['irc_maxcycle']
        self.qc_command = par['qc_command']
        self.l0_method = par['l0_method']
        if par['slurm_feature'] == '':
            self.slurm_feature = ''
        else:
            self.slurm_feature = '#SBATCH -C ' + par['slurm_feature']
        self.queue_job_limit = par['queue_job_limit']
        self.username = par['username']
        self.use_sella = par['use_sella']
        self.frequency_mode = par.get('frequency_mode', 'auto')
        self.optimizer = 'sella' if self.use_sella else 'native'
        self.theory_level = None
        if not self.use_sella and self.qc.lower() == 'orca':
            logger.warning('ORCA not supported without Sella. Turning "use_sella" on.')
            self.use_sella = True
        if self.use_sella and self.qc.lower() == 'fc':
            self.use_sella = False  # Sella template files are separate from fairchem

    def _prepare_stereochemistry(self, species):
        """Keep the requested well identity before an optimization changes it."""
        if not getattr(species, 'wellorts', 0):
            species.optical_population = getattr(self, 'par', {}).get('optical_population', 'specified')
            optical_scope(species, species.optical_population)

    def _guard_hydrogen_fragment(self, species, geom, job):
        # Proton and hydride have the same connectivity number and multiplicity.
        # Conformer and VRC names therefore need the same charge check as wells.
        if len(species.atom) == 1 and species.atom[0] == 'H' and species.mult == 1:
            from kinbot.stereo_routing import guard_well_job
            guard_well_job(self, species, geom, job)

    def _save_proton(self, job, atoms, geom, charge, mult):
        if not exceptions.is_proton(atoms, charge, mult):
            return False
        if self.qc == 'fc' and self.par['fc_task_name'] != 'omol':
            return False
        if self.theory_level is not None:
            self.record_reference_level(job)
        row = next(self.db.select(name=job, sort='-id', limit=1), None)
        if row is not None and row.data.get('proton_reference'):
            return True
        self.db.write(Atoms(atoms, positions=geom), name=job,
                      data=dict(status='normal', proton_reference=True, charge=charge,
                                multiplicity=mult, energy=0., zpe=0.,
                                frequencies=[], hess=np.zeros((3, 3))))
        return True

    def for_level(self, level):
        """Legacy inputs use the same backend at every calculation level."""
        return self

    def for_job(self, job):
        return self

    def read_imag_mode(self, job, natom):
        from kinbot import reader_gauss, reader_qchem, reader_sella
        if self.qc == 'fc' or (self.use_sella and self.frequency_mode != 'native_hessian'):
            return reader_sella.read_imag_mode(job, natom)
        reader = {'gauss': reader_gauss, 'qchem': reader_qchem}.get(self.qc)
        if reader is None:
            raise NotImplementedError(f'Imaginary modes are unavailable for {self.qc}.')
        return reader.read_imag_mode(job, natom)

    def get_qc_arguments(self, job, mult, charge, nel, ts=0, step=0, max_step=0,
                         irc=None, scan=0, high_level=0, hir=0,
                         start_from_geom=0, rigid=0, aie=0, L3=False, vts=0,
                         search_from_product=False):
        '''
        Method to get the argument to pass to ase, which are then passed to the qc codes.
        Job: name of the job
        mult: multiplicity of the job
        charge: charge of the job
        ts: 1 for transition state searches, 0 for wells and products
        step: Step number in the transition state search
        max_step: total number of necessary steps to get to the final transition state structure
            This is different for every reaction family
        irc: direction of the irc, None if this is not an irc job
        scan: this calculation is part of a scan of a bond length
        '''

        # The older unimolecular addition search uses a scan theory by name.
        # Bimolecular additions use their assigned L0/L1/L2 calculation theory.
        unimol_addition = not self.par['bimol'] and 'R_Addition_MultipleBond' in job
        product_scission = bool(self.par['bimol'] and search_from_product)
        if self.qc == 'gauss':
            nproc = max(1, min(nel, self.ppn))
            kwargs = {
                'method': self.method,
                'basis': self.basis,
                'nprocshared': nproc,
                'mem': '700MW',
                # ASE runs Gaussian in the label's directory (e.g. conf/).
                # Use a filename so moving the run does not break checkpoint reads.
                'chk': os.path.basename(job),
                'label': job,
                'Symm': 'None',
                'mult': mult,
                'charge': charge,
                'scf': 'xqc',
                'pop': 'None',
            }
            if self.par['guessmix'] == 1 or \
                (mult == 1 and unimol_addition):
                kwargs['guess'] = 'Mix,Always'
            if ts:
                # arguments for transition state searches
                kwargs['method'] = 'am1'
                kwargs['basis'] = ''

                if step == 0:
                    if not self.par['bimol']:
                        kwargs['opt'] = 'ModRedun,Loose,CalcFC'
                    else:
                        kwargs['opt'] = 'ModRedun,Loose,CalcFC'
                        kwargs['method'] = self.method
                        kwargs['basis'] = self.basis
                elif step < max_step:
                    kwargs['opt'] = 'ModRedun,Loose,CalcFC'
                    kwargs['guess'] = 'Read'
                    if self.par['guessmix'] == 1 or \
                        (mult == 1 and unimol_addition):
                        kwargs['guess'] = 'Read,Mix,Always'
                    if self.par['bimol']:
                        kwargs['method'] = self.method
                        kwargs['basis'] = self.basis
                        kwargs['opt'] = ('ModRedun,Loose,CalcFC' if product_scission
                                         else 'QST3,AddRedundant')
                        if not product_scission:
                            kwargs.pop('guess', None)
                else:
                    kwargs['method'] = self.method
                    kwargs['basis'] = self.basis
                    if self.par['calcall_ts'] == 1:
                        kwargs['opt'] = 'NoFreeze,TS,CalcAll,NoEigentest,MaxCycle=999'
                        # not sending the frequency calculation for CalcAll
                    else:
                        kwargs['opt'] = 'NoFreeze,TS,CalcFC,NoEigentest,MaxCycle=999'
                        kwargs['freq'] = 'freq'
            elif vts:
                kwargs['method'] = self.vts_method
                kwargs['basis'] = self.vts_basis
                kwargs['opt'] = 'ModRedun,CalcFC,MaxCycles=999'
                kwargs['guess'] = 'Mix, Always'
                kwargs.pop('freq', None)
                kwargs.pop('chk', None)
            else:
                kwargs['freq'] = 'freq'  # ? 
            if (scan or unimol_addition) and not vts and not product_scission:
                kwargs['method'] = self.scan_method
                kwargs['basis'] = self.scan_basis
            if irc is not None:
                # arguments for the irc calculations
                if start_from_geom == 0:
                    kwargs['geom'] = 'AllCheck,NoKeepConstants'
                    if self.par['guessmix'] == 1 or \
                        (mult == 1 and unimol_addition):
                        kwargs['guess'] = 'Read,Mix'  # Always is illegal here
                    else:
                        kwargs['guess'] = 'Read'
                    kwargs['irc'] = 'RCFC,{},MaxPoints={},StepSize={},MaxCycle={}'.format(irc, self.irc_maxpoints, self.irc_stepsize, self.irc_maxcycle)
                else:
                    kwargs['irc'] = 'RCFC,CalcFC,{},MaxPoints={},StepSize={},MaxCycle={}'.format(irc, self.irc_maxpoints, self.irc_stepsize, self.irc_maxcycle)
                kwargs.pop('freq', None)
            if high_level:
                kwargs['method'] = self.high_level_method
                kwargs['basis'] = self.high_level_basis
                if len(self.opt) > 0:
                    if self.par['calcall_ts'] == 1 and ts == 1:
                        kwargs['opt'] = 'NoFreeze,TS,CalcAll,NoEigentest,' \
                                        'MaxCycle=999,{}'.format(self.opt)  
                    else:
                        kwargs['opt'] = 'NoFreeze,TS,CalcFC,NoEigentest,' \
                                        'MaxCycle=999,{}'.format(self.opt)  # to overwrite possible CalcAll
                        kwargs['freq'] = 'freq'
                else:
                    if self.par['calcall_ts'] == 1 and ts == 1:
                        kwargs['opt'] = 'NoFreeze,TS,CalcAll,NoEigentest,' \
                                        'MaxCycle=999'  
                    else:
                        kwargs['opt'] = 'NoFreeze,TS,CalcFC,NoEigentest,' \
                                        'MaxCycle=999'  # to overwrite possible CalcAll
                        kwargs['freq'] = 'freq'
                if len(self.integral) > 0:
                    kwargs['integral'] = self.integral
            if hir:
                kwargs['opt'] = 'ModRedun,CalcFC'
                #if (not ts) or (ts and (not self.par['calcall_ts'])):
                kwargs.pop('freq', None)
                if ts:
                    if self.par['hir_maxcycle'] is None:
                        kwargs['opt'] = 'ModRedun,CalcFC,TS,NoEigentest'
                    else:
                        kwargs['opt'] = 'ModRedun,CalcFC,TS,NoEigentest,MaxCycle={}'.format(self.par['hir_maxcycle'])
                if rigid == 1:
                    kwargs.pop('freq', None)
                    kwargs.pop('opt', None)
            if is_barrierless(job) and not vts:
                kwargs.pop('opt', None)
            if aie:
                kwargs = {
                    'method': 'cbs-qb3',
                    'basis': None,
                    'nprocshared': nproc,
                    'mem': '700MW',
                    'label': job,
                    'Symm': 'None',
                    'mult': mult,
                    'charge': charge,
                    'scf': 'xqc'
                }

            return kwargs

        elif self.qc == 'qchem':
            # arguments for QChem
            kwargs = {
                'label': job,
                'jobtype': 'opt',
                'vibman_print': '4',
                'nt': min(nel, self.ppn),
                'method': self.method,
                'basis': self.basis,
                'unrestricted': 'True',
                'scf_algorithm': 'diis_gdm',
                'max_scf_cycles': '100',
                'geom_opt_max_cycles': '500',
                'multiplicity': mult,
                'charge': charge

            }
            if ts:
                if 0 < step < max_step:
                    kwargs['scf_guess'] = 'read'
                if step >= max_step:
                    kwargs['jobtype'] = 'ts'
                elif not self.par['bimol'] and not scan and not unimol_addition:
                        kwargs['method'] = 'b3lyp'
                        kwargs['basis'] = 'sto-3g'
                        kwargs['scf_convergence'] = '4'
                        kwargs['geom_opt_tol_gradient'] = '1500'
                        kwargs['geom_opt_tol_displacement'] = '6000'
                        kwargs['geom_opt_tol_energy'] = '500'

            if (scan or unimol_addition) and not product_scission:
                kwargs['method'] = self.scan_method
                kwargs['basis'] = self.scan_basis
            if vts:
                kwargs['method'] = self.vts_method
                kwargs['basis'] = self.vts_basis
            if high_level:
                kwargs['method'] = self.high_level_method
                kwargs['basis'] = self.high_level_basis
                kwargs['vibman_print'] = '4'
            if irc is not None:
                kwargs['jobtype'] = 'freq'
                kwargs['xc_grid'] = '3'
                kwargs['vibman_print'] = '4'
                kwargs['rpath_max_stepsize'] = str(self.irc_stepsize * 10)
                kwargs['rpath_max_cycles'] = str(self.irc_maxpoints)
                if irc == 'forward':
                    kwargs['rpath_direction'] = '-1'
                else:
                    kwargs['rpath_direction'] = '1'
        elif self.qc == 'orca':
            kwargs = {
                'label': job,
                'orcasimpleinput': f'EnGrad TightSCF {self.method} {self.basis} {self.orcasimpleinput}',
                'orcablocks': f'{self.orcablocks} %pal nprocs {min(nel, self.ppn)} end',
                'charge': charge,
                'mult': mult,
                'task': 'gradient',
                'profile': self.qc_command,
                'directory': os.path.basename(job)
            }
            if high_level:
                kwargs['orcasimpleinput'] = f'EnGrad TightSCF {self.high_level_method} {self.high_level_basis} {self.orcasimpleinput}'
                kwargs['orcablocks'] = f'{self.orcablocks} %pal nprocs {min(nel, self.ppn)} end'

        elif self.qc == 'fc':
            kwargs = {
                    'mult': mult,
                    'charge': charge
            }

        return kwargs

    def qc_hir(self, species, geom, rot_index, ang_index, fix, rigid):
        '''Creates a constrained geometry optimization input and runs it.
        wellorts: 0 for wells and 1 for saddle points
        rot_index: index of the rotor in the molecule
        ang_index: index for the current size of the angle
        fix: four atoms of the dihedral that is currently fixed
        '''
        from kinbot.geometry import calc_dihedral
        if species.wellorts:
            job = 'hir/' + species.name + '_hir_' + str(rot_index) + '_' + str(ang_index).zfill(2)
        else:
            job = 'hir/' + routing_name(species) + '_hir_' + str(rot_index) + '_' + str(ang_index).zfill(2)

        self._prepare_stereochemistry(species)
        try:
            self._check_hir_definition(job, fix[0], bool(self.db.count(name=job)),
                                       geometry=geom, atoms=species.atom)
        except ValueError as error:
            # The previous scan is evidence, not a result for this new input.
            # A stable suffix permits resuming the replacement without either
            # overwriting the old calculation or repeatedly submitting it.
            import hashlib
            import json
            signature = json.dumps([plain_symbols(species.atom), plain_geometry(geom),
                                    list(map(int, fix[0])), bool(rigid)], sort_keys=True)
            job += '_recovery_' + hashlib.sha256(signature.encode()).hexdigest()[:16]
            logger.warning('%s; using fresh HIR calculation %s.', error, job)
            self._check_hir_definition(job, fix[0], bool(self.db.count(name=job)),
                                       geometry=geom, atoms=species.atom)
        if self.check_qc(job) in ('normal', 'error', 'running'):
            return job

        kwargs = self.get_qc_arguments(job, species.mult, species.charge, species.nel,
                                       ts=species.wellorts, step=1, max_step=1,
                                       high_level=1, hir=1, rigid=rigid)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        if self.qc == 'gauss': 
            code = 'gaussian'
            Code = 'Gaussian'
            if not self.use_sella:
                kwargs['addsec'] = f'{" ".join(str(f) for f in fix[0])} F'
                kwargs.pop('chk', None)
        elif self.qc == 'qchem':
            code = 'qchem'
            Code = 'QChem'
            if not self.use_sella:
                dihedral = calc_dihedral(geom[fix[0][0]-1], geom[fix[0][1]-1], 
                                         geom[fix[0][2]-1], geom[fix[0][3]-1])[0]
                kwargs['addsec'] = '\n$opt\nCONSTRAINT\ntors ' \
                                   f'{" ".join(str(f) for f in fix[0])} ' \
                                   f'{dihedral}\nENDCONSTRAINT\n$end'
        elif self.qc == 'orca':
            code = 'orca'
            Code = 'ORCA'
        elif self.qc == 'fc':
            code = 'fairchem'
            Code = 'Fairchem'
        else:
            raise ValueError(f'Unexpected value for qc parameter: {self.qc}')
        if self.use_sella:
            if getattr(self, 'theory_level', None) is None:
                kwargs.pop('chk', None)
            kwargs.pop('opt', None)
            kwargs.pop('freq', None)
            template_file = f'{kb_path}/tpl/ase_sella_hir.tpl.py'
        else:
            template_file = f'{kb_path}/tpl/ase_{self.qc}_hir.tpl.py'
        template = open(template_file, 'r').read()
        template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   bimol=bool(self.par['bimol']),
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(species.atom),
                                   geom=plain_geometry(geom),
                                   ppn=min(species.nel, self.ppn),
                                   qc_command=self.qc_command,
                                   working_dir=os.getcwd(),
                                   fix=fix[0],
                                   code=code,  # Sella
                                   Code=Code,  # Sella
                                   order=species.wellorts,  # Sella
                                   sella_kwargs=self.par['sella_kwargs'],  # Sella
                                   fmax=self.par['sella_fmax'],
                                   steps=self.par['sella_steps'],
                                   fc_model_path=self.par['fc_model_path'],
                                   fc_task_name=self.par['fc_task_name'],
                                   fc_device=self.par['fc_device'],
                                   fc_compile=self.par.get('fc_compile', False),
                                   )

        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(species.nel, self.ppn))

        return job

    @staticmethod
    def _check_hir_definition(job, dihedral, has_result=False, geometry=None, atoms=None):
        """Do not relabel a saved scan after changing its torsion definition.

        Read literal input only, never execute a worker. This deliberately
        checks the defining atoms and, when requested, the literal initial
        geometry. Rigid rotations/translations of that input are equivalent.
        """
        import ast
        import re
        from pathlib import Path
        path = Path(job + '.py')
        if not path.exists():
            if not has_result:
                return
            raise ValueError(f'{job}: a cached HIR result has no saved scan input. '
                             'Run fresh scans in a new directory; existing results were preserved.')
        saved = None
        saved_geometry, saved_atoms = None, None
        try:
            for node in ast.parse(path.read_text()).body:
                if not isinstance(node, ast.Assign):
                    continue
                names = [n.id for n in node.targets if isinstance(n, ast.Name)]
                if 'base_0_fix' in names and isinstance(node.value, ast.ListComp):
                    saved = ast.literal_eval(node.value.generators[0].iter)
                elif isinstance(node.value, ast.Call) and getattr(node.value.func, 'id', None) == 'Atoms':
                    values = {key.arg: ast.literal_eval(key.value) for key in node.value.keywords
                              if key.arg in ('symbols', 'positions')}
                    saved_geometry, saved_atoms = values.get('positions'), values.get('symbols')
                elif 'kwargs' in names:
                    section = ast.literal_eval(node.value).get('addsec', '')
                    match = re.search(r'(?:^|tors\s+)(\d+)\s+(\d+)\s+(\d+)\s+(\d+)', section)
                    if match:
                        saved = list(map(int, match.groups()))
        except (ValueError, SyntaxError, TypeError, AttributeError):
            pass
        if saved is None or list(saved) not in (list(dihedral), list(dihedral)[::-1]):
            raise ValueError(f'{job}: saved HIR dihedral {saved} differs from requested {dihedral}. '
                             'Run fresh scans in a new directory; existing files were preserved.')
        if geometry is not None:
            from kinbot.molecular_symmetry import proper_rmsd
            source = np.asarray(saved_geometry, dtype=float)
            target = np.asarray(geometry, dtype=float)
            if (saved_atoms != list(map(str, atoms)) or source.shape != target.shape
                    or not np.all(np.isfinite(source))
                    or proper_rmsd(source, target) > 1.e-6):
                raise ValueError(f'{job}: saved HIR input geometry or atom order differs '
                                 'from the requested scan; existing files were preserved.')

    def qc_ring_conf(self, species, geom, fix, change, conf_idx, dih_idx):
        '''
        Creates a constrained geometry optimization input for the
        conformational search of cyclic structures and runs it.
        Makes use of Sella.

        qc: 'gauss', 'qchem', 'orca' or 'fc'
        wellorts: 0 for wells and 1 for saddle points
        conf_idx: index of ring conformer in the conformer search
        dih_idx: index of the dih for this conformer
        '''
        job = ('conf/' + conformer_name(species, self.par['bimol']) + '_r'
               + str(conf_idx).zfill(self.zf) + '_' + str(dih_idx).zfill(self.zf))

        self._prepare_stereochemistry(species)

        kwargs = self.get_qc_arguments(job, species.mult, species.charge, species.nel,
                                       ts=species.wellorts, step=1, max_step=1,
                                       hir=1)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        kwargs.pop('opt', None)
        kwargs.pop('chk', None)
        if getattr(self, 'theory_level', None) is None:
            kwargs['method'] = 'am1'
            kwargs['basis'] = ''

        if self.qc == 'gauss':
            code = 'gaussian'
            Code = 'Gaussian'
        elif self.qc == 'qchem':
            code = 'qchem'
            Code = 'QChem'
        elif self.qc == 'orca':
            code = 'orca'
            Code = 'ORCA'
        elif self.qc == 'fc':
            code = 'fairchem'
            Code = 'Fairchem'
        else:
            raise ValueError(f'Unexpected value for qc parameter: {self.qc}')
        if self.use_sella:
            template_file = f'{kb_path}/tpl/ase_sella_ring_conf.tpl.py'
        else:
            template_file = f'{kb_path}/tpl/ase_{self.qc}_ring_conf.tpl.py'
        skw = self.par['sella_kwargs'].copy()
        skw['internal'] = False
        template = open(template_file, 'r').read()
        template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   bimol=bool(self.par['bimol']),
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(species.atom),
                                   geom=plain_geometry(geom),
                                   fix=fix,
                                   change=change,
                                   ppn=min(species.nel, self.ppn),
                                   qc_command=self.qc_command,
                                   working_dir=os.getcwd(),
                                   code=code,  # Sella
                                   Code=Code,  # Sella
                                   sella_kwargs=skw, # internal turned off, constraints used instead
                                   fmax=self.par['sella_fmax'],
                                   steps=self.par['sella_steps'],
                                   fc_model_path=self.par['fc_model_path'],
                                   fc_task_name=self.par['fc_task_name'],
                                   fc_device=self.par['fc_device'],
                                   fc_compile=self.par.get('fc_compile', False),
                                   )

        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(species.nel, self.ppn))
        return 0

    def qc_conf(self, species, geom, index, semi_emp=0):
        '''
        Creates a geometry optimization input for the conformational search and runs it.
        qc: 'gauss', 'qchem', 'orca' or 'fc'
        wellorts: 0 for wells and 1 for saddle points
        index: >=0 for sampling, each job will get numbered with index
        '''
        if self.par['bimol'] and not species.wellorts:
            geom = geometry.perturb_geometry(geom)
        add = ''
        if semi_emp:
            add = 'semi_emp_'
        job = ('conf/' + conformer_name(species, self.par['bimol']) + '_'
               + add + str(index).zfill(self.zf))

        self._prepare_stereochemistry(species)

        self._guard_hydrogen_fragment(species, geom, job)
        if self._save_proton(job, species.atom, geom, species.charge, species.mult):
            return 0

        if species.wellorts:
            kwargs = self.get_qc_arguments(job, species.mult, species.charge, species.nel,
                                           ts=1, step=1, max_step=1)
        else:
            kwargs = self.get_qc_arguments(job, species.mult, species.charge, species.nel)
            if self.qc == 'gauss' and not self.use_sella:
                if self.par['opt'].casefold() == 'Tight'.casefold(): 
                    kwargs['opt'] = 'CalcFC, Tight'
                else:
                    kwargs['opt'] = 'CalcFC'

        if self.qc == 'gauss':
            code = 'gaussian'
            Code = 'Gaussian'
            # Gaussian MC conformers need their own existing Hessian for the
            # optical check; bimolecular saddles also retain their IRC source.
            if not ((self.par['bimol'] and species.wellorts)
                    or (getattr(self, 'theory_level', None) is not None and self.use_sella)
                    or (self.par.get('multi_conf_tst') and not self.use_sella and not semi_emp)):
                kwargs.pop('chk', None)
        elif self.qc == 'qchem':
            code = 'qchem'
            Code = 'QChem'
        elif self.qc == 'orca':
            code = 'orca'
            Code = 'ORCA'
        elif self.qc == 'fc':
            code = 'fairchem'
            Code = 'Fairchem'
        else:
            raise ValueError(f'Unexpected value for qc parameter: {self.qc}')
        
        if semi_emp and getattr(self, 'theory_level', None) is None:
            kwargs['method'] = self.l0_method
            kwargs['basis'] = ''
        if species.natom < 3:
            kwargs.pop('Symm', None)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        if self.use_sella:
            kwargs.pop('opt', None)
            kwargs.pop('freq', None)
            template_file = f'{kb_path}/tpl/ase_sella_opt_well.tpl.py'
        else:        
            template_file = f'{kb_path}/tpl/ase_{self.qc}_opt_well.tpl.py'
        template = open(template_file, 'r').read()
        template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   bimol=bool(self.par['bimol']),
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(species.atom),
                                   geom=plain_geometry(geom),
                                   ppn=min(species.nel, self.ppn),
                                   qc_command=self.qc_command,
                                   working_dir=os.getcwd(),
                                   code=code,    # Sella
                                   Code=Code,    # Sella
                                   order=species.wellorts,      # Sella
                                   sella_kwargs=self.par['sella_kwargs'],  # Sella
                                   fmax=self.par['sella_fmax'],
                                   steps=self.par['sella_steps'],
                                   fc_model_path=self.par['fc_model_path'],
                                   fc_task_name=self.par['fc_task_name'],
                                   fc_device=self.par['fc_device'],
                                   fc_compile=self.par.get('fc_compile', False),
                                   )
        
        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(species.nel, self.ppn))

        return 0

    def qc_freq(self, species, source_job, high_level=0):
        """Recover native frequencies/Hessian at the selected, fixed geometry.

        Native jobs can lack a checkpoint or printed Hessian. Keep their
        records intact and use a separate, same-level frequency calculation.
        """
        self._guard_hydrogen_fragment(species, species.geom, source_job)
        if self._save_proton(source_job, species.atom, species.geom, species.charge, species.mult):
            return source_job
        if ((self.use_sella and self.frequency_mode != 'native_hessian')
                or self.qc not in ('gauss', 'qchem')):
            raise ValueError(f'Missing stored Hessian for {source_job} ({self.qc}).')
        rows = list(self.db.select(name=source_job))
        source_id = rows[-1].id
        # Include the immutable source observation to avoid reusing a recovery
        # after the same optimization name has been calculated again.
        job = f'{source_job}_freq_recovery_{source_id}'
        kwargs = self.get_qc_arguments(job, species.mult, species.charge,
            species.nel, ts=species.wellorts, step=1, max_step=1,
            high_level=high_level)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        kwargs.pop('opt', None)
        if self.qc == 'gauss':
            # Recovery has no predecessor checkpoint under its new job name.
            # Preserve electronic-state choices (e.g. broken-symmetry Mix).
            guess = kwargs.get('guess')
            if isinstance(guess, str):
                options = [option.strip() for option in guess.strip('()').split(',')
                           if option.strip().lower() != 'read']
                if any(options):
                    kwargs['guess'] = ','.join(options)
                else:
                    kwargs.pop('guess', None)
            kwargs.update(freq='', chk=os.path.basename(job), label=job)
            template_file = f'{kb_path}/tpl/ase_gauss_opt_well.tpl.py'
        else:
            kwargs.update(jobtype='freq', vibman_print='4', xc_grid='3',
                          label=job + '_freq')
            template_file = f'{kb_path}/tpl/ase_qchem_freq.tpl.py'
        with open(template_file) as handle:
            template = handle.read().format(label=job, kwargs=kwargs,
                atom=plain_symbols(species.atom), geom=plain_geometry(species.geom),
                ppn=min(species.nel, self.ppn), qc_command=self.qc_command,
                working_dir=os.getcwd())
        with open(job + '.py', 'w') as handle:
            handle.write(template)
        self.submit_qc(job, min(species.nel, self.ppn))
        return job

    def qc_aie(self, species, geom, ext):
        '''
        Sets up AIE calculations. Currently results are not digested by KinBot.
        Only for well, not for saddles!
        qc: 'gauss', 'qchem', 'orca' or 'fc'
        index: the index of the conformer as in conf search
        '''
        if exceptions.is_proton(species.atom, species.charge, species.mult):
            logger.info('Skipping ionization of H+: it has no electron to remove.')
            return 0
        self._prepare_stereochemistry(species)
        job0 = f'aie/{routing_name(species)}_AIE0_{ext}'  # neutral
        job1 = f'aie/{routing_name(species)}_AIE1_{ext}'  # cation
        ion_mult = {1: 2, 2: 1, 3: 2}[species.mult]
        states = ((job0, species.charge, species.mult, species.nel),
                  (job1, species.charge + 1, ion_mult, species.nel - 1))
        for job, charge, mult, electrons in states:
            if self._save_proton(job, species.atom, geom, charge, mult):
                continue
            kwargs = self.get_qc_arguments(job, mult, charge, electrons, aie=1)
            with open(f'{kb_path}/tpl/ase_{self.qc}_opt_well.tpl.py') as handle:
                template = handle.read().format(label=job, kwargs=kwargs,
                    atom=plain_symbols(species.atom), geom=plain_geometry(geom),
                    ppn=min(electrons, self.ppn), qc_command=self.qc_command,
                    working_dir=os.getcwd())
            with open(f'{job}.py', 'w') as handle:
                handle.write(template)
            self.submit_qc(job, min(electrons, self.ppn))

        return 0

    def qc_opt(self, species, geom, high_level=0, mp2=0, ext=None, 
               fdir=None, do_vdW=False, initial_product=False):
        '''
        Creates a geometry optimization input and runs it.
        '''
        if self.par['bimol']:
            geom = geometry.perturb_geometry(geom)
        #if mp2 and (self.qc == 'fc' or self.qc == 'orca'):
        #    return 0
        if do_vdW:
            if high_level:
                job = f'{species.name}_high'
        elif ext is None:
            job = routing_name(species) + ('_product' if initial_product else '_well')
            if high_level:
                job = routing_name(species) + '_well_high'
            if mp2:
                job = routing_name(species) + '_well_mp2'
        else:
            job = routing_name(species) + ext

        if fdir is not None:
            job = f'{fdir}/{job}'

        if not do_vdW:
            self._prepare_stereochemistry(species)

        if not do_vdW and not getattr(species, 'wellorts', 0):
            from kinbot.stereo_routing import guard_well_job
            guard_well_job(self, species, geom, job, initial_product=initial_product)

        if self._save_proton(job, species.atom, geom, species.charge, species.mult):
            return 0

        # TODO: Code exceptions into their own function/py script that opt can call.
        # TODO: Fix symmetry numbers for calcs as well if needed
        mult = exceptions.get_multiplicity(species.chemid, species.mult)

        kwargs = self.get_qc_arguments(job, mult, species.charge, species.nel,
                                       high_level=high_level)
        if self.qc != 'qchem' and 'opt' not in kwargs:
            kwargs['opt'] = ''

        if self.qc == 'gauss':
            code = 'gaussian'
            Code = 'Gaussian'
            if self.par['opt'].casefold() == 'Tight'.casefold(): 
                kwargs['opt'] = 'CalcFC, Tight'
            else:
                kwargs['opt'] = 'CalcFC'
        elif self.qc == 'qchem':
            code = 'qchem'
            Code = 'QChem'
        elif self.qc == 'orca':
            code = 'orca'
            Code = 'ORCA'
        elif self.qc == 'fc':
            code = 'fairchem'
            Code = 'Fairchem'
        else:
            raise ValueError(f'Unexpected value for qc parameter: {self.qc}')
        
        if mp2:
            kwargs['method'] = self.scan_method
            kwargs['basis'] = self.scan_basis
        if high_level and self.qc == 'gauss' and self.opt:
            kwargs['opt'] = 'CalcFC, {}'.format(self.opt)
        if species.natom < 3:
            kwargs.pop('Symm', None)
        # the integral is set in the get_qc_arguments parts, bad design
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        if self.use_sella:
            kwargs.pop('opt', None)
            kwargs.pop('freq', None)
            template_file = f'{kb_path}/tpl/ase_sella_opt_well.tpl.py'
        else:
            template_file = f'{kb_path}/tpl/ase_{self.qc}_opt_well.tpl.py'
        
        template = open(template_file, 'r').read()
        template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   bimol=bool(self.par['bimol']),
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(species.atom),
                                   geom=plain_geometry(geom),
                                   ppn=min(species.nel, self.ppn),
                                   qc_command=self.qc_command,
                                   working_dir=os.getcwd(),
                                   code=code,    # Sella
                                   Code=Code,    # Sella
                                   order=0,      # Sella
                                   sella_kwargs=self.par['sella_kwargs'], # Sella
                                   fmax=self.par['sella_fmax'],
                                   steps=self.par['sella_steps'],
                                   charge=species.charge,
                                   spin=species.mult,
                                   fc_model_path=self.par['fc_model_path'],
                                   fc_task_name=self.par['fc_task_name'],
                                   fc_device=self.par['fc_device'],
                                   fc_compile=self.par.get('fc_compile', False),
                                   )

        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(species.nel, self.ppn))
        return 0

    def _bimol_template_values(self, job, species, calculator_kwargs=None):
        """Return calculator and convergence settings for both L0 worker types."""
        settings = self.par['bimol_search_kwargs'].copy()
        settings.update({
            'sella_fmax': self.par['sella_fmax'],
            'sella_steps': self.par['sella_steps'],
            'optical_population': self.par.get('optical_population', 'specified'),
        })
        if calculator_kwargs is None:
            kwargs = self.get_qc_arguments(
                job, species.mult, species.charge, species.nel)
            kwargs.pop('freq', None)
            kwargs.pop('opt', None)
            if self.qc == 'qchem':
                kwargs['jobtype'] = None
            kwargs = self.merge_kwargs(kwargs)
        else:
            kwargs = calculator_kwargs
        module, code = {
            'gauss': ('kinbot.ase_modules.calculators.gaussian', 'Gaussian'),
            'qchem': ('kinbot.ase_modules.calculators.qchem', 'QChem'),
            'orca': ('kinbot.ase_modules.calculators.orca', 'ORCA'),
            'fc': ('', ''),
        }[self.qc]
        values = {
            'label': job,
            'done_file': job + '.done',
            'atom': plain_symbols(species.atom),
            'atom_a': plain_symbols(species.fragA.atom),
            'atom_b': plain_symbols(species.fragB.atom),
            'isotope_labels': [list(map(int, getattr(fragment, 'isotopes', [0] * fragment.natom)))
                              for fragment in (species.fragA, species.fragB)],
            'charge': species.charge,
            'mult': species.mult,
            'charge_a': species.fragA.charge,
            'mult_a': species.fragA.mult,
            'charge_b': species.fragB.charge,
            'mult_b': species.fragB.mult,
            'l0_qc': self.qc,
            'calculator_module': module,
            'calculator_class': code,
            'calculator_kwargs': kwargs,
            'qc_command': self.qc_command,
            'ppn': min(species.nel, self.ppn),
            'model': self.par['fc_model_path'],
            'task': self.par['fc_task_name'],
            'device': self.par['fc_device'],
            'fc_compile': self.par.get('fc_compile', False),
            'search_kwargs': settings,
        }
        return values

    def _bimol_single_point_kwargs(self, job, species):
        kwargs = self.get_qc_arguments(job, species.mult, species.charge, species.nel)
        for key in ('charge', 'mult', 'multiplicity'):
            kwargs.pop(key, None)
        kwargs = self.merge_kwargs(kwargs)
        # The pair and its isolated radicals have different spin states.
        # A calculator override for the pair must not change a fragment.
        kwargs['charge'] = species.charge
        kwargs.pop('mult', None)
        kwargs.pop('multiplicity', None)
        kwargs['multiplicity' if self.qc == 'qchem' else 'mult'] = species.mult
        kwargs.pop('freq', None)
        kwargs.pop('opt', None)
        if self.qc == 'qchem':
            kwargs['jobtype'] = None
        return kwargs

    def _write_bimol_job(self, job, template_name, values, species):
        os.makedirs(os.path.dirname(job), exist_ok=True)
        os.makedirs(os.path.join('perm', os.path.dirname(job)), exist_ok=True)
        template_file = f'{kb_path}/tpl/{template_name}'
        with open(template_file) as handle:
            template = handle.read().format(**values)
        with open(f'{job}.py', 'w') as handle:
            handle.write(template)
        return self.submit_qc(job, min(species.nel, self.ppn))

    def qc_bimol_search(self, reaction, attempt=0, start_after=None, sequential=None):
        """Submit an L0 candidate search for a bimolecular channel."""
        from kinbot.bimol import search_job

        species = reaction.species
        if sequential is None:
            sequential = self.par['bimol_search_kwargs'].get('sequential', True)
        job = search_job(reaction.instance_name, attempt, sequential=sequential)
        values = self._bimol_template_values(job, species)
        values.update(reaction.get_bimol_search_data())
        # The continuation controller must poll the same job and search policy
        # that this worker executes, including after a failed reverse addition.
        values['search_kwargs']['sequential'] = bool(sequential)
        values['search_kwargs']['equivalent_bond_changes'] = values.get('equivalent_bond_changes', [])
        values.update({
            'reaction_name': reaction.instance_name,
            'pose_directory': (os.path.join('bimol', reaction.instance_name, 'all_poses')
                               if not sequential and getattr(reaction, 'addition_fallback', False)
                               else os.path.join('bimol', reaction.instance_name)),
            'reactant_geom': np.asarray(species.geom).tolist(),
            'instance': list(reaction.instance),
            'conformers_a': [np.asarray(species.fragA.geom).tolist()],
            'conformers_b': [np.asarray(species.fragB.geom).tolist()],
            'start_after': start_after,
        })
        values['search_kwargs'].update({
            'bimol_ts_rmsd': self.par['bimol_ts_rmsd'],
            'bimol_energy_tolerance': self.par['bimol_energy_tolerance'],
            'allow_reflection': getattr(reaction, 'allow_reflection', True),
        })
        return self._write_bimol_job(
            job, 'ase_bimol_search.tpl.py', values, species)

    def qc_bimol_irc(self, reaction, candidate):
        """Submit L0 IRC validation for one unique saddle candidate."""
        from kinbot.bimol import validation_job

        species = reaction.species
        workdir = candidate['validation_directory']
        job = validation_job(workdir)
        values = self._bimol_template_values(job, species)
        values.update(reaction.get_bimol_search_data())
        values['search_kwargs']['equivalent_bond_changes'] = values.get('equivalent_bond_changes', [])
        values.update({
            'geom': candidate['candidate']['geometry'],
            'geom_a': np.asarray(species.fragA.geom).tolist(),
            'geom_b': np.asarray(species.fragB.geom).tolist(),
            'workdir': workdir,
        })
        return self._write_bimol_job(
            job, 'ase_bimol_irc.tpl.py', values, species)

    def _barrierless_calculator_kwargs(self, job, species):
        if self.qc == 'qchem':
            # Preserve the job labels used by existing barrierless searches.
            from kinbot.ase_modules.calculators.qchem import scratch_id
            job += '_' + scratch_id(job)
        kwargs = self._bimol_single_point_kwargs(job, species)
        if self.qc == 'orca':
            kwargs['directory'] = job + '_orca'
        elif self.qc in ('gauss', 'qchem'):
            kwargs['label'] = job
        return kwargs

    def qc_barrierless_fragments(self, species, previous=None):
        """Prepare the isolated fragments once before submitting their orientations."""
        import json
        from pathlib import Path
        from kinbot.bimol import _json
        from kinbot.bimol_association import settings, L1_ORIENTATION_POLICY, search_directory, report_path
        level = getattr(self, 'theory_level', None) or ('l1' if previous else 'l0')
        options = settings(self.par.get('bimol_barrierless_kwargs', {}))
        directory = search_directory() / level
        job = str(directory / 'barrierless_fragments')
        report_file = report_path(directory)
        if report_file.exists():
            report = json.loads(report_file.read_text())
            if report['options']['max_poses'] > options['max_poses']:
                raise ValueError('Association pose budget was reduced below the saved calculation; use the recorded budget.')
            if previous is not None and report.get('orientation_policy') != L1_ORIENTATION_POLICY:
                raise ValueError('The saved L1 association search may have skipped orientations '
                                 'after finding a product. Preserve its results and use a fresh directory.')
        values = self._bimol_template_values(job, species,
            calculator_kwargs=self._barrierless_calculator_kwargs(job, species))
        a = (previous['conformers_a'] if previous else
             [species.fragA.geom])
        b = (previous['conformers_b'] if previous else
             [species.fragB.geom])
        payload = dict(conformers_a=np.asarray(a).tolist(), conformers_b=np.asarray(b).tolist(),
            kind='fragments', overrides={key: value for key, value in options.items() if key != 'max_poses'},
            directory=str(directory))
        values.update(payload=payload, reactant_geom=np.asarray(species.geom).tolist())
        values['fragment_kwargs'] = [self._barrierless_calculator_kwargs(
            job+f'_fragment_{index}', fragment)
            for index, fragment in enumerate((species.fragA, species.fragB))]
        from kinbot.bimol_scission import _fragment_labels
        from kinbot.profiled_qc import _profile_payload, _backend_parameters
        from kinbot.theory import resolve_profiles
        labels = _fragment_labels(species)
        payload['fragment_labels'] = [{key: [int(value) for value in getattr(fragment, key)]
            for key in ('isotopes', 'formal_charges') if hasattr(fragment, key)}
            for fragment in (species.fragA, species.fragB)]
        values['fragment_labels'] = payload['fragment_labels']
        profile = getattr(self, 'theory_profile', None)
        if profile is None:
            profile = resolve_profiles(self.par)['l1']
        theory = _profile_payload(profile, self.par)
        generated = _backend_parameters(self.par, profile)['calc_kwargs']
        overrides = {key: value for key, value in self.par.get('calc_kwargs', {}).items()
                     if key not in generated or generated[key] != value}
        removed = sorted(key for key in profile.calculator_kwargs
                         if key not in self.par.get('calc_kwargs', {}))
        if overrides or removed:
            theory['backend_overrides'] = dict(values=overrides, removed=removed)
        theory.update(effective_method=self.method, effective_basis=self.basis)
        record = dict(payload=payload, atom=plain_symbols(species.atom), charge=species.charge,
                      spin=species.mult, calculator=values['calculator_kwargs'],
                      model=values['model'], task=values['task'],
                      fragment_kwargs=values['fragment_kwargs'],
                      theory=theory, atom_labels=labels)
        # Reuse the ordinary scientific theory record. Executable paths,
        # device and generated resource keywords remain worker provenance.
        search_input = dict(atom=plain_symbols(species.atom), charge=species.charge,
            spin=species.mult, conformers_a=payload['conformers_a'],
            conformers_b=payload['conformers_b'],
            fragment_states=[(fragment.charge, fragment.mult)
                             for fragment in (species.fragA, species.fragB)],
            atom_labels=labels,
            options={key: value for key, value in options.items() if key != 'max_poses'},
            theory=theory, model=values['model'], task=values['task'])
        search_input = json.loads(json.dumps(search_input))
        common = directory / 'search_input.json'
        if common.exists():
            saved = json.loads(common.read_text())
            if 'theory' not in saved:
                raise ValueError(f'{job}: saved association input lacks the scientific theory record; '
                                 'preserve its files and use a fresh directory.')
            if saved != search_input:
                raise ValueError(f'{job}: association calculation settings changed; use a fresh directory.')
        common.parent.mkdir(parents=True, exist_ok=True)
        if not common.exists():
            if any(directory.glob('fragment_*')) or any(directory.glob('p[0-9]*')):
                raise ValueError(f'{directory}: existing barrierless calculations lack their scientific theory record.')
            _json(common, search_input)
        path = Path(job+'_input.json')
        record = json.loads(json.dumps(record))
        if path.exists():
            saved = json.loads(path.read_text())
            fields = ('payload', 'atom', 'charge', 'spin', 'theory', 'atom_labels')
            if any(saved.get(key) != record.get(key) for key in fields):
                raise ValueError(f'{job}: association input changed; use a fresh calculation directory.')
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            _json(path, record)
        if self.check_qc(job) in ('normal', 'error', 'running'):
            return job
        self._write_bimol_job(job, 'ase_bimol_barrierless.tpl.py', values, species)
        return job

    def qc_barrierless_orientation(self, species, job, payload):
        """Submit one rigid orientation, with independent calculator files."""
        from pathlib import Path
        import json
        from kinbot.bimol import _json

        path = Path(job + '_input.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            if json.loads(path.read_text()) != payload:
                raise ValueError(f'{job}: saved barrierless orientation differs from the requested one.')
        else:
            if Path(job + '.py').exists() or Path(job + '.done').exists():
                raise ValueError(f'{job}: worker input is missing; cannot verify the saved orientation.')
            _json(path, payload)
        if self.check_qc(job) != 0:
            return
        kwargs = self._barrierless_calculator_kwargs(job, species)
        values = self._bimol_template_values(job, species, calculator_kwargs=kwargs)
        values.update(payload=payload, reactant_geom=np.asarray(species.geom).tolist(),
                      fragment_labels=[{key: [int(v) for v in getattr(frag, key)]
                          for key in ('isotopes', 'formal_charges') if hasattr(frag, key)}
                          for frag in (species.fragA, species.fragB)], fragment_kwargs=[])
        self._write_bimol_job(job, 'ase_bimol_barrierless.tpl.py', values, species)

    def qc_opt_ts(self, species, geom, high_level=0, ext=None, fdir=None):
        '''Creates a ts optimization input and runs it
        '''

        job = str(species.name)
        if ext is None:
            if high_level:
                job += '_high'
        else:
            job += ext

        if fdir is not None:
            job = f'{fdir}/{job}'

        kwargs = self.get_qc_arguments(
            job, species.mult, species.charge, species.nel, ts=1,
            step=1, max_step=1, high_level=high_level)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        if self.qc == 'gauss':
            code = 'gaussian'
            Code = 'Gaussian'
        elif self.qc == 'qchem':
            code = 'qchem'
            Code = 'QChem'
        elif self.qc == 'orca':
            code = 'orca'
            Code = 'ORCA'
        elif self.qc == 'fc':
            code = 'fairchem'
            Code = 'Fairchem'
        else:
            raise ValueError(f'Unrecognized qc option: {self.qc}')
        
        if self.use_sella:
            kwargs.pop('addsec', None)
            kwargs.pop('opt', None)
            kwargs.pop('freq', None)
            template_file = f'{kb_path}/tpl/ase_sella_ts_end.tpl.py'
        else:
            template_file = f'{kb_path}/tpl/ase_{self.qc}_ts_end.tpl.py'
        template = open(template_file, 'r').read()
        template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   bimol=bool(self.par['bimol']),
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(species.atom),
                                   geom=plain_geometry(geom),
                                   ppn=min(species.nel, self.ppn),
                                   qc_command=self.qc_command,
                                   working_dir=os.getcwd(),
                                   code=code, # Sella
                                   Code=Code, # Sella
                                   sella_kwargs=self.par['sella_kwargs'], # Sella
                                   fmax=self.par['sella_fmax'],
                                   steps=self.par['sella_steps'],
                                   fc_model_path=self.par['fc_model_path'],
                                   fc_task_name=self.par['fc_task_name'],
                                   fc_device=self.par['fc_device'],
                                   fc_compile=self.par.get('fc_compile', False),
                                   )

        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(species.nel, self.ppn))

        return 0

    def qc_vts_frag(self, frag):
        '''
        Runs VTS fragment optimization
        '''

        job = f'vrctst/{routing_name(frag)}_vts'
        self._prepare_stereochemistry(frag)
        self._guard_hydrogen_fragment(frag, frag.geom, job)
        if self._save_proton(job, frag.atom, frag.geom, frag.charge, frag.mult):
            return job
        mult = exceptions.get_multiplicity(frag.chemid, frag.mult)
        kwargs = self.get_qc_arguments(job, mult, frag.charge, frag.nel, vts=1)
        # Add chk to fragments only
        kwargs['chk'] = f'{routing_name(frag)}_vts'

        if self.qc != 'gauss':
            raise ValueError(f'Only implemeted for Gaussian. Instead I got: {self.qc}')

        if frag.natom < 3:
            kwargs.pop('Symm', None)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)

        template_file = f'{kb_path}/tpl/ase_{self.qc}_opt_well.tpl.py'
        template = open(template_file, 'r').read()
        template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                   kwargs=kwargs,
                                   atom=plain_symbols(frag.atom),
                                   geom=plain_geometry(frag.geom),
                                   qc_command=self.qc_command,
                                   working_dir=os.getcwd(),
                                   )  # TODO add sella keywords

        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(frag.nel, self.ppn))
        
        return job 

    def qc_vts(self, reac, geom, step, equiv, asymptote, step0_geom):
        '''
        Creates a geometry optimization along a scan and runs it.
        reac: full reaction object
        '''

        if not asymptote:
            job = f'vrctst/{reac.instance_name}_vts_pt{str(step).zfill(2)}'
        else:
            job = f'vrctst/{reac.instance_name}_vts_pt_asymptote'
        self._prepare_stereochemistry(reac.species)
        mult = exceptions.get_multiplicity(reac.species.chemid, reac.species.mult)
        kwargs = self.get_qc_arguments(job, mult, reac.species.charge, reac.species.nel, vts=1)

        if self.qc == 'gauss' and not self.par['vrc_tst_scan_sella']:
            kwargs['addsec'] = f'{reac.scan_coo[0]+1} {reac.scan_coo[1]+1} F\n'
        
        if reac.species.natom < 3:
            kwargs.pop('Symm', None)
        if self.par['calc_kwargs']:
            kwargs = self.merge_kwargs(kwargs)
        
        if self.par['vrc_tst_scan_sella']:  # TODO sella globally
            kwargs.pop('opt', None)
            if self.qc == 'gauss':
                code = 'gaussian'
                Code = 'Gaussian'
            else:
                raise ValueError(f'Currently only Gaussian is supported: {self.qc}')
            template_file = f'{kb_path}/tpl/ase_sella_vts.tpl.py'
            template = open(template_file, 'r').read()
            template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                       scan_coo=reac.scan_coo,
                                       bonds=reac.irc_prod.bondlist,
                                       kwargs=kwargs,
                                       atom=plain_symbols(reac.species.atom),
                                       init_geom=plain_geometry(geom),
                                       qc_command=self.qc_command,
                                       working_dir=os.getcwd(),
                                       vts_ang_dev=self.par['vts_ang_dev'],
                                       scan_deviation=self.par['vrc_tst_scan_deviation'],
                                       frag_maps=list([list(rm) for rm in reac.maps]),
                                       froz_A_geom=plain_geometry(reac.products[0].geom),
                                       froz_A_atom=reac.products[0].atom,
                                       froz_B_geom=plain_geometry(reac.products[1].geom),
                                       froz_B_atom=reac.products[1].atom,
                                       code=code,
                                       Code=Code,
                                       sella_kwargs=self.par['sella_kwargs'],  # Sella
                                       equiv=equiv,
                                       asymptote=asymptote,
                                       frag_bonds_0=list([list(b) for b in reac.products[0].bond01]),
                                       frag_bonds_1=list([list(b) for b in reac.products[1].bond01]),
                                       step0_geom=step0_geom
                                       )

        else:
            template_file = f'{kb_path}/tpl/ase_{self.qc}_vts.tpl.py'
            template = open(template_file, 'r').read()
            template = template.format(label=job, frequency_mode=self.frequency_mode,
                                   optimizer=self.optimizer,
                                   profiled=getattr(self, 'theory_level', None) is not None,
                                       scan_coo=reac.scan_coo,
                                       bonds=reac.irc_prod.bondlist,
                                       kwargs=kwargs,
                                       atom=plain_symbols(reac.species.atom),
                                       init_geom=plain_geometry(geom),
                                       qc_command=self.qc_command,
                                       working_dir=os.getcwd(),
                                       scan_deviation=self.par['vrc_tst_scan_deviation'],
                                       frag_maps=list([list(rm) for rm in reac.maps]),
                                       froz_A_geom=plain_geometry(reac.products[0].geom),
                                       froz_A_atom=reac.products[0].atom,
                                       froz_B_geom=plain_geometry(reac.products[1].geom),
                                       froz_B_atom=reac.products[1].atom,
                                       )

        with open(f'{job}.py', 'w') as f:
            f.write(template)

        self.submit_qc(job, min(reac.species.nel, self.ppn))
        return job 

    def invalidate_qc(self, job):
        """Retire a completed result before a HIR restart, for every backend.

        Preserve database observations and archive output/checkpoint files.
        A database marker also invalidates backends without a completion log.
        Queued/running jobs must never be invalidated.
        """
        if self.check_qc(job) == 'running':
            raise ValueError(f'Cannot invalidate a running calculation: {job}')
        rows = list(self.db.select(name=job))
        if not rows:
            return
        previous = rows[-1]
        marker = self.db.write(previous.toatoms(), name=job, data={
            'status': 0, 'reason': 'HIR restart', 'supersedes_row_id': previous.id})
        self._archive_outputs(job, marker)
        self.job_ids.pop(job, None)

    @staticmethod
    def _archive_outputs(job, marker):
        for suffix in ('.log', '.out', '_sella.log', '.chk', '.fchk', '_freq.out'):
            path = job + suffix
            if os.path.isfile(path):
                os.replace(path, f'{path}.restart_{marker}')

    def publish_result(self, source, target, chemical_context=None):
        """Copy an accepted result and its native outputs to a conventional name.

        The normal database row is written last. An interrupted copy leaves an
        incomplete result, rather than pairing new properties with old files.
        Original calculations and earlier conventional outputs are preserved.
        """
        if source.name == target:
            return source.id
        rows = list(self.db.select(name=target))
        if (rows and rows[-1].data.get('status') == 'normal'
                and rows[-1].data.get('copied_from_job') == source.name
                and rows[-1].data.get('copied_from_row_id') == source.id):
            return rows[-1].id
        if self.check_qc(target) == 'running':
            raise ValueError(f'Cannot publish over a running calculation: {target}')
        os.makedirs(os.path.dirname(target) or '.', exist_ok=True)
        from uuid import uuid4
        record = copy.copy(source)
        # ASE requires a different identifier for every database row. Copy
        # calculator metadata, but do not reuse the source row's identifier.
        record.unique_id = uuid4().hex
        marker = self.db.write(record, name=target, data={
            'status': 0, 'reason': RESULT_PUBLICATION_PENDING})
        self._archive_outputs(target, marker)
        for suffix in ('.log', '.out', '_sella.log', '.chk', '.fchk', '_freq.out'):
            if os.path.isfile(source.name + suffix):
                copyfile(source.name + suffix, target + suffix)
        data = dict(source.data)
        if chemical_context is not None:
            data['chemical_context'] = chemical_context
        # conf/<name>_low records the number of conformers of the finished
        # search; a published refinement of that conformer must keep it.
        previous = [row.data.get('nconf') for row in rows if row.data.get('nconf')]
        if previous and 'nconf' not in data:
            data['nconf'] = previous[-1]
        # toatoms() retains calculated properties but loses ASE method settings.
        if self.par.get('bimol'):
            from kinbot.calculation import calculation_details
            data.update(calculation_details(source))
        data.update(copied_from_job=source.name, copied_from_row_id=source.id)
        keys = dict(source.key_value_pairs, name=target)
        record.unique_id = uuid4().hex
        result = self.db.write(record, key_value_pairs=keys, data=data)
        self.job_ids.pop(target, None)
        return result

    def _bimolecular_worker(self, job):
        """Include product-first workers in bimolecular path and failure handling."""
        return bool(self.par.get('bimol') and (
            job.startswith(('bimol/', 'product_spin/', 'pi_scission_'))
            or '_pi_adduct_' in job))

    def submit_qc(self, job, nproc, singlejob=1, jobtype=None):
        '''Submit a job to the queue, unless the job:
            * has finished with Normal termination
            * has finished with Error termination
            * is currently running
        However, if the optional parameter singlejob is set to zero, then
        the job is run only if it has finished earlier with normal termination.
        This is for continuations, when the continuing jobs overwrite each other.
        If the number of jobs in the queue is larger than the user-set limit,
        KinBot will park here until resources are freed up.
        '''
        # if the logfile already exists, copy it with another name

        logger.debug(f'checking {job}')
        check = self.check_qc(job)
        if singlejob == 1:
            if check != 0:
                return 0
        else:
            if check == 'running':
                return 0

        if self.queue_job_limit > 0:
            self.limit_jobs()

        try:
            if jobtype == 'am1' and self.par['q_temp_am1']:
                template_head_file = self.par['q_temp_am1']
            elif job.endswith('mp2') and self.par['q_temp_mp2']:
                template_head_file = self.par['q_temp_mp2']
            elif job.endswith('high') and self.par['q_temp_hi']:
                template_head_file = self.par['q_temp_hi']
            elif self.par['queue_template'] == '':
                template_head_file = f'{kb_path}/tpl/{self.queuing}.tpl'
            else:
                template_head_file = self.par['queue_template']
        except OSError:
            logger.error('KinBot does not recognize queuing system {}.'.format(self.queuing))
            logger.error('Or no file is found at {}.'.format(self.par['queue_template']))
            logger.error('Exiting')
            sys.exit()

        if self.queuing == 'local':
            err_msg = f'Job {job} is missing in the database or the output ' \
                      'file is not present. Unable to run calculations when ' \
                      'queuing is \'local\'. To ignore calculations that have ' \
                      'not finished set "error_missing_local" to False.'
            if self.par['error_missing_local']:
                logger.error(err_msg)
                raise FileNotFoundError(err_msg)
            else:
                logger.warning(err_msg)
                return -1

        template_file = f'{kb_path}/tpl/{self.queuing}_python.tpl'
        # These workers keep their inputs and results below the calculation
        # directory, including when a custom queue header changes directory.
        root_worker = QuantumChemistry._bimolecular_worker(self, job)
        if self.qc == 'orca' and not root_worker:
            python_file = f'{os.path.basename(job)}.py'
        else:
            python_file = f'{job}.py'
        job_template = open(template_head_file, 'r').read()
        if root_worker:
            job_template += '\ncd ' + shlex.quote(os.getcwd()) + ' || exit 1\n'
        job_template += open(template_file, 'r').read()
        if self.qc == 'orca' and not root_worker:
            if 'hir' not in job: 
                job_template += '\ncp -r $SCRATCH_DIR/* $SLURM_SUBMIT_DIR/.\ncd /scratch/$USER\nrm -rf $SCRATCH_DIR'
            else:
                job_template += '\ncp -r $SCRATCH_DIR/* $SLURM_SUBMIT_DIR/hir/.\ncd /scratch/$USER\nrm -rf $SCRATCH_DIR'

        if self.queuing == 'pbs':
            job_template = job_template.format(name=job, ppn=max(1, nproc), queue_name=self.queue_name,
                                               errdir='perm', python_file=python_file, arguments='')
        elif self.queuing == 'slurm':
            job_template = job_template.format(name=job, ppn=max(1, nproc), queue_name=self.queue_name, errdir='perm',
                                               slurm_feature=self.slurm_feature, python_file=python_file, arguments='')
        else:
            logger.error('KinBot does not recognize queuing system {}.'.format(self.queuing))
            logger.error('Exiting')
            sys.exit()

        qu_file = '{}{}'.format(job, constants.qext[self.queuing])
        with open(qu_file, 'w') as f_out_qu:
            f_out_qu.write(job_template)

        command = [constants.qsubmit[self.queuing], job + constants.qext[self.queuing]]
        # Count before launching: most backends write their row from inside
        # the job, and a fast one can finish before the submission returns.
        rows_before = sum(1 for _ in self.db.select(name=job))
        irc_product = job.endswith(('_IRC_F', '_IRC_R'))
        if irc_product:
            # A killed path can leave a product pickle that the driver never
            # read. Count that geometry with the old attempt before retrying.
            if Path(job + '_prod.pkl').is_file():
                QuantumChemistry._check_qc(self, job + '_prod')
            product_rows_before = self.db.count(name=job + '_prod')
        process = subprocess.Popen(command, shell=False, stdout=subprocess.PIPE, stdin=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err = process.communicate()
        out = out.decode()
        err = err.decode()
        try:
            if self.queuing == 'pbs':
                # Keep an array ID (17[] or 17[2]); qstat also prints the server suffix.
                pid = out.splitlines()[0].strip().partition('.')[0]
            elif self.queuing == 'slurm':
                pid = out.split('\n')[0].split()[3]
        except:
            msg = 'Something went wrong when submitting a job'
            msg += 'This is the standard output:\n' + out
            msg += '\nThis is the standard error:\n' + err
            logger.error(msg)
            sys.exit()
        self.job_ids[job] = pid
        # Product and frequency calculations call submit_qc on every poll.
        # A lost job must not look like a request to start a fresh calculation.
        if not hasattr(self, '_single_job_ids'):
            self._single_job_ids = {}
        if singlejob:
            self._single_job_ids[job] = pid
        else:
            self._single_job_ids.pop(job, None)
        if not hasattr(self, '_rows_at_submit'):
            self._rows_at_submit = {}
        self._rows_at_submit[job] = rows_before
        if irc_product:
            self._rows_at_submit[job + '_prod'] = product_rows_before
            self._restored_ircs.discard(job)
            # One queued worker writes both rows. A restarted controller must
            # distinguish its new product from the previous IRC's minimum.
            from kinbot.bimol import _json
            try:
                _json(Path(job + '.submission.json'), dict(job_id=pid,
                      path_rows=rows_before, product_rows=product_rows_before))
            except OSError as exc:
                # Submission already succeeded. This process still knows both row counts.
                logger.warning('%s: could not save IRC restart information for job %s. '
                               'Check the files before restarting KinBot. %s', job, pid, exc)

        now = datetime.now()
        logger.debug(f'SUBMITTED {job} on {now.ctime()}')
        return 1  # important to keep it 1, this is the natural counter of jobs submitted

    def get_qc_geom(self,
                    job,
                    natom,
                    wait=0,
                    allow_error=0,
                    previous=0,
                    reorder: bool = False):
        '''
        Get the geometry from the ase database file.
        Returns it, with the following conditions about the status of the job.
        If wait = 0, return an (1, empty array) when the job is still running (instead of the geometry).
        If wait = 1, wait for the job to finish.
        If wait = 2, return the last geometry while the job is still running.
            This option is to monitor the formation of bimolecular products.
        If allow_error = 0, do not read the final geometry if the status is not 'normal'
        if allow_error = 1, read the geometry even though there is an error in the output file
            This option is to read the final IRC geometry when it did not converge
        If previous = 0, read the last geometry, this is the normal behaviour
        if previous = 1, read the geometry before the last one, this is needed in scan types so
            that the max energy point is taken, not the one after that
        '''
        geom = np.zeros((natom, 3))
        atoms = np.full(natom, 'H')
        check = self.check_qc(job)
        if check == 'error' and not allow_error:
            if reorder:
                return -1, geom, atoms
            else:
                return -1, geom
        status = 0
        while 1:
            check = self.check_qc(job)
            if check == 'running':
                if wait == 1:
                    time.sleep(1)
                elif wait == 2:
                    status = 2
                    break
                else:
                    if reorder:
                        return 1, geom, atoms
                    else:
                        return 1, geom
            else:
                break
        if check == 'missing':
            return (-1, geom, atoms) if reorder else (-1, geom)
        if check != 'normal':
            if not allow_error:
                if wait != 2:
                    if reorder:
                        return -1, geom, atoms
                    else:
                        return -1, geom

        # A failed IRC can supply its last geometry. A row from a previous
        # submission cannot stand in for an interrupted attempt.
        rows = list(self.db.select(name=job))
        before = getattr(self, '_rows_at_submit', {}).get(job, 0)
        if len(rows) <= previous or (allow_error and len(rows) <= before):
            return (-1, geom, atoms) if reorder else (-1, geom)
        mol = rows[-1 - previous].toatoms()
        return (status, mol.positions, mol.symbols) if reorder else (status, mol.positions)

    def _completed_properties(self, job, wait):
        """Return status (0 complete, 1 pending, -1 failed) and the latest row's data."""
        status = self.check_qc(job)
        while status == 'running' and wait == 1:
            time.sleep(1)
            status = self.check_qc(job)
        if status != 'normal':
            return (1 if status == 'running' else -1), {}
        # Several steps can use one job name. Never fill a missing property
        # with a value from another geometry earlier in the search.
        row = next(self.db.select(name=job, sort='-id', limit=1), None)
        if row is None:
            logger.warning('%s finished without a database record.', job)
            return -1, {}
        return 0, row.data

    def get_qc_freq(self, job, natom, wait=0, allow_error=0):
        status, data = self._completed_properties(job, wait)
        if status:
            return status, [] if status == 1 else [0]
        values = data.get('frequencies')
        freq = list(values) if values is not None else []
        if not freq and natom > 1:
            return -1, []
        return 0, freq

    def _energy_property(self, job, wait, field):
        from kinbot.conformer_records import ConformerDataError, finite_energy

        status, data = self._completed_properties(job, wait)
        if status:
            return status, 0.
        value = data.get(field)
        if field == 'zpe' and value is None:
            return 0, 0.  # Energy-only calculations have no zero-point correction.
        try:
            return 0, finite_energy(value, job, field)
        except ConformerDataError as exc:
            logger.warning('%s', exc)
            return -1, 0.

    def get_qc_energy(self, job, wait=0):
        """Return the electronic energy in hartree for the completed calculation."""
        status, energy = self._energy_property(job, wait, 'energy')
        return status, energy * constants.EVtoHARTREE

    def get_qc_zpe(self, job, wait=1):
        """Read the zero point energy, retaining zero for energy-only calculations."""
        return self._energy_property(job, wait, 'zpe')

    def hessian_is_massweighted(self, job=None):
        """Native QChem Hessians are weighted; ASE/Sella Hessians are not."""
        return self.qc == 'qchem' and not self.use_sella

    def read_qc_hess(self, job, natom):
        '''
        Read the hessian of a gaussian chk file
        '''

        check = self.check_qc(job)
        if check != 'normal':
            return []

        rows = list(self.db.select(name=job))
        if rows and rows[-1].data.get('hess') is not None and (
                rows[-1].data.get('proton_reference') or self.qc != 'qchem' or self.use_sella):
            return np.asarray(rows[-1].data['hess'])

        if (self.use_sella and self.frequency_mode != 'native_hessian') or self.qc == 'fc':
            #db = connect('kinbot.db')
            for row in self.db.select(name=job):
                last_row = row
            hess = last_row.data['hess']
        elif self.qc == 'gauss':
            hess = np.zeros((3 * natom, 3 * natom))
            fchk = str(job) + '.fchk'
            if not os.path.exists(fchk):
                # create the fchk file using formchk
                if not os.path.exists(job + '.chk'):
                    return []
                subprocess.run(['formchk', job + '.chk', fchk],
                               check=True, stdout=subprocess.DEVNULL)

            with open(fchk) as f:
                lines = f.read().split('\n')
            nvals = 3 * natom * (3 * natom + 1) / 2

            for index, line in enumerate(reversed(lines)):
                if re.search('Cartesian Force Constants', line) != None:
                    hess_flat = []
                    n = 0
                    while len(hess_flat) < nvals:
                        hess_flat.extend([float(val) for val in lines[-index + n].split()])
                        n += 1
                    n = 0
                    for i in range(3 * natom):
                        for j in range(i + 1):
                            hess[i][j] = hess_flat[n]
                            hess[j][i] = hess_flat[n]
                            n += 1
                    break
            else:
                # Try to see if the Hessian is in the database.
                #db = connect('kinbot.db')
                for row in self.db.select(name=job):
                    last_row = row
                if 'hess' in last_row.data:
                    hess = last_row.data['hess']
                    logger.warning(f'Hessian matrix not found on {fchk}. '
                                   'Reading from kinbot.db database.')
                else:
                    raise FileNotFoundError(f'Hessian matrix not found on {fchk}.')
        elif self.qc == 'qchem':
            hess = []
            row = 0
            do_read = False
            if natom == 1:
                return np.zeros([3, 3])
            if not os.path.exists(job + '_freq.out'):
                return []
            with open(job + '_freq.out') as f:
                for line in f:
                    if not do_read and line.startswith(' Mass-Weighted Hessian Matrix'):
                        do_read = True
                    elif do_read and 'Translations and Rotations' in line:
                        do_read = False
                    elif do_read:
                        if len(line) > 5:
                            if len(hess) < 3 * natom:
                                hess.append([])
                            hess[row].extend([float(val) for val in line.split()])
                            row += 1
                        else:
                            row = 0
                    else:
                        continue
            hess = np.array(hess)
        else:
            raise NotImplementedError()
        return hess

    def is_in_database(self, job):
        '''
        Checks if the current job is in the database:
        '''
        # open the database
        logger.debug(f'Looking for {job} in the db.')
        rows = self.db.select(name=job)

        mol = None

        # take the last entry
        for row in rows:
            mol = row.toatoms()

        if mol is None:
            return 0

        return 1

    def ingest_pkl(self, job, max_wait=60):
        '''
        Loads the {job}.pkl handoff written by a finished compute job.
        Returns the unpickled dict, or None if the file is not there.
        The file can disappear at any moment (the job's own start-up removes
        stale pkls, another driver may ingest it, NFS may lag), so a missing
        file is never an error here. A partially written file is retried
        for up to max_wait seconds, then skipped with a warning.
        '''
        for _ in range(max_wait):
            try:
                with open(f'{job}.pkl', 'rb') as f:
                    return pickle.load(f)
            except FileNotFoundError:
                return None
            except (EOFError, pickle.UnpicklingError):
                time.sleep(1)  # still being written
        logger.warning(f'{job}.pkl could not be read after {max_wait} s, '
                       'skipping it.')
        return None

    def _restore_irc_submission(self, path_job):
        """Match both IRC records to one submission before reusing either geometry."""
        saved = Path(path_job + '.submission.json')
        try:
            record = json.loads(saved.read_text())
            pid = record['job_id']
            counts = (record['path_rows'], record['product_rows'])
            if not isinstance(pid, str) or not pid.strip() or any(
                    type(count) is not int or count < 0 for count in counts):
                raise ValueError('invalid job ID or row counts')
        except FileNotFoundError:
            return True
        except (OSError, ValueError, KeyError, TypeError) as exc:
            logger.warning('Cannot identify the current IRC from %s (%s). '
                           'Skipping this reaction to avoid reusing a previous product.', saved, exc)
            return False
        self.job_ids[path_job] = pid
        self._rows_at_submit[path_job], self._rows_at_submit[path_job + '_prod'] = counts
        self._restored_ircs.add(path_job)
        return True

    def check_qc(self, job, *, ts_step=False):
        """Distinguish a lost TS or IRC step from an error with a usable geometry."""
        if self.queuing in ('slurm', 'pbs'):
            path_job = job.removesuffix('_prod')
            if (path_job.endswith(('_IRC_F', '_IRC_R'))
                    and job not in getattr(self, '_rows_at_submit', {})):
                if not self._restore_irc_submission(path_job):
                    return 'error' if self.par.get('bimol') else 'missing'
        status = QuantumChemistry._check_qc(self, job)
        if self.queuing not in ('slurm', 'pbs') or job not in self.job_ids:
            return status

        # The IRC and its product optimization run in one queue submission.
        # A visible path alone does not mean the optimized geometry has arrived.
        irc = job.endswith(('_IRC_F', '_IRC_R'))
        waiting_for_product = (irc and status == 'normal'
                               and QuantumChemistry._check_qc(self, job + '_prod') == 0)
        if waiting_for_product:
            status = 0

        # Each submission gets one deadline. None marks a completed or expired
        # wait, so later checks cannot start another minute for the same job.
        if not hasattr(self, '_completion_deadlines'):
            self._completion_deadlines = {}
        # An ordinary status check can start its wait during a scheduler outage.
        # A TS step needs a full minute after the scheduler confirms it ended.
        key = (job, self.job_ids[job], ts_step)
        if status == 'running':
            self._completion_deadlines.pop(key, None)
            return status
        if status in ('normal', 'error'):
            self._completion_deadlines[key] = None
            return status
        if status != 0:
            return status

        bimol_worker = QuantumChemistry._bimolecular_worker(self, job)
        single = getattr(self, '_single_job_ids', {}).get(job) == self.job_ids[job]
        required = irc or bimol_worker or single
        if waiting_for_product and not self.par.get('bimol'):
            # A worker may write the product geometry and then die before the
            # log stamp. After the wait, allow the ordinary IRC geometry check
            # only for a new row. The product energy still needs its own stamp.
            product = job + '_prod'
            before = getattr(self, '_rows_at_submit', {}).get(product)
            missing_status = ('normal' if before is not None and
                              self.db.count(name=product) > before else 'missing')
        elif ts_step or (irc and not self.par.get('bimol')):
            # An ordinary QC error can still include a recoverable geometry.
            missing_status = 'missing'
        else:
            missing_status = 'error' if required else 0
        # Only a new KinBot invocation may replace an interrupted IRC.
        # Keep both row counts until submission, so late results still win.
        if (irc and job in getattr(self, '_restored_ircs', ())
                and missing_status != 'normal'):
            missing_status = 0
        deadline = self._completion_deadlines.get(key)
        if deadline is None and key in self._completion_deadlines:
            return missing_status
        now = time.monotonic()
        if deadline is not None and now < deadline:
            return 'running'
        # Before starting or expiring the wait for a required result,
        # confirm that the scheduler could list its jobs and this ID was absent.
        if (required or ts_step) and not self.submitted_job_has_ended(job):
            self._completion_deadlines.pop(key, None)
            return 'running'
        if deadline is None:
            self._completion_deadlines[key] = now + 60.
            logger.info(f'{job}: job {key[1]} has left the queue; waiting up to '
                        '60 s for its complete result.')
            return 'running'

        self._completion_deadlines[key] = None
        if missing_status == 'normal':
            logger.warning('%s: product log unfinished after 60 s. Checking the '
                           'product geometry saved by this IRC.', job)
        elif irc and missing_status == 0:
            logger.warning('%s: previous job %s ended without a complete IRC and '
                           'product optimization. Retrying this direction on restart.',
                           job, key[1])
        else:
            logger.warning(f'{job}: complete result is still unavailable '
                           '60 s after the job left the queue.')
        if bimol_worker:
            logger.warning(f'{job}: bimolecular calculation failed. Incomplete '
                           'files were kept; this run will not submit the job again.')
        return missing_status

    @staticmethod
    def _pbs_job_in_queue(job_id):
        """Return whether qstat lists this ID, or None if qstat failed."""
        try:
            output = subprocess.check_output(['qstat', '-f'], text=True, stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            return None
        # qsub stores the ID before the server suffix, including array indices.
        ids = re.findall(r'^Job Id:[ \t]*([^\s.]+)(?:\.\S+)?[ \t]*$', output, re.MULTILINE)
        return job_id in ids

    def submitted_job_has_ended(self, job):
        """Confirm that a successful scheduler listing omits this submission."""
        job_id = self.job_ids.get(job)
        if not job_id or self.queuing not in ('slurm', 'pbs'):
            return False
        # A failed queue query also looks like an empty queue to the ordinary
        # status check. Require a successful listing before rejecting a search.
        if self.queuing == 'pbs':
            return self._pbs_job_in_queue(job_id) is False
        try:
            output = subprocess.check_output(['squeue', '-h', '-o', '%i'],
                                             text=True, stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            return False
        return job_id not in output.split()

    def _check_qc(self, job):
        '''
        Checks the status of the qc job.
        Possible returns:
        running - the job is either running or is in the queue
        status - this can be normal or error, read from the database.
                 Only happens if log file had a done stamp and it was in the db.
        0 - job is not in the db or log file is not there with a done stamp or both.
            ==> this one resets the step number to 0
        '''

        last = next(self.db.select(name=job, sort='-id', limit=1), None)
        # The isolated proton is recorded directly and has no worker log.
        if last is not None and last.get('data', {}).get('proton_reference'):
            return last.data['status']
        loaded_data = self.ingest_pkl(job)
        if loaded_data is not None:
            mol = Atoms(symbols=loaded_data['sym'], positions=loaded_data['pos'])
            name = loaded_data['name']
            data = loaded_data['data']
            count0 = sum(1 for _ in self.db.select(name=name))
            self.db.write(mol, name=name, data=data)
            # wait for the row to become visible, but do not hang forever
            for _ in range(60):
                count1 = sum(1 for _ in self.db.select(name=name))
                if count1 == count0 + 1:
                    break
                time.sleep(1)
            else:
                logger.warning(f'Row for {name} was not visible in kinbot.db '
                               '60 s after writing it.')
            # the pkl is a one-way handoff from the job, not needed after this
            # it may already be gone: the job's own start-up removes stale pkls,
            # a previous driver may have ingested it, or the filesystem lags
            try:
                os.remove(f'{job}.pkl')
            except FileNotFoundError:
                pass
            last = next(self.db.select(name=job, sort='-id', limit=1), None)

        logger.debug('Checking job {}'.format(job))
        if self.queuing == 'pbs':
            job_id = self.job_ids.get(job)
            if job_id and self._pbs_job_in_queue(job_id):
                logger.debug('Job is running')
                return 'running'
        elif self.queuing == 'slurm':
            # command = 'scontrol show job ' + self.job_ids.get(job,'-1') + ' | grep "JobId=' + self.job_ids.get(job,'-1') + '"' + ' > /dev/null'
            command = 'squeue'
            process = subprocess.Popen(command,
                                       shell=True,
                                       stdout=subprocess.PIPE,
                                       stdin=subprocess.PIPE,
                                       stderr=subprocess.PIPE)
            out, err = process.communicate()
            out = out.decode().split('\n')[1:]
            for line in out:
                if len(line) > 0:
                    pid = line.split()[0]
                    if pid == self.job_ids.get(job, '-1'):
                        logger.debug('Job is running')
                        return 'running'
        elif self.queuing == 'local':
            pass
        else:
            logger.error('KinBot does not recognize queuing system {}.'.format(self.queuing))
            logger.error('Exiting')
            sys.exit()

        logger.debug('Checking for job {} in db'.format(job))
        if last is not None:
            logger.debug('{} is in db'.format(job))
            for i in range(1):
                if self.qc == 'gauss':
                    log_file = job + '.log'
                elif self.qc == 'qchem':
                    log_file = job + '.out'
                elif self.qc == 'orca':
                    log_file = job + '_sella.log'
                elif self.qc == 'fc':
                    log_file = job + '_sella.log'
                else:
                    raise ValueError('Unknown code')
                # The Sella templates stamp 'done' in {job}_sella.log, the
                # other templates in the QC program's output. With use_sella both
                # kinds of job run, so take the Sella log when it is there.
                if getattr(self, 'use_sella', False) and os.path.exists(job + '_sella.log'):
                    log_file = job + '_sella.log'
                done_marker = (QuantumChemistry._bimolecular_worker(self, job)
                               and os.path.exists(job + '.done'))
                log_file_exists = os.path.exists(log_file)
                if log_file_exists and not done_marker:
                    with open(log_file, 'r') as f:
                        try:
                            last_line = f.readlines()[-1]
                            if 'done' not in last_line:
                                if self.queuing == 'local' and not self.par['error_missing_local']:
                                    return 'error'
                                logger.debug(f'Log file {log_file} is present, '
                                             'but has no "done" stamp.')
                                return 0
                        except IndexError:
                            logger.debug(f'Log file {log_file} is present, but it is empty.')
                            if self.queuing == 'local' and not self.par['error_missing_local']:
                                return 'error'
                            return 0
                    logger.debug('Log file is present after {} iterations'.format(i))
                elif done_marker:
                    pass
                else:
                    if self.queuing == 'local' and not self.par['error_missing_local']:
                        return 'error'
                    logger.debug('Checking againg for log file')
                    time.sleep(1)
                    log_file_exists = os.path.exists(log_file)
                    if not log_file_exists:
                        logger.debug(f'Log file {log_file} is not present.')
                        return 0
            
                # by deleting a log file, you allow restarting a job
                # open the database
                rows = list(self.db.select(name=job))
                # The job writes its pkl before the done stamp, and the two
                # can become visible in either order over the network. Until
                # this submission's row is in, the last row belongs to an
                # earlier step of the same job and must not be reported.
                expected = getattr(self, '_rows_at_submit', {}).get(job)
                if expected is not None and len(rows) <= expected:
                    logger.debug(f'{job}: done stamp seen before its result '
                                 f'row ({len(rows)} rows, {expected} at submission).')
                    return 0
                data = None
                # take the last entry
                for row in rows:
                    if hasattr(row, 'data'):
                        data = row.data
                if data is None:
                    logger.debug('Data is not in database...')
                    return 0
                else:
                    logger.debug('Returning status {}'.format(data['status']))
                    return data['status']

            logger.debug('log file {} does not exist'.format(log_file))
            return 0
        else:
            logger.debug('job {} is not in database'.format(job))
            if self.queuing == 'local' and not self.par['error_missing_local']:
                logger.debug('local qu error')
                return 'error'
            return 0

    def limit_jobs(self):
        '''
        Check how many jobs are in the queue from the user, and if larger than the limit,
        then wait for resources to free up.
        '''

        while 1:
            if self.queuing == 'slurm':
                command = ['squeue', '-h', '-u', '{}'.format(self.username)]
            elif self.queuing == 'pbs':
                command = ['qselect', '-u', '{}'.format(self.username)]
            elif self.queuing == 'local':
                command = command = ['echo', '']
            jobs = [job for job in subprocess.check_output(command).splitlines()
                    if job.strip()]

            if len(jobs) < self.queue_job_limit:
                return 0
            time.sleep(1)

    def add_dummy(self, spatom, geom, spbond):
        '''
        Add a dummy atom for each close to linear angle.
        Obsolete.
        '''
        atom = copy.deepcopy(spatom)
        dummy = geometry.is_linear(geom, spbond)
        if len(dummy) > 0:
            for d in dummy:
                atom = np.append(atom, ['X'])
                geom = np.concatenate((geom, [d]), axis=0)
        dummy = [d.tolist() for d in dummy]
        return atom, geom, dummy

    def merge_kwargs(self, kwargs):
        user_kwargs = self.par['calc_kwargs']
        for key, uvalue in user_kwargs.items():
            if key in kwargs:
                user_val_dict, val_dict = {}, {}
                for field in uvalue.split(','):
                    if len(field.split('=')) == 1:
                        user_val_dict[field] = None
                    elif len(field.split('=')) == 2:
                        user_val_dict[field.split('=')[0]] = field.split('=')[1]
                    else:
                        raise ValueError(f'Unexpected value: {uvalue}')
                for field in kwargs[key].split(','):
                    if len(field.split('=')) == 1:
                        val_dict[field] = None
                    elif len(field.split('=')) == 2:
                        val_dict[field.split('=')[0]] = field.split('=')[1]
                    else:
                        raise ValueError(f'Unexpected value: {uvalue}')
                val_dict.update(user_val_dict)
                kwargs[key] = ','.join([f'{k}={v}' if v is not None else k for k, v in val_dict.items() ])
                
            else:
                kwargs[key] = uvalue
        return kwargs
