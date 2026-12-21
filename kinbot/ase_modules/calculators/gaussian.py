import os
import copy
import subprocess
from collections.abc import Iterable
from hashlib import sha256
from pathlib import Path
from shutil import copy2, which
from typing import Dict, Optional

from ase.calculators.calculator import FileIOCalculator
from kinbot.ase_modules.io.formats import read, write
from kinbot.ase_modules.io.gaussian import SCFFailure
from kinbot.gaussian_input import route_options, scf_route


class GaussianDynamics:
    calctype = 'optimizer'
    delete = ['force']
    keyword: Optional[str] = None
    special_keywords: Dict[str, str] = dict()

    def __init__(self, atoms, calc=None):
        self.atoms = atoms
        if calc is not None:
            self.calc = calc
        else:
            if self.atoms.calc is None:
                raise ValueError("{} requires a valid Gaussian calculator "
                                 "object!".format(self.__class__.__name__))

            self.calc = self.atoms.calc

    def todict(self):
        return {'type': self.calctype,
                'optimizer': self.__class__.__name__}

    def delete_keywords(self, kwargs):
        """removes list of keywords (delete) from kwargs"""
        for d in self.delete:
            kwargs.pop(d, None)

    def set_keywords(self, kwargs):
        args = kwargs.pop(self.keyword, [])
        if isinstance(args, str):
            args = [args]
        elif isinstance(args, Iterable):
            args = list(args)

        for key, template in self.special_keywords.items():
            if key in kwargs:
                val = kwargs.pop(key)
                args.append(template.format(val))

        kwargs[self.keyword] = args

    def run(self, **kwargs):
        calc_old = self.atoms.calc
        params_old = copy.deepcopy(self.calc.parameters)

        self.delete_keywords(kwargs)
        self.delete_keywords(self.calc.parameters)
        self.set_keywords(kwargs)

        self.calc.set(**kwargs)
        self.atoms.calc = self.calc

        try:
            self.atoms.get_potential_energy()
        except OSError:
            converged = False
        else:
            converged = True

        atoms = read(self.calc.label + '.log')
        self.atoms.cell = atoms.cell
        self.atoms.positions = atoms.positions

        self.calc.parameters = params_old
        self.calc.reset()
        if calc_old is not None:
            self.atoms.calc = calc_old

        return converged


class GaussianOptimizer(GaussianDynamics):
    keyword = 'opt'
    special_keywords = {
        'fmax': '{}',
        'steps': 'maxcycle={}',
    }


class GaussianIRC(GaussianDynamics):
    keyword = 'irc'
    special_keywords = {
        'direction': '{}',
        'steps': 'maxpoints={}',
    }


def _scf_failure(log):
    """Classify the terminal Gaussian link, including nonzero exits before ASE reads it."""
    with log.open('rb') as stream:
        stream.seek(max(0, log.stat().st_size - 65536))
        tail = stream.read().decode(errors='replace').lower()
    link, abort, reason = tail.rpartition('error termination')
    if 'l508.exe' in reason and ('no lower point found' in link or 'convergence failure' in link):
        return 'qc'
    if ('convergence criterion not met' in tail and
            (('scfchk:' in link and 'required' in link and 'l701.exe' in reason)
             or (not abort and 'normal termination' in tail))):
        return 'density'
    if 'l502.exe' in reason and 'convergence failure' in link:
        return 'scf'


def _recovery(failure, params, atoms):
    """Never replace custom occupation models or retry an exhausted SCF route."""
    values = {k.lower(): v for k, v in params.items()}
    if not values.get('scf_recovery', True) or any(
            values.get(key) for key in ('extra', 'addsec', 'ioplist', 'spinlist')):
        return
    plain = all(opt.lower() == 'read' for opt in route_options(values.get('guess')))
    symmetric = (plain and len(atoms) == 2 and int(values.get('mult', 1)) > 1
                 and values.get('diatomic_scf_symmetry', True)
                 and not {'opt', 'irc', 'geom', 'freq'} & values.keys())
    if failure != 'qc' and not (failure == 'density' and symmetric):
        return
    retry = scf_route(params, symmetry=symmetric, retry=True)
    if symmetric:
        retry = {k: v for k, v in retry.items() if k.lower() != 'guess'}
        retry['guess'] = 'Huckel'
    old = {opt.lower() for opt in route_options(values.get('scf'))}
    if old != {opt.lower() for opt in route_options(retry['scf'])} or symmetric:
        return retry, symmetric


def checkpoint_path(log, params):
    """Resolve Link 0 filenames relative to the Gaussian working directory."""
    path = log.parent / (params.get('chk') or log.stem + '.chk')
    return path if path.suffix else path.with_suffix('.chk')


def log_stamp(path):
    """Detect a fresh output even if a worker reuses its label."""
    try:
        stat = path.stat()
        return stat.st_ino, stat.st_mtime_ns, stat.st_size
    except FileNotFoundError:
        return None


class Gaussian(FileIOCalculator):
    implemented_properties = ['energy', 'forces', 'dipole']
    command = 'GAUSSIAN < PREFIX.com > PREFIX.log'
    discard_results_on_any_change = True
    optimizer_forces = False
    irc_checkpoint = None

    def __init__(self, *args, label='Gaussian', command=None, **kwargs):
        FileIOCalculator.__init__(self, *args, label=label, **kwargs)
        if command is not None:
            self.command = command

    def _initialize_profile(self, command):
        # KinBot resolves the Gaussian executable dynamically in calculate();
        # skip ASE's profile/config-file system entirely.
        return None

    def execute(self):
        command = self.command.replace('PREFIX', self.prefix)
        directory = getattr(self, 'directory', '.')
        proc = subprocess.Popen(command, shell=True, cwd=directory)
        errorcode = proc.wait()
        if errorcode:
            raise RuntimeError(
                f'Gaussian exited with error code {errorcode} '
                f'(command: {command})')

    def calculate(self, *args, **kwargs):
        gaussians = ('g16', 'g09', 'g03')
        if 'GAUSSIAN' in self.command:
            for gau in gaussians:
                if which(gau):
                    self.command = self.command.replace('GAUSSIAN', gau)
                    break
            else:
                raise ValueError('Missing Gaussian executable {}'
                                 .format(gaussians))

        self.results, self.calc = {}, None
        log = Path(self.label + '.log')
        self.scf_failed_log = None
        before = log_stamp(log)
        try:
            return super().calculate(*args, **kwargs)
        except RuntimeError as error:
            if log_stamp(log) in (before, None):
                raise
            failure = _scf_failure(log)
            if not failure:
                raise
            original = self.parameters
            attempt = _recovery(failure, original, self.atoms)
            if not attempt:
                raise SCFFailure(f'Gaussian SCF failed: {error}') from error
            retry, symmetric = attempt
            source = log.with_suffix('.com')
            signature = sha256(os.fsencode(log.name) + b'\0' + source.read_bytes()).hexdigest()
            archive = log.parent / 'restart_gaussian_scf' / signature
            try:
                archive.mkdir(parents=True)
            except FileExistsError:
                raise SCFFailure(f'Gaussian SCF retry already attempted: {archive}') from error
            checkpoint = checkpoint_path(log, original)
            for path in {source, log, checkpoint}:
                if path.is_file() and path.parent == log.parent:
                    copy2(path, archive)
            self.scf_failed_log = archive / log.name
            if self.irc_checkpoint is not None:
                copy2(self.irc_checkpoint, checkpoint)
            self.parameters = type(original)(retry)
            try:
                super().calculate(*args, **kwargs)
                if symmetric and 'forces' in self.results:
                    # Gaussian prints forces in the input frame even with standard orientation.
                    other = self.calc.atoms
                    if (other.get_chemical_symbols() != self.atoms.get_chemical_symbols()
                            or abs(other.get_distance(0, 1) - self.atoms.get_distance(0, 1)) > 2e-5):
                        raise SCFFailure('Gaussian symmetry retry changed geometry')
            except Exception as retry_error:
                self.results, self.calc = {}, None
                if log.is_file():
                    copy2(log, archive / 'failure.log')
                    if not isinstance(retry_error, SCFFailure) and _scf_failure(log):
                        raise SCFFailure(f'Gaussian SCF retry failed: {retry_error}') from retry_error
                raise
            finally:
                self.parameters = original
                if source.is_file():
                    copy2(source, archive / 'retry.com')

    def write_input(self, atoms, properties=None, system_changes=None):
        FileIOCalculator.write_input(self, atoms, properties, system_changes)
        route = self.parameters.copy()
        if self.optimizer_forces and not {'opt', 'freq', 'irc'} & route.keys():
            properties = ('energy', 'forces')
        for key in ('scf_recovery', 'diatomic_scf_symmetry'):
            if route.pop(key, True) not in (True, False):
                raise ValueError(f'{key} must be a boolean')
        write(self.label + '.com', atoms, properties=properties,
              format='gaussian-in', parallel=False, **route)

    def read_results(self):
        self.results, self.calc = {}, None
        output = read(self.label + '.log', format='gaussian-out')
        self.calc = output.calc
        self.results = output.calc.results
        if self.optimizer_forces and self.parameters.get('chk') and 'guess' not in self.parameters:
            path = Path(self.directory) / self.parameters['chk']
            if path.is_file() or Path(str(path) + '.chk').is_file():
                self.parameters['guess'] = 'Read'

    # Method(s) defined in the old calculator, added here for
    # backwards compatibility
    def clean(self):
        for suffix in ['.com', '.chk', '.log']:
            try:
                os.remove(os.path.join(self.directory, self.label + suffix))
            except OSError:
                pass

    def get_version(self):
        raise NotImplementedError  # not sure how to do this yet
