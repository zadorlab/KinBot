import hashlib
import os
import re
import subprocess
import numpy as np
from ase.calculators.calculator import FileIOCalculator
import ase.units


def scratch_id(label):
    """Q-Chem resolves saved scratch under QCSCRATCH, irrespective of the job directory."""
    return hashlib.sha256(os.fsencode(os.path.realpath(label))).hexdigest()[:16]


def _gradient(lines, width, natoms):
    # SCF and MP2 use different fixed-width fields and atoms per block.
    components = [[], [], []]
    for header in lines:
        columns = header.split()
        if not columns or not all(column.isdecimal() for column in columns):
            break
        first = len(components[0]) + 1
        if list(map(int, columns)) != list(range(first, first + len(columns))):
            raise ValueError('Invalid Q-Chem gradient atom numbers')
        for axis, values in enumerate(components, start=1):
            row = next(lines, '')
            if row[:5].strip() != str(axis):
                raise ValueError('Incomplete Q-Chem gradient')
            for col in range(len(columns)):
                start = 5 + col * width
                values.append(float(row[start:start + width]))
        if natoms is not None and len(components[0]) == natoms:
            break
    forces = np.array(components).T * (-ase.units.Hartree / ase.units.Bohr)
    if not len(forces) or (natoms is not None and len(forces) != natoms) or not np.isfinite(forces).all():
        raise ValueError('Incomplete or nonfinite Q-Chem gradient')
    return forces


class QChem(FileIOCalculator):
    """
    QChem calculator
    """
    name = 'QChem'

    implemented_properties = ['energy', 'forces']
    command = 'qchem PREFIX.inp PREFIX.out'

    # Following the minimal requirements given in
    # http://www.q-chem.com/qchem-website/manual/qchem43_manual/sect-METHOD.html
    default_parameters = {'method': 'hf',
                          'basis': '6-31G*',
                          'jobtype': None,
                          'charge': 0}

    def __init__(self, label='qchem', scratch=None, np=1, nt=1, pbs=False,
                 basisfile=None, ecpfile=None, command=None, **kwargs):
        FileIOCalculator.__init__(self, label=label, **kwargs)

        # Augment the command by various flags
        if pbs:
            self.command = (command or 'qchem') + ' -pbs '
        else:
            self.command = (command or 'qchem') + ' '
        if np != 1:
            self.command += '-np %d ' % np
        if nt != 1:
            self.command += '-nt %d ' % nt
        self.command += 'PREFIX.inp PREFIX.out'
        if scratch is not None:
            self.command += ' %s' % scratch

        self.basisfile = basisfile
        self.ecpfile = ecpfile

    def _initialize_profile(self, command):
        return None

    def execute(self):
        command = self.command.replace('PREFIX', self.prefix)
        directory = getattr(self, 'directory', '.')
        proc = subprocess.Popen(command, shell=True, cwd=directory)
        errorcode = proc.wait()
        if errorcode:
            raise RuntimeError(
                f'QChem exited with error code {errorcode} '
                f'(command: {command})')

    def read(self, label):
        raise NotImplementedError

    def read_results(self):
        filename = self.label + '.out'
        self.results = {}
        method = (self.parameters.get('method') or self.parameters.get('exchange') or 'hf').lower()
        is_mp2 = method == 'mp2'
        scf_method = method in ('hf', 'rhf', 'uhf', 'rohf')
        jobtype = (self.parameters['jobtype'] or '').lower()
        natoms = len(self.atoms) if self.atoms is not None else None
        energy = None
        forces = None
        displaced = False
        optimized = False
        finished = False
        with open(filename) as lines:
            for line in lines:
                if not jobtype and line.lstrip().lower().startswith('jobtype '):
                    # With ASE's automatic job type, use the FORCE or SP input Q-Chem echoed.
                    fields = line.lower().replace('=', ' ').split()
                    if len(fields) == 2:
                        jobtype = fields[1]
                if ('SCF failed to converge' in line or 'ERROR: alpha_min' in line
                        or 'Q-Chem fatal error' in line or 'Q-Chem error occurred' in line):
                    raise RuntimeError(line.strip())
                if 'Thank you very much for using Q-Chem' in line:
                    finished = True
                if 'OPTIMIZATION CONVERGED' in line or 'TRANSITION STATE CONVERGED' in line:
                    optimized = True
                if jobtype == 'freq' and 'starting finite difference calculation' in line.lower():
                    # Q-Chem now prints a separate energy and gradient at every displacement.
                    displaced = True
                if displaced:
                    continue
                if (line.lstrip().lower().startswith('exchange:')
                        or f' {method} scf calculation' in line.lower()):
                    scf_method = True
                if is_mp2:
                    if re.match(r'\s*MP2\s+total energy\s*=', line, re.I):
                        energy = float(line.split('=', 1)[1].split()[0])
                    elif 'full analytical gradient of mp2 energy' in line.lower():
                        forces = _gradient(lines, 14, natoms)
                elif (' Total energy in the final basis set =' in line
                      or line.lstrip().startswith('Total energy =')):
                    energy = float(line.split('=', 1)[1].split()[0])
                elif line.lstrip().lower().startswith('gradient of scf energy'):
                    forces = _gradient(lines, 12, natoms)
                elif (not line.lstrip().lower().startswith('dft correlation energy')
                      and re.search(r'\b(correlation energy|\S+\s+total energy)\s*=', line, re.I)):
                    # A post-SCF calculation can print the reference energy and
                    # gradient before reporting the requested method's result.
                    raise RuntimeError(f'Unsupported Q-Chem correlated result for {method}: {line.strip()}')
        if jobtype in ('opt', 'ts', 'freq') and not finished:
            raise RuntimeError(f'Q-Chem calculation did not finish in {filename}')
        if jobtype in ('opt', 'ts') and not optimized:
            raise RuntimeError(f'Q-Chem optimization did not converge in {filename}')
        if not is_mp2 and not scf_method:
            raise RuntimeError(f'Cannot identify a Q-Chem {method} energy in {filename}; '
                               'the SCF reference alone is insufficient')
        if energy is None or not np.isfinite(energy):
            raise RuntimeError(f'Missing finite Q-Chem {method} energy in {filename}')
        if jobtype == 'force' and forces is None:
            raise RuntimeError(f'Missing Q-Chem {method} gradient in {filename}')
        self.results = {'energy': energy * ase.units.Hartree}
        if forces is not None:
            self.results['forces'] = forces

    def write_input(self, atoms, properties=None, system_changes=None):
        FileIOCalculator.write_input(self, atoms, properties, system_changes)
        filename = self.label + '.inp'

        with open(filename, 'w') as fileobj:
            fileobj.write('$comment\n   ASE generated input file\n$end\n\n')

            fileobj.write('$rem\n')
            if self.parameters['jobtype'] is None:
                if properties and 'forces' in properties:
                    fileobj.write('   %-25s   %s\n' % ('JOBTYPE', 'FORCE'))
                else:
                    fileobj.write('   %-25s   %s\n' % ('JOBTYPE', 'SP'))

            for prm in self.parameters:
                if prm not in ['charge', 'multiplicity', 'addsec']:
                    if self.parameters[prm] is not None:
                        fileobj.write('   %-25s   %s\n' % (
                            prm.upper(), self.parameters[prm].upper()))

            # Not even a parameters as this is an absolute necessity
            fileobj.write('   %-25s   %s\n' % ('SYM_IGNORE', 'TRUE'))
            fileobj.write('$end\n\n')

            fileobj.write('$molecule\n')
            # Following the example set by the gaussian calculator
            if ('multiplicity' not in self.parameters):
                tot_magmom = atoms.get_initial_magnetic_moments().sum()
                mult = tot_magmom + 1
            else:
                mult = self.parameters['multiplicity']
            # Default charge of 0 is defined in default_parameters
            fileobj.write('   %d %d\n' % (self.parameters['charge'], mult))
            for a in atoms:
                fileobj.write('   %s  %f  %f  %f\n' % (a.symbol,
                                                       a.x, a.y, a.z))
            fileobj.write('$end\n\n')
            if 'addsec' in self.parameters:
                fileobj.write(f"{self.parameters['addsec']}\n\n")

            if self.basisfile is not None:
                with open(self.basisfile, 'r') as f_in:
                    basis = f_in.readlines()
                fileobj.write('$basis\n')
                fileobj.writelines(basis)
                fileobj.write('$end\n\n')

            if self.ecpfile is not None:
                with open(self.ecpfile, 'r') as f_in:
                    ecp = f_in.readlines()
                fileobj.write('$ecp\n')
                fileobj.writelines(ecp)
                fileobj.write('$end\n\n')
