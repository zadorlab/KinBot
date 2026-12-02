"""Barrierless reactions from separated, rigidly rotated reactant conformers."""

import hashlib
import json
import logging
from pathlib import Path
import time
from weakref import proxy

import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.io.formats import UnknownFileTypeError
from sella import Sella
from scipy.spatial.transform import Rotation

from kinbot import constants, geometry
from kinbot.bimol import _bond_graph, _endpoint_configuration, _endpoint_graph, _json
from kinbot.bimol_network import symmetry_rmsd
from kinbot.stationary_pt import StationaryPoint

logger = logging.getLogger('KinBot')
DEFAULTS = dict(distance=4., check_distance=4.5, max_poses=32, seed=0,
                steps=300, fmax=.001, maxstep=.035)
L1_ORIENTATION_POLICY = 'all_eligible_l0_orientations'
PRODUCT_POLICY = 'bounded_unforced_product_sets'


def association_products(record):
    """Read complete product lists, including earlier one-adduct records."""
    return record['products'] if 'products' in record else [record['product']]


def product_key(products):
    """Compare every configured fragment, including repeated molecules and spins."""
    from kinbot.stereo_identity import require_supported_identity
    return tuple(sorted(require_supported_identity(point)['id'] for point in products))


def covered_product_keys(species):
    return {product_key(association_products(record))
            for record in getattr(species, 'bimol_associations', [])
            if record.get('validated') and not record.get('declared')}


def _product_endpoint(species, geom):
    point = StationaryPoint('association_product', species.charge, species.mult,
        atom=species.atom, geom=np.asarray(geom))
    from kinbot.bimol_scission import _fragment_labels
    _fragment_labels(species, point)
    point.characterize()
    charges = getattr(point, 'formal_charges', [])
    if any(charges):
        source = np.zeros_like(point.bond01)
        size = species.fragA.natom
        source[:size, :size], source[size:, size:] = species.fragA.bond01, species.fragB.bond01
        if any(np.any(point.bond01[index] != source[index])
               for index, charge in enumerate(charges) if charge):
            # A dipole can consume its charge-separated bond description on
            # ring closure. Reuse the mapped cycloaddition charges instead of
            # attaching the reactants' O(+)/O(-) labels to a neutral ozonide.
            from kinbot.bimol_cycloaddition import find_cycloadditions
            assignments = {tuple(alternative['product_formal_charges'])
                for recipe in find_cycloadditions(species, dict(bimol=1, bimol_families=['all']))
                for alternative in recipe['equivalent_bond_changes']
                if np.array_equal(point.bond01, np.asarray(alternative['product_bond']) > 0)}
            if len(assignments) > 1:
                raise ValueError('The changed endpoint has ambiguous mapped formal-charge assignments.')
            if assignments:
                point.formal_charges = list(next(iter(assignments)))
        from rdkit import Chem
        from kinbot.stereo_identity import _molecules
        valid = False
        for molecule in _molecules(point, point.geom):
            try:
                Chem.SanitizeMol(Chem.Mol(molecule))
                valid = True
                break
            except (ValueError, RuntimeError):
                continue
        if not valid:
            raise ValueError('No perceived product bond orders support its formal-charge assignment.')
    return point


def _record_endpoint_identity(species, atoms, result):
    """Correct product charge labels without changing cached input geometries."""
    from kinbot.stereo_identity import canonical_identity
    try:
        point = _product_endpoint(species, atoms.positions)
        if hasattr(point, 'formal_charges'):
            atoms.info['formal_charges'] = list(point.formal_charges)
        result['identity'] = canonical_identity(point)
    except (ValueError, RuntimeError) as error:
        result['identity'] = dict(status='unsupported', reason=str(error))


def endpoint_covered(species, geom):
    """Require coverage of every allowed charge/spin assignment of this geometry.

    Geometries retain product stereochemistry and atom labels. A single
    covered fragment or one of several spin assignments is insufficient.
    """
    covered = covered_product_keys(species)
    if not covered:
        return False
    from kinbot.product_states import fragment_state_combinations
    try:
        point = _product_endpoint(species, geom)
        states, _, combinations, _ = fragment_state_combinations(point, preserve_labels=True)
        return bool(combinations) and all(
            product_key([states[index] for index in combination]) in covered
            for combination in combinations)
    except (ValueError, RuntimeError):
        return False


def candidate_covered(species, validation):
    """An unexpected isomerization is not covered by input-pair capture."""
    from kinbot.bimol import _requested_reactant_configuration
    if (not covered_product_keys(species)
            or not validation.get('initial_reactant_connected')
            or not _requested_reactant_configuration(species, validation, 'specified')):
        return False
    product = next((point for point in validation.get('endpoints', [])
                    if point.get('state') != 'reactant'), None)
    return bool(product is not None and endpoint_covered(species, product['geometry_angstrom']))


def has_saved_search(reaction):
    """Restore earlier saddles before suppressing any new calculation."""
    if Path('bimol', reaction.instance_name).exists():
        return True
    return any(json.loads(path.read_text()).get('input', {}).get('parent') == reaction.instance_name
               for path in Path('bimol/products').glob('*/result.json'))


def settings(overrides):
    unknown = set(overrides) - set(DEFAULTS)
    if unknown:
        raise ValueError(f'Unknown bimol_barrierless_kwargs: {sorted(unknown)}')
    values = dict(DEFAULTS, **overrides)
    for key in ('max_poses', 'steps'):
        if type(values[key]) is not int or values[key] < 1:
            raise ValueError(f'Barrierless {key} must be a positive integer.')
    if type(values['seed']) is not int or values['seed'] < 0:
        raise ValueError('Barrierless seed must be a nonnegative integer.')
    for key in ('distance', 'check_distance', 'fmax', 'maxstep'):
        if not np.isfinite(values[key]) or values[key] <= 0:
            raise ValueError(f'Barrierless {key} must be positive and finite.')
    if values['check_distance'] < values['distance']:
        raise ValueError('Barrierless check_distance must be at least distance.')
    return values


def minimum_distance(first, second):
    return float(np.min(np.linalg.norm(
        np.asarray(first)[:, None] - np.asarray(second)[None, :], axis=2)))


def separate(first, second, distance, direction=(0., 0., 1.)):
    """Stop at the outermost atom-pair contact on approach from infinity.

    The nearest pair can change on an irregular molecule. Its distance is not
    necessarily monotonic in the centre separation, so solve every pair's
    outer sphere intersection before translating the second fragment.
    """
    first, second = np.asarray(first, float), np.asarray(second, float)
    axis = np.asarray(direction, float)
    axis = axis / np.linalg.norm(axis)
    delta = second[None, :] - first[:, None]
    along = delta @ axis
    perpendicular2 = np.sum(delta * delta, axis=2) - along * along
    meets = perpendicular2 <= distance * distance
    if not np.any(meets):
        raise ValueError('This approach line does not meet the requested atom-pair separation.')
    translation = np.max((-along + np.sqrt(np.maximum(
        0., distance * distance - perpendicular2)))[meets])
    moved = second + translation * axis
    if not np.isclose(minimum_distance(first, moved), distance, rtol=0., atol=1.e-8):
        raise ValueError('Could not construct the requested minimum intermolecular distance.')
    return first.copy(), moved


def _point(atoms, name='association'):
    point = StationaryPoint(name, atoms.info['charge'], atoms.info['spin'],
        atom=atoms.get_chemical_symbols(), geom=atoms.positions.copy())
    for key in ('isotopes', 'formal_charges'):
        if key in atoms.info:
            setattr(point, key, list(atoms.info[key]))
    point.characterize()
    return point


def equivalent(first, second, tolerance=.1):
    """Compare the entire encounter, without fitting the fragments separately."""
    left, right = _endpoint_configuration(first), _endpoint_configuration(second)
    if left.get('status') != 'assigned' or right.get('status') != 'assigned' or left['id'] != right['id']:
        return False
    return symmetry_rmsd(_point(first), _point(second), allow_reflection=False) < tolerance


def _usable_path(result, options):
    """Require a converged unforced minimum reached with bounded atomic steps.

    A quasi-Newton optimizer can take uphill steps while adjusting molecular
    bonds. Those iterates do not establish an entrance barrier; retain their
    energy changes for inspection instead of discarding the product.
    """
    return bool(result.get('converged')
        and np.isfinite(result.get('energy_eV', np.nan))
        and np.isfinite(result.get('maximum_force_eV_A', np.nan))
        and result.get('maximum_atomic_step_A', np.inf) <= options['maxstep'] * 1.05)


def minimize(atoms, calculator, directory, options):
    """Use the same Sella minimum mode as KinBot's bimolecular IRC endpoints."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    result_file = directory/'minimum.json'
    source = dict(atom=atoms.get_chemical_symbols(), geometry=atoms.positions.tolist(),
                  charge=atoms.info['charge'], spin=atoms.info['spin'])
    for key in ('isotopes', 'formal_charges'):
        if key in atoms.info:
            source[key] = [int(value) for value in atoms.info[key]]
    if result_file.exists():
        result = json.loads(result_file.read_text())
        if result['input'] != source:
            raise ValueError(f'{directory}: saved minimum has a different starting geometry.')
        final = Atoms(source['atom'], positions=result['geometry'])
        final.info.update({key: value for key, value in source.items()
                           if key in ('isotopes', 'formal_charges')})
        final.info.update(charge=source['charge'], spin=source['spin'])
        # Earlier completed approaches used BFGS. Reuse their actual results
        # without presenting them as new Sella optimizations.
        result.setdefault('optimizer', 'unknown' if result.get('interrupted') else 'BFGS')
        result['association_path_usable'] = _usable_path(result, options)
        return final, result
    # A cancelled optimization has already spent its pose budget. Preserve
    # it as failed so a larger search can continue with the remaining poses.
    if (directory/'opt.traj').exists():
        try:
            frames = read(directory/'opt.traj', index=':')
        except (OSError, ValueError, IndexError, EOFError, UnknownFileTypeError):
            frames = []
        final = atoms.copy()
        if frames:
            final.positions = frames[-1].positions
        result = dict(input=source, converged=False, interrupted=True,
            optimizer='unknown',
            association_path_usable=False, geometry=final.positions.tolist(),
            error='Interrupted optimization; previous files retained and this pose was not retried.')
        _json(result_file, result)
        return final, result
    current = atoms.copy()
    current.set_constraint()
    current.positions = geometry.perturb_geometry(current.positions)
    # ASE does not compare atoms.info when reusing a calculator. A changed
    # fragment charge or multiplicity must trigger a new calculation.
    if hasattr(calculator, 'reset'):
        calculator.reset()
    current.calc = calculator
    current.set_constraint()
    write(directory/'initial.xyz', current, write_results=False)
    result = dict(input=source, converged=False, optimizer='Sella')
    optimizer = None
    try:
        # Keep Sella's ordinary trust-radius adaptation below the approach
        # bound. Disabling growth would trap every later step at the small
        # radius chosen after an early inaccurate Hessian prediction.
        optimizer = Sella(current, order=0, internal=False,
            delta0=options['maxstep'],
            logfile=str(directory/'opt.log'), trajectory=str(directory/'opt.traj'))
        stepper = proxy(optimizer)
        def limit_step():
            stepper.delta = min(stepper.delta, options['maxstep'])
        optimizer.attach(limit_step)
        result['converged'] = bool(optimizer.run(fmax=options['fmax'], steps=options['steps']))
        energy = float(current.get_potential_energy())
        force = float(np.max(np.linalg.norm(current.get_forces(), axis=1)))
        if not np.isfinite(energy) or not np.isfinite(force):
            raise ValueError('The association calculation returned nonfinite energy or forces.')
        result.update(energy_eV=energy, maximum_force_eV_A=force)
        result['identity'] = _endpoint_configuration(current)
    except Exception as error:
        result.update(converged=False, error=repr(error))
    result['steps'] = optimizer.nsteps if optimizer is not None else 0
    try:
        frames = read(directory/'opt.traj', index=':')
    except (OSError, ValueError, IndexError, EOFError, UnknownFileTypeError):
        frames = []
    result['maximum_atomic_step_A'] = max((float(np.max(np.linalg.norm(
        b.positions-a.positions, axis=1))) for a, b in zip(frames, frames[1:])), default=0.)
    energies = [a.get_potential_energy() for a in frames]
    result['largest_energy_increase_eV'] = max(
        (float(b-a) for a, b in zip(energies, energies[1:])), default=0.)
    result['association_path_usable'] = _usable_path(result, options)
    write(directory/'minimum.xyz', current, write_results=False)
    result['geometry'] = current.positions.tolist()
    _json(result_file, result)
    return current, result


def _kind(atoms, reference):
    import networkx as nx
    graph = nx.Graph()
    graph.add_nodes_from(range(len(atoms)))
    graph.add_edges_from(_endpoint_graph(atoms))
    if nx.is_connected(graph):
        return 'adduct'
    unchanged = _endpoint_configuration(atoms).get('id') == reference.get('id')
    # Exchanging identical atoms can change the original fragment partition
    # while leaving exactly the same molecules. That is not a new channel.
    return 'encounter' if unchanged else 'products'


def _pose(species, first, second, seed, distance):
    i, j = seed['conformers']
    ga = (np.asarray(first[i])-np.mean(first[i], axis=0)) @ np.asarray(seed['rotation_a']).T
    gb = (np.asarray(second[j])-np.mean(second[j], axis=0)) @ np.asarray(seed['rotation_b']).T
    ga, gb = separate(ga, gb, distance)
    atoms = Atoms(species.atom, positions=np.vstack((ga, gb)))
    from kinbot.bimol_scission import _fragment_labels
    atoms.info.update(_fragment_labels(species))
    atoms.info.update(charge=species.charge, spin=species.mult)
    return atoms


def search_directory():
    # Continue earlier calculations where their pose trajectories were written.
    old = Path('bimol/association')
    return old if old.is_dir() else Path('bimol/barrierless')


def report_path(directory):
    return directory / ('barrierless.json' if directory.parent.name == 'barrierless' else 'association.json')


def _wait_worker(backend, job):
    status = backend.check_qc(job)
    while status == 'running':
        time.sleep(1)
        status = backend.check_qc(job)
    result_file = Path(job + '_result.json')
    if result_file.exists():
        data = json.loads(result_file.read_text())
    else:
        from kinbot.bimol import _job_data
        data = _job_data(backend, job) if status == 'normal' else {}
    if status == 'normal' and data.get('status') == 'normal':
        return data
    return dict(status='error', error=data.get('error') or
                f'{job}: worker ended with status {status} without a usable result.')


def _queued_results(species, backend, tasks):
    """Submit every orientation before collecting results in their original order."""
    for job, payload in tasks.items():
        backend.qc_barrierless_orientation(species, job, payload)
    for job in tasks:
        yield _wait_worker(backend, job)


def _worker_payload(kind, directory, options, first, second, seed, **extra):
    return dict(kind=kind, directory=str(directory),
                overrides={k: v for k, v in options.items() if k != 'max_poses'},
                conformers_a=first, conformers_b=second, seed=seed, **extra)


def _farther_check(species, first, second, seed, adduct, calculator, directory, options):
    samples = []
    start = _pose(species, first, second, seed, options['distance'])
    final = Atoms(species.atom, positions=adduct['geometry'])
    changed = sorted(set(_bond_graph(start)) ^ set(_bond_graph(final)))
    check = dict(product=adduct['identity']['id'], seed=seed,
        changed_bonds=[list(bond) for bond in changed],
        interpretation='A failed farther approach is unresolved, not evidence of an activated reaction.')
    try:
        for distance in (options['distance']-.1, options['distance'], options['distance']+.1):
            atoms = _pose(species, first, second, seed, distance)
            atoms.calc = calculator
            samples.append(dict(minimum_distance_A=distance,
                changed_bond_distances_A=[float(atoms.get_distance(*bond)) for bond in changed],
                energy_eV=float(atoms.get_potential_energy()),
                maximum_force_eV_A=float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))))
        farther = _pose(species, first, second, seed, options['check_distance'])
        # Product identity gives a stable destination if an extended batch
        # discovers more products or a different lower-energy approach.
        destination = adduct['identity']['id'][:16]+'_'+str(adduct['pose'])
        farther_final, result = minimize(farther, calculator, directory/f'farther_{destination}', options)
        _record_endpoint_identity(species, farther_final, result)
        check.update(radial_samples=samples, farther_start_distance_A=options['check_distance'],
                     farther_result=result)
    except Exception as error:
        check.update(radial_samples=samples, error=repr(error))
    return check


def _approach_checks(species, first, second, report, calculator, directory, options, saved, backend=None):
    """Inspect representative approaches, without interpreting a failure as a barrier."""
    checks = []
    tasks = {}
    for adduct in report['adducts']:
        seed = report['poses'][adduct['pose']]['seed']
        old = next((item for item in saved if item.get('seed') == seed), None)
        if old is not None:
            check = dict(old, product=adduct['identity']['id'])
            farther_result = check.get('farther_result')
            if farther_result and 'geometry' in farther_result:
                final = Atoms(species.atom, positions=farther_result['geometry'])
                _record_endpoint_identity(species, final, farther_result)
                farther_result['association_path_usable'] = _usable_path(farther_result, options)
            checks.append(check)
            continue
        if backend is None:
            checks.append(_farther_check(species, first, second, seed, adduct, calculator, directory, options))
        else:
            job = str(directory / f"p{adduct['pose']:04d}" / 'barrierless_farther')
            tasks[job] = _worker_payload('farther', directory, options, first, second, seed, adduct=adduct)
            checks.append(job)
    if tasks:
        results = _queued_results(species, backend, tasks)
        for i, job in enumerate(checks):
            if isinstance(job, str):
                data = next(results)
                checks[i] = (data['check'] if data['status'] == 'normal' else dict(
                    product=tasks[job]['adduct']['identity']['id'], seed=tasks[job]['seed'], error=data['error']))
    return checks


def _optimized_fragments(symbols, conformers, charge, spin, calculator, directory, options, labels):
    optimized = []
    for index, geom in enumerate(conformers):
        atoms = Atoms(symbols, positions=geom)
        atoms.info.update(labels, charge=charge, spin=spin)
        if len(atoms) == 1:
            # An atom has no internal geometry to optimize. Its ordinary QC
            # calculation still provides the selected energy for rate export.
            optimized.append(atoms.positions.tolist())
            continue
        expected = _endpoint_configuration(atoms)
        final, result = minimize(atoms, calculator, Path(directory)/f'{index:04d}', options)
        if (not result['converged'] or expected.get('status') != 'assigned'
                or result['identity'].get('status') != 'assigned'
                or result['identity'].get('id') != expected.get('id')):
            raise ValueError('An isolated reactant did not retain its configuration during association preparation.')
        optimized.append(final.positions.tolist())
    return optimized


def run_worker(species, payload, calculator, fragment_calculators):
    """Calculate only this job's fragments, encounter orientation or farther approach."""
    first, second = payload['conformers_a'], payload['conformers_b']
    options = payload['overrides']
    directory = Path(payload['directory'])
    if payload['kind'] == 'fragments':
        calculators = iter(fragment_calculators)
        return dict(conformers_a=_optimized_fragments(species.fragA.atom, first,
            species.fragA.charge, species.fragA.mult, next(calculators),
            directory/'fragment_a', options, payload['fragment_labels'][0]),
            conformers_b=_optimized_fragments(species.fragB.atom, second,
            species.fragB.charge, species.fragB.mult, next(calculators),
            directory/'fragment_b', options, payload['fragment_labels'][1]))
    seed = payload['seed']
    if payload['kind'] == 'farther':
        check = _farther_check(species, first, second, seed, payload['adduct'], calculator,
                               directory, options)
        return dict(check=check)
    if payload['kind'] != 'pose':
        raise ValueError(f"Unknown barrierless worker operation {payload['kind']!r}")
    atoms = _pose(species, first, second, seed, options['distance'])
    _, result = minimize(atoms, calculator, directory, options)
    return dict(result=result)


def run_search(species, conformers_a, conformers_b, calculator, directory,
               overrides=None, previous=None, fragment_calculators=None, fragment_labels=None,
               prepared=None, backend=None):
    """Try every distinct orientation; repeat productive L0 approaches at L1."""
    options = settings(overrides or {})
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    fixed_options = {key: value for key, value in options.items() if key != 'max_poses'}
    from kinbot.bimol_scission import _fragment_labels
    signature = dict(atom=list(species.atom), charge=species.charge, spin=species.mult,
        atom_labels=_fragment_labels(species),
        conformers_a=np.asarray(conformers_a).tolist(), conformers_b=np.asarray(conformers_b).tolist(),
        options=fixed_options, previous=previous['input_sha256'] if previous else None)
    if previous is not None:
        signature['orientation_policy'] = L1_ORIENTATION_POLICY
    fingerprint = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
    path = report_path(directory)
    saved = {}
    if path.exists():
        saved = json.loads(path.read_text())
        if saved['input_sha256'] != fingerprint:
            raise ValueError(f'{directory}: association settings or conformers changed; use a fresh directory.')
        if options['max_poses'] < saved['options']['max_poses']:
            raise ValueError('Association pose budgets can be extended, not relabelled as a smaller calculation.')
        if (saved['status'] == 'finished' and saved.get('product_policy') == PRODUCT_POLICY
                and options['max_poses'] == saved['options']['max_poses']
                and (previous is None or saved.get('l0_eligible_orientations') == sum(
                    pose['kind'] in {'adduct', 'products'}
                    and pose['result'].get('association_path_usable', False)
                    for pose in previous['poses']))):
            return saved
    report = dict(input_sha256=fingerprint, status='running', options=options,
                  poses=[], minima=[], untried_conformer_pairs=[], adducts=[],
                  product_policy=PRODUCT_POLICY)
    # Retain the earlier report field for restart compatibility. Its entries
    # now include changed endpoints with several separated product molecules.
    if previous is not None:
        report['orientation_policy'] = L1_ORIENTATION_POLICY
    if not saved:
        _json(path, report)
    if previous is not None and not previous['adducts']:
        report.update(status='finished', reason='No usable L0 association approaches to check at L1.',
            conformers_a=np.asarray(conformers_a).tolist(), conformers_b=np.asarray(conformers_b).tolist())
        _json(path, report)
        return report
    a, b = species.fragA, species.fragB
    if prepared is None:
        fragment_calculators = fragment_calculators or (calculator, calculator)
        fragment_labels = fragment_labels or [{key: [int(value) for value in getattr(fragment, key)]
            for key in ('isotopes', 'formal_charges') if hasattr(fragment, key)}
            for fragment in (a, b)]
        first = _optimized_fragments(a.atom, conformers_a, a.charge, a.mult,
            fragment_calculators[0], directory/'fragment_a', options, fragment_labels[0])
        second = _optimized_fragments(b.atom, conformers_b, b.charge, b.mult,
            fragment_calculators[1], directory/'fragment_b', options, fragment_labels[1])
    else:
        first, second = prepared['conformers_a'], prepared['conformers_b']
    report.update(conformers_a=first, conformers_b=second)
    pairs = [(i, j) for i in range(len(first)) for j in range(len(second))]
    rng = np.random.default_rng(options['seed'])
    if previous is None:
        seeds = []
        for number in range(options['max_poses']):
            pair = pairs[number % len(pairs)]
            seeds.append(dict(conformers=list(pair),
                rotation_a=Rotation.random(random_state=rng).as_matrix().tolist(),
                rotation_b=Rotation.random(random_state=rng).as_matrix().tolist()))
    else:
        # Two orientations yielding the same L0 product can lead to different
        # products at L1. Optimize each distinct eligible starting orientation.
        seeds = [pose['seed']
                 for pose in previous['poses'] if pose['kind'] in {'adduct', 'products'}
                 and pose['result'].get('association_path_usable')]
        report['l0_eligible_orientations'] = len(seeds)
        # Older L1 reports tried only connected adducts. Keep their directory
        # numbers when newly recognized H-transfer orientations are appended.
        restored = [pose['seed'] for pose in saved.get('poses', [])]
        seeds = restored + [seed for seed in seeds if seed not in restored]
    touched = set()
    distinct = []
    distinct_starts = []
    planned = []
    tasks = {}
    for seed in seeds:
        i, j = seed['conformers']
        touched.add((i, j))
        atoms = _pose(species, first, second, seed, options['distance'])
        if any(equivalent(atoms, old) for old in distinct_starts):
            continue
        distinct_starts.append(atoms)
        number = len(planned)
        pose_dir = directory / f'p{number:04d}'
        job = str(pose_dir / 'barrierless_pose')
        planned.append((seed, atoms, pose_dir, job))
        if backend is not None:
            workdir = pose_dir
            if directory.parent.name == 'association':
                if (pose_dir/'minimum.json').is_file():
                    continue
                # An interrupted serial trajectory has no final minimum. Keep
                # its coordinates and run the missing pose from its original seed.
                workdir = pose_dir/'parallel'
            tasks[job] = _worker_payload('pose', workdir, options, first, second, seed)
    results = _queued_results(species, backend, tasks)
    for number, (seed, atoms, pose_dir, job) in enumerate(planned):
        row = dict(pose=number, seed=seed, start_distance_A=minimum_distance(
            atoms.positions[:a.natom], atoms.positions[a.natom:]))
        reference = _endpoint_configuration(atoms)
        if job in tasks:
            data = next(results)
            if data['status'] != 'normal':
                logger.warning('%s', data['error'])
                row.update(kind='failed', result=dict(converged=False, association_path_usable=False,
                                                      error=data['error']))
                report['poses'].append(row)
                continue
            result = data['result']
            final = atoms.copy()
            final.positions = result['geometry']
        else:
            final, result = minimize(atoms, calculator, pose_dir, options)
        _record_endpoint_identity(species, final, result)
        row.update(result=result, kind=_kind(final, reference))
        report['poses'].append(row)
        if result['converged']:
            record = dict(pose=number, kind=row['kind'], geometry=final.positions.tolist(),
                energy_eV=result['energy_eV'], identity=result['identity'])
            if not any(equivalent(final, old) for old in distinct):
                distinct.append(final)
                report['minima'].append(record)
            if (row['kind'] in {'adduct', 'products'} and result['identity'].get('status') == 'assigned'
                    and result['association_path_usable']):
                old = next((old for old in report['adducts']
                            if old['identity']['id'] == record['identity']['id']), None)
                if old is None:
                    report['adducts'].append(record)
                elif record['energy_eV'] < old['energy_eV']:
                    report['adducts'][report['adducts'].index(old)] = record
        if len(report['poses']) >= len(saved.get('poses', [])):
            _json(path, report)
    report['untried_conformer_pairs'] = [list(pair) for pair in pairs if pair not in touched]
    if previous is not None:
        report['approach_checks'] = _approach_checks(species, first, second, report,
            calculator, directory, options, saved.get('approach_checks', []), backend)
    report['status'] = 'finished'
    _json(path, report)
    return report


def enabled(par):
    families = set(par.get('bimol_families', ()))
    skipped = set(par.get('skip_families', ()))
    insertion = 'carbene_insertion' in families and 'carbene_insertion' not in skipped
    return bool(par.get('bimol') and (families & {'barrierless', 'association', 'all'} or insertion)
                and not skipped & {'barrierless', 'association'})


def prepare(species, par, qc):
    """Run the barrierless search before the saddle searches."""
    if not enabled(par):
        return
    if (not {'barrierless', 'association', 'all'}.intersection(par.get('bimol_families', ()))
            and 'carbene_insertion' not in species.reac_type):
        return
    options = settings(par.get('bimol_barrierless_kwargs', {}))
    if par.get('bimol_barrierless_branching', 'equal') != 'equal':
        raise ValueError('bimol_barrierless_branching currently supports equal capture fractions.')
    import fcntl
    directory = search_directory()
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / 'controller.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError('A KinBot controller is already running this barrierless search.') from exc
        _prepare_levels(species, par, qc, options, directory)


def _prepare_levels(species, par, qc, options, directory):
    previous = None
    species.bimol_associations = []
    for level in ('l0', 'l1'):
        backend = qc.for_level(level) if hasattr(qc, 'for_level') else qc
        level_dir = directory / level
        # During a restart an older, single-worker search may still own the trajectories.
        for worker in level_dir.glob('association_worker*.py'):
            while backend.check_qc(str(worker.with_suffix(''))) == 'running':
                time.sleep(1)
        job = backend.qc_barrierless_fragments(species, previous)
        prepared = _wait_worker(backend, job)
        if prepared['status'] != 'normal':
            logger.error('%s: barrierless reactant preparation failed: %s', job, prepared['error'])
            return
        a = previous['conformers_a'] if previous else [species.fragA.geom]
        b = previous['conformers_b'] if previous else [species.fragB.geom]
        previous = run_search(species, a, b, None, level_dir, options, previous,
                              prepared=prepared, backend=backend)
        if level == 'l0' and not previous['adducts']:
            logger.info('No usable L0 association approach; no L1 worker is needed.')
            return
    product_optimizations = []
    for candidate in previous['adducts']:
        try:
            record = prepare_product(species, candidate, previous, par, qc, options,
                                     optimizations=product_optimizations)
            species.bimol_associations.append(record)
        except (ValueError, OSError, RuntimeError) as error:
            logger.warning('Association product %s was not accepted: %s. '
                           'Other products and reaction families will continue.',
                           candidate['identity']['id'], error)
    logger.info('Barrierless search retained %d products after L1 approach and '
                'ordinary product-property checks.', len(species.bimol_associations))
    skip_covered_reactions(species)


def check_product_minimum(point, threshold):
    """Check the energies and the full vibrational spectrum of a product."""
    from kinbot.frequencies import LINEAR_ANGLE_TOLERANCE, max_bend_deviation
    values = np.asarray(point.freq)
    counts = {0} if point.natom == 1 else {1} if point.natom == 2 else {3 * point.natom - 6}
    if point.natom > 2 and max_bend_deviation(point.geom, point.bond) <= LINEAR_ANGLE_TOLERANCE:
        counts.add(3 * point.natom - 5)
        # A slightly bent minimum can legitimately have 3N-6 modes. An
        # exactly linear molecule has only two rotational degrees of freedom.
        if np.linalg.matrix_rank(point.geom - point.geom[0]) == 1:
            counts.discard(3 * point.natom - 6)
    if values.ndim != 1 or values.size not in counts:
        raise ValueError(f'The product has {values.size} frequencies for its minimum; expected '
                         + ' or '.join(str(n) for n in sorted(counts)) + '.')
    if (not np.isfinite(point.energy + point.zpe) or not np.isfinite(values).all()
            or np.any(values == 0) or np.any(values < -threshold)):
        raise ValueError('The product lacks finite minimum energies and frequencies.')


def check_product(point, expected, threshold):
    """Require a real minimum with the same configured covalent product."""
    import networkx as nx
    from kinbot.stereo_identity import canonical_identity
    point.characterize()
    check_product_minimum(point, threshold)
    graph = nx.from_numpy_array(np.asarray(point.bond01))
    if not nx.is_connected(graph):
        raise ValueError('The association product dissociated during ordinary optimization.')
    identity = canonical_identity(point)
    if identity.get('status') != 'assigned' or identity.get('id') != expected:
        raise ValueError('Ordinary optimization changed the configured association product.')


def prepare_product(species, candidate, report, par, qc, options, optimizations=None):
    """Use the existing well optimizer, conformer treatment and selected level."""
    from kinbot.calculation import load_calculation_record
    from kinbot.optimize import Optimize
    from kinbot.species_routing import routing_name
    from kinbot.bimol import load_selected_species_properties
    expected = candidate['identity']['id']
    optimizations = [] if optimizations is None else optimizations
    checks = [item for item in report.get('approach_checks', [])
              if item['product'] == expected]
    farther_confirmed = any(item.get('farther_result', {}).get('association_path_usable')
        and item['farther_result'].get('identity', {}).get('id') == expected for item in checks)
    if not farther_confirmed:
        logger.warning('Association product %s formed from %.2f A, but the farther '
                       'L1 approach did not confirm the same product. Check the '
                       'saved approach trajectories and long-range calculator behavior.',
                       expected, options['distance'])
    point = _product_endpoint(species, candidate['geometry'])
    threshold = par.get('imagfreq_threshold', 50.)
    import networkx as nx
    spin_record = None
    if nx.is_connected(nx.from_numpy_array(point.bond01)):
        backend = qc.for_level('l1') if hasattr(qc, 'for_level') else qc
        job = routing_name(point)+'_well'
        if backend.check_qc(job) == 0:
            backend.qc_opt(point, point.geom)
        backend.get_qc_geom(job, point.natom, wait=1)
        if backend.check_qc(job) != 'normal':
            raise ValueError(f'{job}: association product optimization or frequencies failed.')
        load_calculation_record(point, backend, job)
        check_product(point, expected, threshold)
        optimization = Optimize(point, par, qc, wait=1)
        optimization.do_optimization()
        if optimization.shigh == -999:
            raise ValueError(f'{job}: final association product optimization failed.')
        load_selected_species_properties(optimization, qc)
        check_product(point, expected, threshold)
        products = [point]
        optimizations.append(optimization)
    else:
        # A separated product pair has no collective vibrational spectrum.
        # Optimize its molecules through the same charge/spin comparison used
        # after bimolecular IRCs, then validate each selected minimum.
        from kinbot.bimol_products import ProductSpinSelection
        selection = ProductSpinSelection(point, preserve_labels=True)
        while not selection.advance(qc, par, other_optimizations=optimizations):
            time.sleep(1)
        products = [opt.species for opt in selection.selected_optimizations()]
        from kinbot.stereo_identity import require_supported_identity
        for product, state in zip(products, selection.selected):
            check_product(product, require_supported_identity(selection.states[state])['id'], threshold)
        spin_record = selection.evidence
        optimizations.extend(opt for opt in selection.optimizations.values()
                             if all(opt is not old for old in optimizations))
    if product_key(products) == product_key([species.fragA, species.fragB]):
        raise ValueError('Ordinary product optimization returned the original reactants.')
    return dict(products=products, reactants=[species.fragA, species.fragB],
        source_job=products[0].source_job if len(products) == 1 else None,
        source_jobs=[product.source_job for product in products],
        endpoint_geometry=candidate['geometry'],
        product_spin_selection=spin_record,
        start_distance=options['distance'], validated=True,
        level='L2' if par.get('high_level') else 'L1',
        reaction_energy_kcal=(sum(p.energy+p.zpe for p in products)
                              -species.energy-species.zpe)*constants.AUtoKCAL,
        approach=report['poses'][candidate['pose']],
        farther_approach_confirmed=farther_confirmed)


def _abstraction_bond_orders(species, point, data):
    """Do not cover H transfer with a product having other bond-order changes."""
    size = species.fragA.natom
    choices = [data, *data.get('equivalent_bond_changes', ())]
    for first in species.fragA.bonds:
        for second in species.fragB.bonds:
            for choice in choices:
                expected = np.zeros_like(point.bond)
                expected[:size, :size], expected[size:, size:] = first, second
                for a, b in choice['broken_bonds']:
                    expected[a, b] = expected[b, a] = 0
                for a, b in choice['formed_bonds']:
                    expected[a, b] = expected[b, a] = 1
                if any(np.array_equal(expected, bond) for bond in point.bonds):
                    return True
    return False


def skip_covered_reactions(species):
    """Cover exact channels across all families, retaining other configurations.

    An entire template is suppressed only when its product has no alternative
    stereochemistry and every allowed fragment charge/spin state is covered.
    Otherwise generated products and IRC endpoints are checked individually.
    """
    from importlib import import_module
    from rdkit import Chem
    from kinbot.stereo_identity import _molecules, canonical_identity
    from kinbot.bimol import matches_expected_product
    for association in getattr(species, 'bimol_associations', []):
        if not association.get('validated') or association.get('declared'):
            continue
        products = association_products(association)
        geom = association.get('endpoint_geometry')
        if geom is None:
            if len(products) != 1:
                continue
            geom = products[0].geom
        point = _product_endpoint(species, geom)
        identity = canonical_identity(point)
        if (identity['id'] != identity['mirror_id']
                or any(Chem.FindPotentialStereo(mol) for mol in _molecules(point, point.geom))):
            continue
        if not endpoint_covered(species, geom):
            continue
        for index, reaction in enumerate(species.reac_obj):
            if not getattr(reaction, 'bimol_search', False) or hasattr(reaction, 'search_parent'):
                continue
            data = reaction.get_bimol_search_data()
            check = getattr(import_module(data['family_module']), 'product_matches', None)
            if matches_expected_product(species, geom, data['formed_bonds'], data['broken_bonds'],
                    check, data.get('equivalent_bond_changes', ())) and (
                    reaction.family_name != 'abstraction'
                    or _abstraction_bond_orders(species, point, data)):
                reaction.association_covered = product_key(products)
                if has_saved_search(reaction):
                    continue
                species.reac_ts_done[index] = -998
