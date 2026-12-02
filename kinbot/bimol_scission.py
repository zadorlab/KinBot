"""Find bimolecular addition saddles by opening generated products at L1."""

import copy
import hashlib
import json
import logging
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import write

from kinbot import constants, reac_family
from kinbot.bimol import _json, _REACTION_FIELDS
from kinbot.bimol_network import symmetry_rmsd
from kinbot.calculation import load_calculation_record, selected_calculation_job
from kinbot.optimize import valid_ts_frequencies
from kinbot.reactions.reac_R_Addition_MultipleBond import RAdditionMultipleBond
from kinbot.species_routing import routing_name
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import (canonical_identity, endpoint_configuration_allowed,
                                   require_supported_identity)


logger = logging.getLogger('KinBot')


def _record(state, **updates):
    path = state['result_file']
    data = json.loads(path.read_text())
    data.update(updates)
    _json(path, data)


def _read_product_search(path):
    saved = json.loads(path.read_text())
    # Recompute assumed capture from the current workers and actual entrances.
    # An earlier fallback can have gained a calculated mirror pathway.
    if saved.get('declared_pst'):
        for key in ('declared_pst', 'declared_product', 'declared_source_job', 'warning'):
            saved.pop(key, None)
        _json(path, saved)
    return saved


def _product_kind(reaction):
    if hasattr(reaction, 'cycloaddition'):
        return 'cyclo'
    if getattr(reaction, 'family_name', None) == 'carbene_insertion':
        return 'insertion'
    return 'pi'


def initialize_product_searches(species, par, qc):
    """Prepare one geometry per product configuration and reverse bond cut."""
    species.bimol_product_searches = []
    if not par.get('bimol'):
        return
    from kinbot.bimol_association import (covered_product_keys, product_key,
                                          has_saved_search)
    covered = covered_product_keys(species)
    additions = [(index, reaction) for index, reaction in enumerate(species.reac_obj)
                 if getattr(reaction, 'bimol_search', False)
                 and (_product_kind(reaction) != 'pi' or (
                     getattr(reaction, 'family_name', None) == 'R_Addition_MultipleBond'
                     and par.get('bimol_addition_search', 'auto') in {'auto', 'scission'}))
                 and (not getattr(reaction, 'association_covered', None)
                      or has_saved_search(reaction))]
    if not additions:
        return
    for index, reaction in additions:
        kind = _product_kind(reaction)
        if kind == 'insertion':
            from kinbot.bimol_insertion import enumerate_adducts
        elif kind == 'cyclo':
            from kinbot.bimol_cycloaddition import enumerate_adducts
        else:
            from kinbot.bimol_adducts import enumerate_adducts
        reaction.product_search_template = True
        reaction.pose_search_template = True
        species.reac_ts_done[index] = -998
        diagnostics = {}
        seeds = enumerate_adducts(reaction, [species.fragA.geom], [species.fragB.geom],
                                  diagnostics=diagnostics)
        reaction.product_enumeration = diagnostics
        report = Path('bimol', 'products', 'enumeration_' + hashlib.sha256(
            reaction.instance_name.encode()).hexdigest()[:20] + '.json')
        report.parent.mkdir(parents=True, exist_ok=True)
        _json(report, dict(reaction=reaction.instance_name, **diagnostics))
        for seed in seeds:
            requested = dict(parent=reaction.instance_name,
                atoms=list(map(str, species.atom)), charge=int(species.charge),
                multiplicity=int(species.mult),
                geometry_angstrom=np.asarray(seed['geom']).tolist(),
                bond_orders=np.asarray(seed['bond']).tolist(),
                scission_instance=list(map(int, seed['instance'])),
                metadata=seed['metadata'],
                conformer_search=bool(par.get('conformer_search')))
            if requested['conformer_search']:
                # Older search names identify openings from every sampled conformer.
                requested['reverse_start_conformer'] = 'lowest'
            requested['atom_labels'] = _fragment_labels(species)
            if kind != 'pi':
                requested['reverse_family'] = seed['reverse_family']
            if kind == 'cyclo':
                requested['product_formal_charges'] = list(map(int, seed['formal_charges']))
                # Different input records give new job names, so an old
                # unoptimized opening cannot replace this minimum's search.
                requested['reverse_start'] = 'optimized_product'
            digest = hashlib.sha256(json.dumps(requested, sort_keys=True).encode()).hexdigest()[:20]
            directory = Path('bimol', 'products', digest)
            point = StationaryPoint(f'adduct_{digest}', species.charge, species.mult,
                atom=species.atom, geom=np.asarray(seed['geom']))
            _product_labels(species, seed, point)
            point.characterize()
            if not directory.exists() and product_key([point]) in covered:
                continue
            directory.mkdir(parents=True, exist_ok=True)
            result_file = directory / 'result.json'
            if result_file.exists():
                if json.loads(result_file.read_text()).get('input') != requested:
                    raise ValueError(f'{directory}: product search input changed.')
            else:
                _json(result_file, dict(input=requested, search_level='L1',
                    search_method={'cyclo': 'cycloadduct followed by its mapped reverse reaction',
                                   'insertion': 'optimized product followed by reverse X-H insertion',
                                   'pi': 'optimized adduct followed by ordinary beta scission'}[kind],
                    phase='adduct', scission_step=0))
                write(directory / 'input.xyz', Atoms(species.atom, positions=seed['geom']))
            job = routing_name(point) + f'_{kind}_adduct_{digest}'
            # One initial optimization is sufficient for a product in this
            # atom order. Different mapped cuts can reuse its conformers.
            for previous in species.bimol_product_searches:
                if (np.array_equal(seed['bond'], previous['seed']['bond'])
                        and canonical_identity(point)['id'] == canonical_identity(previous['point'])['id']):
                    job = previous['initial_job']
                    break
            saved = _read_product_search(result_file)
            selected = saved.get('selected_product_job')
            values = {field: getattr(species, field)[index] for field in _REACTION_FIELDS}
            state = dict(reaction=reaction, values=values, point=point, seed=seed,
                digest=digest, initial_job=job, job=selected or job, result_file=result_file,
                done=False, selected_product_job=selected, step=int(saved.get('scission_step', 0)))
            state['scan_energies'] = saved.get('scission_scan_energies', [])
            state['scan_recorded_step'] = saved.get('scission_scan_recorded_step', -1)
            if saved.get('phase') in {'product_failed', 'duplicate_minimum', 'scission_failed'}:
                reverse_name = f'{kind}_scission_{digest}'
                state['done'] = not (saved.get('phase') == 'duplicate_minimum'
                    and qc.for_level('l1').check_qc(reverse_name) != 0)
            species.bimol_product_searches.append(state)
        if not seeds:
            logger.warning('No product geometry could be generated for %s.', reaction.instance_name)
            species.reac_ts_done[index] = -999
    if species.bimol_product_searches:
        logger.info('Optimizing %d addition product guesses at L1, then opening '
                    'their mapped reaction bonds. Final IRC determines the reaction.',
                    len(species.bimol_product_searches))


def _select_product_job(state, par, qc, states):
    """Use the same L1 conformer selection as an ordinary KinBot well."""
    for other in states:
        if other is state or other['initial_job'] != state['initial_job']:
            continue
        if other.get('selected_product_job'):
            return other['selected_product_job']
        if 'conformer_opt' in other:
            state['conformer_opt'] = other['conformer_opt']
            break
    if 'conformer_opt' not in state:
        from kinbot.optimize import Optimize

        point = copy.deepcopy(state['minimum'])
        point.bimol_product_job = state['job']
        backend = qc.for_level('l1')
        source = next(backend.db.select(name=state['job'], sort='-id', limit=1))
        # Conformer readers need a parent result in the same atom order.
        # The normal molecular well may belong to another addition's mapping.
        backend.publish_result(source, state['job'] + '_well')
        # Each reverse search opens one specific product stereoisomer.
        parameters = dict(par, optical_population='specified', multi_conf_tst=0,
                          multi_conf_tst_temp=None)
        state['conformer_opt'] = Optimize(point, parameters, qc,
                                          conformers_only=True)
    optimization = state['conformer_opt']
    optimization.do_optimization()
    if optimization.shigh == -999:
        raise ValueError('Product conformer search failed; retaining its original minimum.')
    if optimization.sconf != 1:
        return None
    selected = selected_calculation_job(optimization)
    # The conformer reader knows the starting minimum by its well alias.
    return state['initial_job'] if selected == state['initial_job'] + '_well' else selected


def _minimum(state, species, qc, job=None, *, imagfreq_threshold=50.):
    """Check the optimized product before opening its mapped bonds."""
    from kinbot.bimol_association import check_product_minimum
    job = job or state['job']
    rows = list(qc.db.select(name=job))
    if not rows:
        raise ValueError('The product optimization has no result record.')
    row = rows[-1]
    if row.data.get('converged') is False:
        raise ValueError('The product optimization did not converge.')
    point = StationaryPoint(state['point'].name, species.charge, species.mult,
        atom=species.atom, geom=np.asarray(row.positions))
    _product_labels(species, state['seed'], point)
    point.characterize()
    load_calculation_record(point, qc, job)
    check_product_minimum(point, imagfreq_threshold)
    # A changed structure is saved, but an obsolete bond-cutting instruction
    # must not be applied to it. Other product seeds remain independent.
    if not any(np.array_equal(matrix, state['seed']['bond']) for matrix in point.bonds):
        raise ValueError('Product optimization changed connectivity or bond orders; '
                         'the relaxed structure is retained without the original scission instruction.')
    reference = state['point']
    if (require_supported_identity(reference)['id'] != require_supported_identity(point)['id']
            and not endpoint_configuration_allowed(reference, reference.geom, point.geom,
                                                   definite_only=True, require_assigned=True)):
        raise ValueError('Product optimization changed a specified stereochemical configuration.')
    if _product_kind(state['reaction']) == 'pi':
        first, second, third = state['seed']['instance']
        if not any(rad[first] > 0 and matrix[first, second] > 0
                   and matrix[second, third] > 0
                   for matrix, rad in zip(point.bonds, point.rads)):
            raise ValueError('The optimized product has no corresponding radical beta-scission motif.')
    return point


def _fragment_labels(species, point=None):
    """Preserve explicitly supplied isotope and charge labels in atom order."""
    labels = {}
    for attribute in ('isotopes', 'formal_charges'):
        fragments = (species.fragA, species.fragB)
        if any(hasattr(fragment, attribute) for fragment in fragments):
            labels[attribute] = [int(value) for fragment in fragments
                for value in getattr(fragment, attribute, [0] * fragment.natom)]
            if point is not None:
                setattr(point, attribute, labels[attribute])
    return labels


def _product_labels(species, seed, point):
    """A cycloaddition can move formal charge while preserving total charge."""
    _fragment_labels(species, point)
    if 'formal_charges' in seed:
        charges = list(map(int, seed['formal_charges']))
        if len(charges) != species.natom or sum(charges) != species.charge:
            raise ValueError('Cycloaddition product atom charges do not match its total charge.')
        point.formal_charges = charges


def _duplicate_minimum(state, states, point, par):
    """Compare the same bond cut under proper rotations, retaining stereoisomers."""
    identity = canonical_identity(point)
    for other in states:
        previous = other.get('minimum')
        if (previous is None or other is state
                or other.get('duplicate')
                or (par.get('conformer_search') and not other.get('selected_product_job'))
                or not other.get('product_minimum_valid', True)
                or list(other['seed']['instance']) != list(state['seed']['instance'])
                or other['seed'].get('reverse_family') != state['seed'].get('reverse_family')
                or canonical_identity(previous)['id'] != identity['id']
                or abs(point.energy + point.zpe - previous.energy - previous.zpe)
                    * constants.AUtoKCAL > par.get('bimol_energy_tolerance', .25)):
            continue
        if hasattr(state['reaction'], 'cycloaddition'):
            from kinbot.bimol_cycloaddition import product_geometry_rmsd
            distance = product_geometry_rmsd(point, previous,
                state['reaction'].cycloaddition['formed_bonds'],
                other['reaction'].cycloaddition['formed_bonds'])
        else:
            distance = symmetry_rmsd(point, previous, allow_reflection=False)
        if distance <= par.get('bimol_ts_rmsd', .1):
            return other
    return None


def _promote(species, par, qc, state):
    parent = state['reaction']
    name = state['scission'].instance_name
    insertion = _product_kind(parent) == 'insertion'
    instance = state['seed']['instance'] if insertion else parent.instance
    variant = type(parent)(species, qc, par, instance, name)
    if insertion:
        variant.expected_insertion_product = canonical_identity(state['point'])
    if hasattr(parent, 'cycloaddition'):
        variant.cycloaddition = copy.deepcopy(parent.cycloaddition)
        variant.expected_cycloadduct = canonical_identity(state['point'], state['seed']['geom'])
        variant.family_name = parent.family_name
    variant.search_parent = parent.instance_name
    variant.product_search_result = str(state['result_file'])
    variant.product_search_endpoints = [species, state['minimum']]
    variant.pose_search_policy = dict(mode=(
        'L1 reverse cycloaddition' if hasattr(parent, 'cycloaddition') else
        'L1 reverse X-H insertion' if insertion else 'L1 beta scission of optimized adduct'),
        product_job=state['job'], scission_job=name,
        scission_instance=list(map(int, state['seed']['instance'])),
        product_sampling_complete=parent.product_enumeration.get('complete', False))
    variant.prod_done, variant.valid_prod = 0, []
    for attribute in ('stereopath_id', 'site_degeneracy', 'site_relations',
                      'site_members', 'site_tuples', 'allow_reflection', 'addition_face'):
        if hasattr(parent, attribute):
            setattr(variant, attribute, getattr(parent, attribute))
    values = dict(state['values'], reac_step=variant.max_step + 1,
        reac_ts_done=1, reac_scan_energy=[], reac_ts_geom=0, reac_ts_freq=0,
        reac_name=name, reac_obj=variant)
    if insertion:
        values['reac_inst'] = instance
    for field in _REACTION_FIELDS:
        getattr(species, field).append(values[field])
    _record(state, phase='promoted', scission_job=name, final_status='l1_saddle_ready')


def _reverse_scan_step(state, backend):
    """Use the ordinary ring-opening scan's maximum or slope-change guess."""
    reaction, step = state['scission'], state['step']
    if not reaction.scan or step == 0 or step > reaction.max_step:
        return step
    status = backend.check_qc(reaction.instance_name)
    if status == 'running':
        return None
    if status in (0, 'error'):
        # A missing ring-opening result cannot supply the geometry for the
        # next step, even when an earlier step used the same job name.
        return -1
    error, energy = backend.get_qc_energy(reaction.instance_name)
    if error:
        return None if error == 1 else -1
    if not np.isfinite(energy):
        return -1
    if energy == 0. and backend.qc == 'gauss' and not backend.use_sella:
        # Earlier Gaussian workers saved zero as a normal energy after an error.
        from kinbot.utils import gaussian_normal_termination
        logfile = Path(reaction.instance_name + '.log')
        if not logfile.is_file() or not gaussian_normal_termination(logfile):
            return -1
    if state['scan_recorded_step'] != step:
        state['scan_energies'].append(float(energy))
        state['scan_recorded_step'] = step
        _record(state, scission_scan_energies=state['scan_energies'],
                scission_scan_recorded_step=step)
    if step == reaction.max_step:
        return step
    differences = np.diff(state['scan_energies'])
    if len(differences) >= 2 and differences[-1] < 0 < differences[-2]:
        step = reaction.max_step
    elif len(differences) >= 3:
        if any(value == 0 for value in differences[-2:]):
            step = -1
        elif 10. * differences[-3] / differences[-2] < differences[-2] / differences[-1]:
            step = reaction.max_step
    return step


def advance_product_searches(species, par, qc):
    """Advance L1 product optimizations and the reverse saddle searches."""
    states = getattr(species, 'bimol_product_searches', [])
    if not states:
        return False
    backend = qc.for_level('l1')
    for state in states:
        if state['done']:
            continue
        if 'minimum' not in state:
            status = backend.check_qc(state['job'])
            if status == 0:
                if state['job'] != state['initial_job']:
                    state['done'] = True
                    _record(state, phase='product_failed',
                            error='The sampled product conformer has no L1 result.')
                    continue
                if getattr(state['reaction'], 'association_covered', None):
                    state['done'] = True
                    _record(state, phase='association_covered')
                    continue
                suffix = state['job'][len(routing_name(state['point'])):]
                backend.qc_opt(state['point'], state['point'].geom, ext=suffix,
                               initial_product=True)
                continue
            if status == 'running':
                continue
            try:
                rows = list(backend.db.select(name=state['job']))
                if rows and state['job'] == state['initial_job']:
                    write(state['result_file'].parent / 'optimized.xyz', rows[-1].toatoms())
                data = rows[-1].data if rows else {}
                frequencies = np.asarray(data.get('frequencies', []))
                failed_minimum_check = (
                    hasattr(state['reaction'], 'cycloaddition') and status == 'error'
                    and data.get('converged') is True and len(frequencies)
                    and np.isfinite(frequencies).all() and np.any(frequencies < -50.))
                if status != 'normal' and not failed_minimum_check:
                    raise ValueError('L1 product optimization failed.')
                try:
                    if failed_minimum_check:
                        raise ValueError('L1 optimization reached its force threshold '
                                         'but the proposed cycloadduct has an imaginary frequency.')
                    point = _minimum(state, species, backend, imagfreq_threshold=par.get('imagfreq_threshold', 50.))
                    state['product_minimum_valid'] = True
                except ValueError as exc:
                    if (not hasattr(state['reaction'], 'cycloaddition')
                            or state['job'] != state['initial_job']):
                        raise
                    # A short-lived cycloadduct can fragment during relaxation.
                    # Its original ring still supplies an opening guess; only
                    # the final saddle and IRC can establish a reaction.
                    point = state['point']
                    state['product_minimum_valid'] = False
                    _record(state, product_optimization_error=str(exc),
                            using_initial_ring_for_opening=True)
                    logger.warning('%s: %s Trying a reverse saddle search from '
                                   'the original ring geometry.', state['job'], exc)
                state['minimum'] = point
                filename = 'minimum.xyz' if state['product_minimum_valid'] else 'ring_guess.xyz'
                write(state['result_file'].parent / filename,
                      Atoms(point.atom, positions=point.geom))
            except ValueError as exc:
                state['done'] = True
                _record(state, phase='product_failed', error=str(exc))
                logger.warning('%s: %s', state['job'], exc)
                continue
        if (par.get('conformer_search') and state.get('product_minimum_valid', True)
                and not state.get('selected_product_job')):
            try:
                selected = _select_product_job(state, par, qc, states)
                if selected is None:
                    continue
                if selected != state['initial_job']:
                    point = _minimum(state, species, backend, selected, imagfreq_threshold=par.get('imagfreq_threshold', 50.))
                    if canonical_identity(point)['id'] != canonical_identity(state['minimum'])['id']:
                        raise ValueError('The sampled conformer has a different product stereochemistry.')
                    state['minimum'] = point
                    write(state['result_file'].parent / 'minimum.xyz', Atoms(point.atom, positions=point.geom))
            except (ValueError, OSError) as exc:
                logger.warning('%s: %s Keeping the optimized starting minimum.', state['initial_job'], exc)
                _record(state, conformer_search_error=str(exc))
                selected = state['initial_job']
            state.update(job=selected, selected_product_job=selected)
            _record(state, selected_product_job=selected)
        kind = _product_kind(state['reaction'])
        reverse_name = f'{kind}_scission_' + state['digest']
        if 'scission' not in state and state['step'] > 0:
            # A queued continuation reuses the same job name. Wait for its own
            # database row even when an earlier step already has a done stamp.
            saved = json.loads(state['result_file'].read_text()).get('scission_submission')
            if saved:
                backend.job_ids.setdefault(reverse_name, saved['job_id'])
                backend._rows_at_submit.setdefault(reverse_name, saved['previous_rows'])
        if ('scission' not in state and state.get('product_minimum_valid')
                and backend.check_qc(reverse_name) == 0):
            duplicate = _duplicate_minimum(state, states, state['minimum'], par)
            if duplicate is not None:
                state.update(done=True, duplicate=True)
                _record(state, phase='duplicate_minimum',
                        represented_by=duplicate['digest'])
                continue
        if 'scission' not in state:
            point = state['minimum']
            if kind == 'insertion':
                from kinbot.bimol_insertion import reverse_reaction
                state['scission'] = reverse_reaction(point, qc, par, state['seed'], reverse_name, species)
            elif kind == 'cyclo':
                from kinbot.reactions.reac_bimol_cycloaddition import reverse_reaction
                state['scission'] = reverse_reaction(copy.copy(point), qc, par,
                    state['seed'], reverse_name)
                state['scission'].product_minimum_valid = state.get('product_minimum_valid', True)
            else:
                state['scission'] = RAdditionMultipleBond(point, qc, par,
                    state['seed']['instance'], reverse_name)
            state['scission'].search_from_product = True
            from kinbot.bimol_association import covered_product_keys, product_key
            if (product_key([point]) in covered_product_keys(species)
                    and backend.check_qc(reverse_name) == 0):
                state['done'] = True
                _record(state, phase='association_covered')
                continue
            properties = (dict(product_energy_hartree=point.energy,
                               product_zpe_hartree=point.zpe)
                          if state.get('product_minimum_valid', True) else {})
            _record(state, phase='scission', product_job=state['job'],
                product_minimum_valid=state.get('product_minimum_valid', True),
                product_identity=canonical_identity(point), **properties)
        reaction = state['scission']
        previous_step = state['step']
        scan_step = _reverse_scan_step(state, backend)
        if scan_step is None:
            continue
        if scan_step == -1:
            state['step'] = -1
        elif reaction.scan and previous_step == reaction.max_step:
            # When opening an epoxide the energy can still be rising at the
            # last point. Release the constraints there and try the L1 saddle.
            energies = state['scan_energies']
            use_last = len(energies) == 1 or energies[-1] >= energies[-2]
            state['step'] = reac_family.carry_out_reaction(
                reaction, scan_step, backend.qc_command, use_last_scan_point=use_last)
        else:
            state['step'] = reac_family.carry_out_reaction(
                reaction, scan_step, backend.qc_command, bimol=0)
        if state['step'] != previous_step:
            updates = {}
            job_id = getattr(backend, 'job_ids', {}).get(reverse_name)
            previous_rows = getattr(backend, '_rows_at_submit', {}).get(reverse_name)
            if job_id and previous_rows is not None:
                updates['scission_submission'] = dict(job_id=job_id, previous_rows=previous_rows)
            _record(state, scission_step=state['step'], **updates)
        if state['step'] == -1:
            state['done'] = True
            _record(state, phase='scission_failed', error='The mapped reverse-reaction search failed.')
        elif state['step'] > reaction.max_step:
            error, freq = backend.get_qc_freq(reaction.instance_name, species.natom)
            if error == 1:
                continue
            state['done'] = True
            if (error or not np.isfinite(freq).all()
                    or not valid_ts_frequencies(freq, par['imagfreq_threshold'])):
                _record(state, phase='scission_failed', error='No usable L1 saddle frequencies.')
            else:
                _promote(species, par, qc, state)
    return any(not state['done'] for state in states)


def intended_addition_products(species, reaction):
    """Keep stable generated products with their intended configuration."""
    from kinbot.stereo_identity import _strings
    from kinbot.bimol_association import check_product
    products = {}
    for state in getattr(species, 'bimol_product_searches', []):
        point = state.get('minimum')
        if (state['reaction'] is not reaction or point is None
                or state.get('fallback_failed')):
            continue
        expected = state['seed']['metadata']['product_smiles']
        if list(_strings(point, point.geom)) != expected:
            continue
        identity = canonical_identity(point)
        try:
            check_product(point, identity['id'], reaction.par.get('imagfreq_threshold', 50.))
        except (ValueError, KeyError):
            continue
        key = identity['id']
        previous = products.get(key)
        if previous is None or point.energy + point.zpe < (
                previous['minimum'].energy + previous['minimum'].zpe):
            products[key] = state
    return products


def select_cycloadduct_well(species, reaction, well, qc, par):
    """Choose the L1 ring for subsequent well calculations after confirming its IRC."""
    from kinbot.bimol_association import check_product
    from kinbot.stereo_routing import _chemical_context, _row_species

    expected = reaction.expected_cycloadduct.get('id')
    if (not expected or not reaction.initial_reactant_connected
            or not reaction.product_matches_expected or len(reaction.products) != 1
            or canonical_identity(well).get('id') != expected):
        return
    target = routing_name(well) + '_well'
    backend = qc.for_level('l1')
    if qc.for_job(target) is not backend:
        return

    # On restart the conventional well can already hold a third conformer.
    # Include the isolated product optimization as well as the mapped rings.
    jobs = {routing_name(well) + '_product': well}
    for state in species.bimol_product_searches:
        if state.get('product_minimum_valid') and hasattr(state['reaction'], 'cycloaddition'):
            jobs[state['job']] = state['minimum']
    lowest = well.energy + well.zpe
    winner = None
    for job, point in jobs.items():
        if (list(point.atom) != list(well.atom)
                or not np.array_equal(point.bond01, well.bond01)
                or qc.for_job(job) is not backend):
            continue
        row = next(backend.db.select(name=job, sort='-id', limit=1), None)
        if (row is None or row.data.get('status') != 'normal'
                or row.data.get('converged') is False
                or row.data.get('energy') is None or row.data.get('zpe') is None
                or row.data.get('frequencies') is None
                or list(row.symbols) != list(well.atom)):
            continue
        ground = row.data['energy'] * constants.EVtoHARTREE + row.data['zpe']
        if not ground < lowest or not np.isfinite(row.positions).all():
            continue
        reference = next(backend.db.select(name='stereochemistry/' + job,
                                           sort='-id', limit=1), None)
        candidate = _row_species(point, row, job, reference)
        # Conformer rows may omit the isotope and formal charge labels stored
        # with their parent ring. Keep every indexed quantity in that order.
        for key in ('isotopes', 'formal_charges'):
            if hasattr(point, key) and not hasattr(candidate, key):
                setattr(candidate, key, list(getattr(point, key)))
        if (list(candidate.atom) != list(well.atom)
                or any(item['value'] != getattr(well, key)
                       for key, data in candidate.calculation_state_evidence.items()
                       for item in data['observations'])
                or any(not np.array_equal(getattr(candidate, key, [0] * well.natom),
                                          getattr(well, key, [0] * well.natom))
                       for key in ('isotopes', 'formal_charges'))):
            continue
        try:
            check_product(candidate, expected, par['imagfreq_threshold'])
        except ValueError:
            continue
        if np.array_equal(candidate.bond01, well.bond01):
            lowest, winner = ground, row
    if winner is not None:
        # Keep the original starting geometry for an ordinary conformer search
        # so that a restart reads the same ring and torsion calculations.
        well.cycloadduct_minimum_job = winner.name
        if par['conformer_search']:
            return
        logger.info('%s: using L1 ring minimum %s for %s (lower by %.3f kcal/mol).',
                    reaction.instance_name, winner.name, target,
                    (well.energy + well.zpe - lowest) * constants.AUtoKCAL)
        qc.publish_result(winner, target, chemical_context=_chemical_context(well))
        load_calculation_record(well, backend, target)
    elif not par['conformer_search']:
        # A restart may already hold the selected ring under the usual well
        # name. Its L2 optimization must still start from that L1 conformer.
        row = next(backend.db.select(name=target, sort='-id', limit=1), None)
        if row is not None and row.data.get('copied_from_job') in jobs:
            well.cycloadduct_minimum_job = row.data['copied_from_job']


def recover_addition_minimum(species, reaction, requested, par, qc):
    """Recover an accepted L1 minimum after a repeated IRC product job fails."""
    if (getattr(reaction, 'family_name', None) != 'R_Addition_MultipleBond'
            or not getattr(reaction, 'final_irc_processed', False)
            or not getattr(reaction, 'initial_reactant_connected', False)
            or len(reaction.products) != 1):
        return None
    from kinbot.bimol_association import check_product
    from kinbot.species_routing import register_optimized_product
    backend = qc.for_level('l1')
    identity = canonical_identity(requested)
    if (identity['status'] != 'assigned'
            or canonical_identity(reaction.irc_prod).get('id') != identity['id']):
        return None
    target = routing_name(requested) + '_well'
    if backend.check_qc(target) not in (0, 'normal'):
        return None
    preferred = getattr(reaction, 'pose_search_policy', {}).get('product_job')
    states = sorted(getattr(species, 'bimol_product_searches', []),
                    key=lambda state: state['job'] != preferred)
    for state in states:
        if (state['reaction'].family_name != reaction.family_name
                or backend.check_qc(state['job']) != 'normal'
                or qc.for_job(state['job']) is not backend):
            continue
        try:
            point = _minimum(state, species, backend, imagfreq_threshold=par.get('imagfreq_threshold', 50.))
            if (list(requested.atom) != list(point.atom)
                    or not np.array_equal(requested.bond01, point.bond01)
                    or list(getattr(requested, 'isotopes', [0] * requested.natom))
                    != list(getattr(point, 'isotopes', [0] * point.natom))):
                continue
            check_product(point, identity['id'], par['imagfreq_threshold'])
            product = register_optimized_product(backend, requested, point, state['job'])
        except (ValueError, OSError) as error:
            logger.info('%s: cannot reuse %s for the IRC product: %s',
                        reaction.instance_name, state['job'], error)
            continue
        return product, state['job']
    return None


def connected_addition_products(species):
    """Recognize actual entrance connections, including saddles screened later.

    A valid final IRC still locates a saddle when a later product calculation
    fails or its barrier exceeds the discovery window. Such a channel must
    not acquire an assumed capture rate in place of that known saddle.
    """
    products = set()
    fragments = [canonical_identity(fragment) for fragment in (species.fragA, species.fragB)]
    # Inverting the entire entrance must reproduce the specified reactants.
    # A reflected product alone can be a different diastereomeric pathway.
    pair_is_self_mirror = (all(item['status'] == 'assigned' for item in fragments)
        and sorted(item['id'] for item in fragments) == sorted(item['mirror_id'] for item in fragments))
    endpoints = [reaction.irc_prod for reaction in species.reac_obj
                 if getattr(reaction, 'final_irc_processed', False)
                 and getattr(reaction, 'initial_reactant_connected', False)
                 and getattr(reaction, 'bimol_final_status', None) != 'ts_frequency_failed'
                 and getattr(reaction, 'irc_prod', None) is not None]
    from kinbot.bimol_association import association_products
    for record in getattr(species, 'bimol_associations', []):
        if record.get('validated') and not record.get('declared'):
            points = association_products(record)
            if len(points) == 1:
                endpoints.extend(points)
    for point in endpoints:
        identity = canonical_identity(point)
        if identity.get('status') == 'assigned':
            products.add(identity['id'])
            if pair_is_self_mirror:
                products.add(identity['mirror_id'])
    return products


def missing_addition_products(species, reaction):
    return set(intended_addition_products(species, reaction)) - connected_addition_products(species)


def _prepare_declared_product(state, species, par, qc, expected):
    """Reuse the L1 minimum and ordinary conformer/L2/rotor treatment."""
    from kinbot.species_routing import register_optimized_product
    from kinbot.bimol import load_selected_species_properties
    from kinbot.bimol_association import check_product
    from kinbot.optimize import Optimize
    if 'fallback_opt' not in state:
        backend = qc.for_level('l1')
        point = register_optimized_product(backend, state['point'],
            copy.copy(state['minimum']), state['job'])
        check_product(point, expected, par['imagfreq_threshold'])
        state['fallback_opt'] = Optimize(point, par, qc)
    optimization = state['fallback_opt']
    optimization.do_optimization()
    if optimization.shigh == -999:
        raise ValueError('The intended addition product could not be refined.')
    if optimization.shigh != 1 or optimization.shir != 1:
        return None
    load_selected_species_properties(optimization, qc)
    check_product(optimization.species, expected, par['imagfreq_threshold'])
    return optimization.species


def advance_addition_fallbacks(species, par, qc):
    """Try forces after reverse searches, then assign PST to missing stable adducts."""
    if par.get('bimol_addition_search', 'auto') != 'auto':
        return False
    states = [state for state in getattr(species, 'bimol_product_searches', [])
              if state['reaction'].family_name == 'R_Addition_MultipleBond']
    reactions = [reaction for reaction in species.reac_obj
                 if getattr(reaction, 'product_search_template', False)
                 and reaction.family_name == 'R_Addition_MultipleBond'
                 and not getattr(reaction, 'association_covered', None)]
    if not reactions:
        return False
    if any(not state['done'] for state in states):
        return True
    for status, reaction in zip(species.reac_ts_done, species.reac_obj):
        if (not hasattr(reaction, 'product_search_result')
                or _product_kind(reaction) != 'pi'):
            continue
        if status == -998 and hasattr(reaction, 'final_representative'):
            index = species.reac_name.index(reaction.final_representative)
            status = species.reac_ts_done[index]
        if status >= 0:
            return True
    # Failed scissions also need their completed product on restart. Do not
    # rerun the failed scission merely to recover that minimum.
    backend = qc.for_level('l1')
    for state in states:
        if 'minimum' not in state and not state.get('minimum_unusable'):
            try:
                if backend.check_qc(state['job']) != 'normal':
                    raise ValueError('No completed L1 product minimum.')
                state['minimum'] = _minimum(state, species, backend, imagfreq_threshold=par.get('imagfreq_threshold', 50.))
            except ValueError:
                state['minimum_unusable'] = True
    from kinbot.bimol import add_pose_search, _search_all_poses
    all_poses = []
    if not hasattr(species, 'bimol_pose_searches'):
        species.bimol_pose_searches = []
    for reaction in reactions:
        if getattr(reaction, 'addition_fallback', False):
            continue
        products = intended_addition_products(species, reaction)
        if products and not missing_addition_products(species, reaction):
            continue
        reaction.addition_fallback = True
        index = species.reac_obj.index(reaction)
        if par.get('bimol_search_kwargs', {}).get('sequential', True):
            add_pose_search(species, index, qc)
        else:
            all_poses.append(index)
        logger.info('%s: reverse beta-scission searches did not establish every '
                    'intended entrance connection; trying the forward force search.',
                    reaction.instance_name)
    if all_poses:
        parents = {index: species.reac_obj[index] for index in all_poses}
        complete = _search_all_poses(species, par, qc, all_poses, fallback=True)
        for index, reaction in parents.items():
            species.bimol_pose_searches.append(dict(reaction=reaction, done=True,
                outcome=('pose budget exhausted' if complete[index] else 'force search incomplete')))
        return True
    poses = [state for state in getattr(species, 'bimol_pose_searches', [])
             if getattr(state['reaction'], 'addition_fallback', False)]
    if any(not state['done'] for state in poses):
        return True
    # An all-poses worker promotes several saddles together. Their final IRCs
    # can still establish the entrance for any of the outstanding products.
    if not par.get('bimol_search_kwargs', {}).get('sequential', True):
        parents = {state['reaction'].instance_name for state in poses}
        for index, candidate in enumerate(species.reac_obj):
            if getattr(candidate, 'search_parent', None) in parents:
                name = getattr(candidate, 'final_representative', None)
                if species.reac_ts_done[species.reac_name.index(name) if name else index] >= 0:
                    return True
    associations = getattr(species, 'bimol_associations', [])
    from kinbot.bimol_association import association_products
    species.bimol_associations = associations
    pending = False
    for reaction in reactions:
        pose = next((state for state in poses if state['reaction'] is reaction), None)
        if pose is None or pose.get('outcome') != 'pose budget exhausted':
            continue
        for identity, state in intended_addition_products(species, reaction).items():
            if (identity in connected_addition_products(species)
                    or any(len(association_products(record)) == 1
                           and canonical_identity(association_products(record)[0])['id'] == identity
                           for record in associations)
                    or state.get('fallback_failed')):
                continue
            try:
                point = _prepare_declared_product(state, species, par, qc, identity)
                if point is None:
                    pending = True
                    continue
            except (ValueError, OSError, RuntimeError) as error:
                state['fallback_failed'] = True
                pending = True
                logger.warning('%s: no assumed PST was added because the intended '
                               'product could not be retained: %s', reaction.instance_name, error)
                continue
            warning = (f'{reaction.instance_name}: assigning assumed PST capture for stable '
                f'product {routing_name(point)} because reverse beta scission and '
                f'forward force searches did not locate its entrance saddle '
                f'({pose.get("outcome", "search finished")}). The separate association '
                'class did not establish this connection; barrierless association '
                'is assumed, not demonstrated.')
            record = dict(product=point, reactants=[species.fragA, species.fragB],
                source_job=point.source_job, validated=True, declared=True,
                warning=warning, reaction=reaction.instance_name,
                level='L2' if par.get('high_level') else 'L1',
                reaction_energy_kcal=(point.energy + point.zpe
                    - species.energy - species.zpe) * constants.AUtoKCAL)
            associations.append(record)
            _record(state, declared_pst=True, warning=warning,
                    declared_product=identity, declared_source_job=point.source_job)
            logger.warning('%s', warning)
    return pending
