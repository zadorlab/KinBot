"""Automatic KinBot network to CBH/ANL production planning.

The ordinary KinBot search remains the authority for accepted wells,
products, transition states, frequencies, and hindered rotors.  This module
freezes that live network, expands every requested CBH tree, deduplicates the
required electronic states, and selects the most expensive calculation tier
allowed by one explicit size policy.  Execution and assembly consume this
record; users never enumerate CBH reference species or balance reactions.
"""

from __future__ import annotations

from dataclasses import asdict
from copy import deepcopy
from collections import Counter
from contextlib import ExitStack
import fcntl
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

import numpy as np
from ase import Atoms

from kinbot.anl.atct import _canonical_smiles, load_atct_references
from kinbot.anl.cbh import (cbh_network_requirements, cbh_network_states,
                            cbh_size_metrics, FormationEnthalpy,
                            generate_cbh_reaction, select_cbh_ladder,
                            zero_k_from_composite_record)
from kinbot.anl.dispatch import (_file_hash, _geometry_hash, _load, advance,
                                 preflight_until_scheduler_ready, prepare,
                                 SchedulerUnavailableError, _verify_execution,
                                 _verify_stage_files)
from kinbot.anl.model import ComponentResult, IncompleteRecipeError
from kinbot.anl.recipes import ANL_REDUCIBLE_FAMILIES, recipe
from kinbot.anl.validation import (assemble_profiled_anl0,
                                   assemble_profiled_anl0_f12,
                                   assemble_profiled_anl1,
                                   assemble_profiled_anl1_f12,
                                   automatic_composite_spec)
from kinbot.anl.workflow import _verified_task_result, task_component
from kinbot.execution import atomic_json
from kinbot.species_routing import (configured_reaction_selection,
                                    routing_name)
from kinbot.theory import (DEFAULT_ANL_SIZE_POLICY,
                           automatic_cbh_anl_requested, resolve_profiles,
                           validate_anl_size_policy)


# Public compatibility alias used by validation helpers and existing scripts.
DEFAULT_SIZE_POLICY = DEFAULT_ANL_SIZE_POLICY

_METHOD_LADDERS = {
    # ANL1 and ANL0 use different optimized geometries and higher-order
    # increments.  A failed ANL1 calculation therefore falls through to the
    # geometry-compatible conventional/F12 partner or to L3; it is not
    # silently relabeled as ANL0.  Larger states can still be assigned ANL0
    # directly by the size policy and CBH nodes may use different exact tiers.
    'ANL1-F12': ('ANL1-F12', 'ANL1', 'L3', 'L3-SP@L2', 'L2'),
    'ANL1': ('ANL1', 'L3', 'L3-SP@L2', 'L2'),
    'ANL0-F12': ('ANL0-F12', 'ANL0', 'L3', 'L3-SP@L2', 'L2'),
    'ANL0': ('ANL0', 'L3', 'L3-SP@L2', 'L2'),
}


def method_fallback_ladder(method):
    """Return the declared, method-preserving automatic fallback order."""
    try:
        return _METHOD_LADDERS[method]
    except KeyError as error:
        raise ValueError(
            'Automatic composite_method must be ANL0, ANL0-F12, ANL1, '
            'or ANL1-F12.') from error


def _resolve_user_executable(command):
    """Resolve a command without requiring a login-shell PATH mutation.

    User-managed scientific programs are commonly installed into isolated
    prefixes below ``~/.local``.  Search only their conventional ``bin``
    directories and accept the result only when it is unambiguous.
    """
    executable = shutil.which(command)
    if executable is not None:
        return executable
    if os.path.basename(command) != command:
        return None
    local = Path.home() / '.local'
    candidates = [local / 'bin' / command]
    if local.is_dir():
        candidates.extend(sorted(local.glob(f'*/bin/{command}')))
    matches = []
    for candidate in candidates:
        if (candidate.is_file() and os.access(candidate, os.X_OK)
                and candidate not in matches):
            matches.append(candidate)
    if len(matches) > 1:
        raise FileNotFoundError(
            f'Executable {command!r} has multiple user installations: '
            + ', '.join(str(path) for path in matches)
            + '. Select one with its command parameter or environment variable.')
    return str(matches[0].resolve()) if matches else None


def automatic_requested(parameters):
    """Whether this ordinary KinBot input requests a new automatic solve."""
    return automatic_cbh_anl_requested(parameters)


def _planning_profiles(parameters):
    """Resolve profiles from a full input or a minimal validation mapping."""
    values = dict(parameters)
    for key, default in {
            'qc': 'gauss', 'method': 'b3lyp', 'basis': '6-31G',
            'high_level_method': 'b3lyp', 'high_level_basis': '6-31G',
            'qc_command': 'g16', 'profiled_theory': 1,
            'theory_preset': '', 'l1': '', 'l2': '',
            'l1_profile': {}, 'l2_profile': {}, 'l3_overrides': {},
            'l3_resource_overrides': {}, 'fc_model_path': '__planning__',
            'fc_task_name': 'omol', 'fc_device': 'cpu'}.items():
        values.setdefault(key, default)
    return resolve_profiles(values)


def validate_mess_environment(parameters):
    """Resolve only the solvers used after the VRC/composite join."""
    checked = {}

    def require_command(key, needed):
        if not needed:
            return
        environment_key = {
            'mess_command': 'KINBOT_MESS_COMMAND',
            'messpf_command': 'KINBOT_MESSPF_COMMAND',
        }.get(key)
        value = (os.environ.get(environment_key, '').strip()
                 if environment_key else '')
        if not value:
            value = parameters.get(key, key.removesuffix('_command'))
        try:
            command = shlex.split(str(value))
        except ValueError as error:
            raise ValueError(f'Invalid {key}: {error}') from error
        if not command:
            raise ValueError(f'{key} must name an executable.')
        executable = _resolve_user_executable(command[0])
        if executable is None:
            raise FileNotFoundError(
                f'{key} executable {command[0]!r} is unavailable; configure '
                'it before starting automatic CBH/ANL work.')
        command[0] = executable
        parameters[key] = shlex.join(command)
        checked[key] = executable

    require_command('messpf_command', bool(parameters.get('run_messpf')))
    require_command(
        'mess_command', parameters.get('me') == 1
        and bool(parameters.get('run_me')))
    return checked


def validate_automatic_environment(parameters, *, include_mess=True,
                                   include_vrc=True):
    """Validate one automatic branch without coupling independent branches."""
    if not automatic_requested(parameters):
        return {}
    checked = (validate_mess_environment(parameters)
               if include_mess else {})
    if include_vrc and parameters.get('rotdpy_run'):
        from kinbot.rotdpy import ensure_available
        checked['rotdpy'] = ensure_available()
    if parameters.get('queuing') == 'slurm':
        for command in ('sbatch', 'squeue'):
            executable = shutil.which(command)
            if executable is None:
                raise FileNotFoundError(
                    f'{command} is unavailable for the requested Slurm run.')
            checked[command] = executable

    # Resolve deterministic scientific dependencies at the composite branch
    # boundary. Dispatcher preflight repeats these checks inside its generated
    # site environment.
    from kinbot.anl.site import _executable

    def require_program(key, program, backend):
        executable = _executable(program, backend)
        if executable is None:
            raise FileNotFoundError(
                f'Required {backend} executable {program!r} is unavailable; '
                f'configure KINBOT_{backend.upper()}_ROOT, '
                f'KINBOT_{program.upper()}_EXECUTABLE, or PATH before '
                'starting automatic CBH/ANL work.')
        checked[key] = str(executable)
        return executable

    profiles = _planning_profiles(parameters)
    for level, profile in profiles.items():
        if profile.calculator == 'gaussian':
            parts = shlex.split(profile.command or 'g16')
            if not parts:
                raise ValueError(f'{level} Gaussian command is empty.')
            require_program(f'{level}_gaussian', parts[0], 'gaussian')
        elif profile.calculator == 'fairchem':
            try:
                import fairchem  # noqa: F401
            except ImportError as error:
                raise ImportError(
                    f'{level} requires the FairChem package.') from error
            from kinbot.fairchem_utils import resolve_model_checkpoint
            checkpoint = resolve_model_checkpoint(profile.model_path)
            if checkpoint is None:
                raise FileNotFoundError(
                    f'{level} FairChem checkpoint {profile.model_path!r} is '
                    'not present in the configured Hugging Face cache. Cache '
                    'it before starting the automatic run.')
            checked[f'{level}_fairchem_checkpoint'] = str(checkpoint)

    if include_vrc and parameters.get('rotdpy_run') and str(
            parameters.get('pp_orient', 'homo')).casefold() == 'homo':
        from kinbot.vrc_orbitals import pivot_backend, molpro_pivot_settings
        if pivot_backend(parameters) == 'molpro':
            molpro_pivot_settings(parameters)
            require_program('pivot_molpro', 'molpro', 'molpro')
        else:
            require_program('formchk', 'formchk', 'gaussian')
            require_program('cubegen', 'cubegen', 'gaussian')
    try:
        import atct.api  # noqa: F401
    except ImportError as error:
        raise ImportError(
            'Automatic CBH/ANL requires the ATcT Python client.') from error
    checked['atct_client'] = 'available'
    return checked


def _sha256_json(value):
    return hashlib.sha256(json.dumps(
        value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def _finite(value, label):
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f'{label} is unavailable.') from error
    if not math.isfinite(result):
        raise ValueError(f'{label} is unavailable.')
    return result


def _resolved_l2_theory(parameters):
    """Return the L2 identity used by both KinBot and automatic assembly."""
    profiles = _planning_profiles(parameters)
    try:
        profile = profiles['l2']
    except KeyError as error:
        raise ValueError('Automatic CBH/ANL requires a resolved L2 profile.') \
            from error
    method = profile.method.upper()
    from kinbot.anl.basis_reuse import canonical_basis
    basis = canonical_basis(profile.basis)
    if (profile.calculator != 'gaussian' or method not in ('B3LYP', 'B2PLYP')
            or basis is None or (method == 'B3LYP' and basis != 'cc-pVTZ')):
        raise ValueError(
            'Automatic ANL production requires Gaussian B3LYP/cc-pVTZ '
            'or B2PLYP-D3(BJ) with cc-pV(T,Q)Z / aug-cc-pV(T,Q)Z at L2.')
    kwargs = {str(key).casefold(): str(value).upper()
              for key, value in profile.calculator_kwargs.items()}
    dispersion = kwargs.get('empiricaldispersion', '')
    if method == 'B2PLYP' and dispersion != 'GD3BJ':
        raise ValueError(
            'Automatic B2PLYP L2 requires EmpiricalDispersion=GD3BJ.')
    if method == 'B3LYP' and dispersion:
        raise ValueError(
            'The automatic B3LYP ANL surface must not add dispersion.')
    composite_method = ('B2PLYP-D3BJ' if method == 'B2PLYP' else 'B3LYP')
    return {
        'calculator': 'gaussian', 'method': method, 'basis': basis,
        'dispersion': dispersion, 'composite_method': composite_method,
        'label': profile.label or (
            f'B2PLYP-D3(BJ)/{basis}' if method == 'B2PLYP'
            else 'B3LYP/cc-pVTZ'),
    }


def _l2_species_record(species, l2_theory, *, identity_smiles=None,
                       routing_identity=None):
    """Freeze one accepted L2 point with an explicit energy identity.

    Stable points use their own canonical SMILES. A transition state has no
    unique equilibrium connectivity, so its identity is anchored to the
    reactant SMILES and its routing identity is the reaction name. Keeping
    that choice explicit avoids inventing a TS connectivity while still
    binding every component in the barrier difference to the same state.
    """
    symbols = list(map(str, species.atom))
    positions = [[float(value) for value in row] for row in species.geom]
    identity_smiles = _canonical_smiles(
        species.smiles if identity_smiles is None else identity_smiles)
    if not identity_smiles:
        raise ValueError('Accepted L2 point needs an explicit SMILES identity.')
    molecule = {
        'symbols': symbols, 'positions': positions,
        'charge': int(species.charge), 'multiplicity': int(species.mult),
    }
    geometry_sha256 = _geometry_hash(Atoms(symbols=symbols,
                                           positions=positions))
    payload = {
        'schema': 1, 'provider': 'kinbot-accepted-l2',
        'routing_name': (routing_name(species) if routing_identity is None
                         else str(routing_identity)),
        'smiles': identity_smiles,
        'molecule': molecule,
        'energy_hartree': _finite(species.energy, 'accepted L2 energy'),
        'harmonic_zpe_hartree': _finite(species.zpe,
                                        'accepted L2 harmonic ZPE'),
        'frequencies_cm_inverse': [
            _finite(value, 'accepted L2 frequency')
            for value in getattr(species, 'freq', ())],
        'geometry_sha256': geometry_sha256,
        'source_job': getattr(species, 'source_job', None),
        'source_row_id': getattr(species, 'source_row_id', None),
        'l2_theory': dict(l2_theory),
    }
    from kinbot.anl.basis_reuse import exported
    basis_records = exported(species)
    if basis_records:
        payload['anl_basis_reuse'] = basis_records
    payload['record_sha256'] = _sha256_json(payload)
    if getattr(species, 'spin_orbit_correction', None) is not None:
        payload['spin_orbit_correction'] = dict(species.spin_orbit_correction)
        payload['record_sha256'] = _sha256_json({key: value for key, value in payload.items()
                                                if key != 'record_sha256'})
    molecule['smiles'] = payload['smiles']
    molecule['source'] = {
        'provider': payload['provider'],
        'geometry_sha256': geometry_sha256,
        'record_sha256': payload['record_sha256'],
        'energy_hartree': payload['energy_hartree'],
        'harmonic_zpe_hartree': payload['harmonic_zpe_hartree'],
        'source_job': payload['source_job'],
        'source_row_id': payload['source_row_id'],
        'l2_theory': dict(l2_theory),
    }
    if basis_records:
        molecule['source']['anl_basis_reuse'] = deepcopy(basis_records)
    payload['molecule'] = molecule
    return payload


def _validate_policy(policy):
    """Compatibility wrapper for the lightweight configuration validator."""
    return validate_anl_size_policy(policy)


def highest_tier(smiles, charge, multiplicity, policy,
                 requested_method='ANL0-F12'):
    """Select a deterministic upper calculation tier from CBH connectivity."""
    method_fallback_ladder(requested_method)
    policy = _validate_policy(policy)
    metrics = cbh_size_metrics(
        smiles, charge=charge, multiplicity=multiplicity)
    for policy_name, tier in (
            ('full_anl0_f12', requested_method),
            ('l3_geometry', 'L3'),
            ('l3_single_point', 'L3-SP@L2')):
        limits = policy[policy_name]
        if all(metrics[key] <= limits['max_' + key]
               for key in ('atoms', 'heavy_atoms', 'heavy_bonds')):
            return tier, metrics
    return 'L2', metrics


def _highest_reaction(smiles, rung, charge, multiplicity):
    for candidate in range(rung, -1, -1):
        reaction = generate_cbh_reaction(
            smiles, candidate, charge=charge,
            multiplicity=multiplicity)
        if reaction is not None:
            return reaction
    # Small saturated species such as methane are legitimate CBH-0 terminal
    # references: their only connectivity reaction would contain the target
    # itself. Invalid or state-inconsistent connectivity raises above and is
    # not converted into a terminal.
    return None


def _reaction_identity(root, index, reaction):
    """Return the public family and original motif recorded by discovery.

    Reaction classes use compact internal ``family_name`` values (for example
    ``hs`` and ``h2elim``) and some classes may transform ``instance`` while
    constructing constraints.  ``reac_type`` and ``reac_inst`` are the
    authoritative public identifiers created by ``ReactionFinder`` before the
    reaction object is constructed.  They are also the identifiers accepted
    by ``selected_reactions``.
    """
    families = getattr(root, 'reac_type', ())
    instances = getattr(root, 'reac_inst', ())
    family = (families[index] if index < len(families)
              else getattr(reaction, 'family_name', 'unknown'))
    motif = (instances[index] if index < len(instances)
             else getattr(reaction, 'instance', None))
    return str(family), motif


def build_network_request(root, parameters):
    """Freeze one completed KinBot reaction network and expand its CBH trees."""
    requested = str(parameters.get('composite_method', '')).upper()
    requested_ladder = method_fallback_ladder(requested)
    rung_policy = parameters.get('cbh_rung', 'auto')
    if rung_policy == 'auto':
        max_rung = 3
    elif (not isinstance(rung_policy, bool)
          and isinstance(rung_policy, int) and rung_policy in range(4)):
        max_rung = rung_policy
    else:
        raise ValueError(
            'Automatic CBH rung policy must be auto, 0, 1, 2, or 3.')
    policy = _validate_policy(parameters.get(
        'anl_size_policy', DEFAULT_SIZE_POLICY))
    l2_theory = _resolved_l2_theory(parameters)

    # An explicit motif selector is a request for those reaction channels,
    # rather than permission to silently keep whichever subset survived.
    # Ordinary unconstrained KinBot searches retain their historical behavior.
    selected = configured_reaction_selection(
        parameters.get('selected_reactions', {}), root)
    if selected:
        accepted = {}
        statuses = getattr(root, 'reac_ts_done', ())
        for index, reaction in enumerate(getattr(root, 'reac_obj', ())):
            if index >= len(statuses) or statuses[index] != -1:
                continue
            family, motif = _reaction_identity(root, index, reaction)
            if motif is not None:
                accepted.setdefault(family, set()).add(
                    tuple(map(int, motif)))
        missing = {
            family: [list(motif) for motif in map(tuple, motifs)
                     if motif not in accepted.get(family, set())]
            for family, motifs in selected.items()
        }
        missing = {family: motifs for family, motifs in missing.items()
                   if motifs}
        if missing:
            raise RuntimeError(
                'Automatic CBH/ANL requires every explicitly selected '
                'reaction channel to complete before planning; missing '
                f'channels: {missing}. Existing calculation results were '
                'preserved for restart.')

    stable = {}
    route_to_smiles = {}

    def add_stable(species, role):
        record = _l2_species_record(species, l2_theory)
        smiles = record['smiles']
        state = (record['molecule']['charge'],
                 record['molecule']['multiplicity'])
        key = (smiles, *state)
        existing = stable.get(key)
        if existing is not None:
            roles = sorted(set(existing['roles']) | {role})
            # Several reaction paths can reach the same product.  Use the
            # lowest accepted L2 E+ZPE record exactly once, matching KinBot's
            # conformer/product selection rule, and retain every network role.
            if (record['energy_hartree'] + record['harmonic_zpe_hartree'] <
                    existing['energy_hartree'] +
                    existing['harmonic_zpe_hartree']):
                record['roles'] = roles
                stable[key] = record
            else:
                existing['roles'] = roles
        else:
            record['roles'] = [role]
            stable[key] = record
        route = routing_name(species)
        previous = route_to_smiles.setdefault(route, smiles)
        if previous != smiles:
            raise ValueError(f'{route}: routing identity maps to two SMILES.')

    add_stable(root, 'initial_well')
    reactions = []
    transition_states = {}
    complexes = {}
    for index, reaction in enumerate(getattr(root, 'reac_obj', ())):
        statuses = getattr(root, 'reac_ts_done', ())
        if index >= len(statuses) or statuses[index] != -1:
            continue
        products = []
        for product in reaction.products:
            add_stable(product, 'reaction_product')
            products.append(routing_name(product))
        family, _ = _reaction_identity(root, index, reaction)
        barrierless = family == 'hom_sci'
        ts_name = None
        if not barrierless:
            ts = reaction.ts
            ts_name = str(reaction.instance_name)
            if ts_name in transition_states:
                raise ValueError(f'Duplicate transition-state identity {ts_name}.')
            transition_states[ts_name] = _l2_species_record(
                ts, l2_theory, identity_smiles=root.smiles,
                routing_identity=ts_name)
            transition_states[ts_name]['stationary_point'] = 'transition_state'
            transition_states[ts_name]['identity_kind'] = \
                'reactant_connectivity_anchor'
        reactions.append({
            'name': str(reaction.instance_name), 'family': str(family),
            'reactant': routing_name(root), 'products': sorted(products),
            'transition_state': ts_name, 'barrierless': barrierless,
        })
        if not barrierless and hasattr(reaction.ts, 'stereopath_metadata'):
            # Previously this classification was used only by final PES
            # export. Graph reuse must protect it before expensive QC too.
            from kinbot.reaction_path import reaction_path_id
            reactions[-1]['path_class'] = reaction_path_id(reaction)
        if getattr(reaction, 'do_vdW', False):
            point = reaction.irc_prod_opt.species
            record = _l2_species_record(point, l2_theory)
            route = routing_name(point)
            if '.' not in record['smiles']:
                raise ValueError(f'{route}: product complex lacks disconnected fragment identity.')
            if (Counter(point.atom) != Counter(root.atom) or point.charge != root.charge):
                raise ValueError(f'{route}: product complex does not conserve parent composition/charge.')
            tier, metrics = highest_tier(root.smiles, root.charge, root.mult, policy, requested)
            record.update(highest_tier=tier, size_metrics=metrics,
                          fallback_tiers=list(requested_ladder[requested_ladder.index(tier):]))
            entry = dict(record=record, products=sorted(products))
            if route in complexes and complexes[route] != entry:
                raise ValueError(f'{route}: conflicting accepted product complexes.')
            complexes[route] = entry

    cbh_targets = {}
    calculated_states = {}
    terminals = {}
    for record in stable.values():
        molecule = record['molecule']
        reaction = _highest_reaction(
            record['smiles'], max_rung, molecule['charge'],
            molecule['multiplicity'])
        if reaction is None:
            calculated_states.setdefault(
                record['smiles'], [molecule['charge'],
                                   molecule['multiplicity']])
            formula = dict(Counter(record['molecule']['symbols']))
            terminals.setdefault(record['smiles'], {
                'formula': formula,
                'state': [molecule['charge'], molecule['multiplicity']]})
            cbh_targets[routing_name_from_record(record)] = {
                'target_smiles': record['smiles'],
                'requested_rung': 0, 'selected_structural_rung': None,
                'rung_policy': rung_policy,
                'terminal_atct': True,
            }
            continue
        # Plan every structurally valid rung through the selected maximum.
        # Runtime failures can therefore lower the rung without discovering
        # an unplanned reference species after licensed work has begun.
        available_rungs = []
        for candidate in range(reaction.rung, -1, -1):
            candidate_reaction = generate_cbh_reaction(
                record['smiles'], candidate, charge=molecule['charge'],
                multiplicity=molecule['multiplicity'])
            if candidate_reaction is None:
                continue
            available_rungs.append(candidate)
            calculated, leaves = cbh_network_requirements(candidate_reaction)
            states = cbh_network_states(candidate_reaction)
            if set(calculated) != set(states):
                raise RuntimeError(
                    'CBH calculated-species/state expansion disagrees.')
            for smiles, state in states.items():
                previous = calculated_states.setdefault(smiles, list(state))
                if previous != list(state):
                    raise ValueError(
                        f'{smiles}: combined CBH trees require conflicting states.')
            for smiles, (formula, state) in leaves.items():
                value = {'formula': formula, 'state': list(state)}
                previous = terminals.setdefault(smiles, value)
                if previous != value:
                    raise ValueError(
                        f'{smiles}: conflicting terminal CBH identity.')
        cbh_targets[routing_name_from_record(record)] = {
            'target_smiles': reaction.target_smiles,
            'requested_rung': reaction.rung,
            'selected_structural_rung': reaction.rung,
            'available_structural_rungs': available_rungs,
            'rung_policy': rung_policy,
            'reaction': asdict(reaction),
        }

    states = []
    live_by_identity = {
        (record['smiles'], record['molecule']['charge'],
         record['molecule']['multiplicity']): record
        for record in stable.values()}
    for smiles, (charge, multiplicity) in sorted(calculated_states.items()):
        live = live_by_identity.get((smiles, charge, multiplicity))
        tier, metrics = highest_tier(
            smiles, charge, multiplicity, policy, requested)
        states.append({
            'smiles': smiles, 'charge': charge,
            'multiplicity': multiplicity, 'highest_tier': tier,
            'fallback_tiers': list(
                requested_ladder[requested_ladder.index(tier):]),
            'size_metrics': metrics,
            'source': ('network_l2' if live is not None
                       else 'automatic_reference_l2'),
            'network_record': live,
        })
    for name, record in transition_states.items():
        molecule = record['molecule']
        tier, metrics = highest_tier(
            record['smiles'], molecule['charge'], molecule['multiplicity'],
            policy, requested)
        record['highest_tier'] = tier
        record['fallback_tiers'] = list(
            requested_ladder[requested_ladder.index(tier):])
        record['size_metrics'] = metrics

    thermochemistry_states = {}
    for entry in states:
        key = _state_key(entry['smiles'], entry['charge'],
                         entry['multiplicity'])
        thermochemistry_states[key] = {
            'smiles': entry['smiles'], 'charge': entry['charge'],
            'multiplicity': entry['multiplicity'],
            'source': entry['source'],
        }
    for smiles, terminal in terminals.items():
        charge, multiplicity = terminal['state']
        key = _state_key(smiles, charge, multiplicity)
        live = live_by_identity.get((smiles, charge, multiplicity))
        thermochemistry_states.setdefault(key, {
            'smiles': smiles, 'charge': charge,
            'multiplicity': multiplicity,
            'source': ('network_l2' if live is not None
                       else 'automatic_reference_l2'),
        })

    max_jobs = parameters.get('queue_job_limit', -1)
    if isinstance(max_jobs, bool) or not isinstance(max_jobs, int):
        raise ValueError('queue_job_limit must be an integer.')
    if max_jobs < 1:
        max_jobs = 1
    result = {
        'schema': 1, 'status': 'planned',
        'requested_method': requested,
        'requested_cbh_rung': rung_policy,
        'l2_theory': l2_theory,
        'atct_version': str(parameters.get('atct_version', '1.220')),
        'resources': {
            'partition': parameters.get('queue_name'),
            'cores_per_job': int(parameters.get('ppn', 1)),
            'global_max_jobs': max_jobs,
            'scf_convergence': float(parameters.get(
                'anl_scf_convergence', 1.e-8)),
            'cc_convergence': float(parameters.get(
                'anl_cc_convergence', 1.e-7)),
            'geometry_fmax': float(parameters.get('anl_geometry_fmax', 5.e-4)),
            'minimum_recovery': parameters.get('anl_minimum_recovery', {}),
            'l3_max_retries': parameters.get('anl_l3_max_retries', 1),
            'require_l3_geometry': bool(parameters.get('anl_require_l3_geometry', 1)),
            'f12_augmented': bool(parameters.get(
                'anl_f12_augmented', 0)),
            'augmented': parameters.get('anl_augmented'),
            'cv_f12_auxiliary': parameters.get('anl_cv_f12_auxiliary', {}),
            'component_version': 2,
        },
        'size_policy': policy,
        'network': {
            'initial': routing_name(root),
            'route_to_smiles': dict(sorted(route_to_smiles.items())),
            'stable_species': sorted(stable.values(),
                                     key=lambda item: item['routing_name']),
            'transition_states': transition_states,
            'reactions': sorted(reactions, key=lambda item: item['name']),
        },
        'cbh': {
            'targets': cbh_targets, 'calculated_states': states,
            'terminal_atct_species': terminals,
            'thermochemistry_states': [
                thermochemistry_states[key]
                for key in sorted(thermochemistry_states)],
        },
    }
    if complexes:
        result['network']['product_complexes'] = complexes
    # Keep the in-memory contract identical to its persisted representation:
    # CBH dataclass states are tuples before JSON serialization. Otherwise a
    # legitimate later network expansion can mistake them for changed states.
    return json.loads(json.dumps(result, allow_nan=False))


def routing_name_from_record(record):
    value = record.get('routing_name')
    if not isinstance(value, str) or not value:
        raise ValueError('Network L2 record has no routing identity.')
    return value


def write_network_request(root, parameters, path='anl_network_request.json'):
    """Write the immutable automatic plan beside the KinBot calculation."""
    destination = Path(path).expanduser().resolve()
    atomic_json(destination, build_network_request(root, parameters))
    return destination


def _component_dict(component):
    value = asdict(component)
    value['settings'] = dict(value.get('settings', {}))
    return value


def _ase_energy_component(run_dir, task_id, *, key, method, basis, state_id):
    run_dir, spec, state = _load(run_dir)
    task = next((item for item in spec['tasks'] if item['id'] == task_id), None)
    entry = state['tasks'].get(task_id)
    if (task is None or task.get('kind') != 'ase_optimize'
            or entry is None or entry.get('status') != 'complete'):
        raise IncompleteRecipeError(f'{task_id}: completed optimizer is unavailable.')
    _verify_stage_files(run_dir, task, entry)
    execution_path = run_dir / 'tasks' / task_id / 'execution.json'
    execution = json.loads(execution_path.read_text())
    final_hash = _verify_execution(run_dir, task, entry, execution)
    value = execution.get('details', {}).get('energy_hartree')
    if (not isinstance(value, (int, float)) or isinstance(value, bool)
            or not math.isfinite(value) or final_hash is None):
        raise ValueError(f'{task_id}: optimizer energy record is invalid.')
    return ComponentResult(
        key=key, value_hartree=float(value), quantity='electronic',
        method=method, basis=basis,
        backend=task['profile']['calculator'].lower(), state_id=state_id,
        charge=spec['molecule'].get('charge', 0),
        multiplicity=spec['molecule'].get('multiplicity', 1),
        geometry_sha256=final_hash,
        source_sha256=_file_hash(execution_path),
        source=str(execution_path),
        settings={'optimizer': execution['details'].get('optimizer')},
        review_required=False)


def _l2_source_component(source_record, *, key, quantity, value, method,
                         basis, state_id):
    molecule = source_record['molecule']
    source = molecule['source']
    return ComponentResult(
        key=key, value_hartree=float(value), quantity=quantity,
        method=method, basis=basis, backend='kinbot', state_id=state_id,
        charge=molecule['charge'], multiplicity=molecule['multiplicity'],
        geometry_sha256=source['geometry_sha256'],
        source_sha256=source['record_sha256'],
        source=(f"KinBot accepted L2 record {source.get('source_job')}"
                f"#{source.get('source_row_id')}"),
        settings={'provider': source.get('provider')}, review_required=False)


def _vpt2_zpe_components(run_dir, *, state_id):
    run_dir, spec, task, execution, native, parsed = _verified_task_result(
        run_dir, 'gaussian_vpt2')
    if parsed.get('review_required'):
        return None
    try:
        harmonic_cm = float(parsed['zpe_cm_inverse']['harmonic'])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError('gaussian_vpt2: harmonic ZPE is missing.') from error
    from ase.units import Hartree, invcm
    harmonic = harmonic_cm * invcm / Hartree
    common = dict(
        basis=parsed['basis'], backend='gaussian', state_id=state_id,
        charge=spec['molecule'].get('charge', 0),
        multiplicity=spec['molecule'].get('multiplicity', 1),
        geometry_sha256=execution['geometry_sha256'],
        source_sha256=execution['artifacts'][task['result_parser']['file']],
        source=str(native), review_required=False)
    harmonic_component = ComponentResult(
        key='harmonic_zpe', value_hartree=harmonic, quantity='zpe',
        method=(parsed['method'] + ('-D3BJ' if
                parsed.get('dispersion') == 'GD3BJ' else '')),
        settings={'dispersion': parsed.get('dispersion')}, **common)
    correction = task_component(
        run_dir, 'gaussian_vpt2', key='vpt2_correction',
        state_id=state_id)
    return harmonic_component, correction


def _simple_composite(recipe_name, molecule, components, electronic_keys,
                      zero_point_keys):
    if not components or not electronic_keys or not zero_point_keys:
        raise ValueError('Reduced composite expression is incomplete.')
    if set(electronic_keys) | set(zero_point_keys) != set(components):
        raise ValueError('Reduced composite expression does not use each component.')
    electronic = math.fsum(components[key].value_hartree
                           for key in electronic_keys)
    zero_point = math.fsum(components[key].value_hartree
                           for key in zero_point_keys)
    return {
        'schema': 1, 'status': 'complete', 'recipe': recipe_name,
        'recipe_version': 1,
        'charge': molecule.get('charge', 0),
        'multiplicity': molecule.get('multiplicity', 1),
        'electronic_hartree': electronic,
        'zero_point_hartree': zero_point,
        'zero_k_hartree': math.fsum((electronic, zero_point)),
        'components': {key: _component_dict(value)
                       for key, value in components.items()},
        'electronic_terms': [
            {'component': key, 'coefficient': 1}
            for key in electronic_keys],
        'zero_point_terms': [
            {'component': key, 'coefficient': 1}
            for key in zero_point_keys],
    }


def _component_family_omissions(availability):
    """Return every common-component fallback, best expression first."""
    from kinbot.anl.recipes import ANL1_INCREMENT_FAMILIES
    order = ANL_REDUCIBLE_FAMILIES if isinstance(availability, dict) and 'higher_order' in availability else ANL1_INCREMENT_FAMILIES + ANL_REDUCIBLE_FAMILIES[1:]
    if (not isinstance(availability, dict)
            or set(availability) != set(order)
            or any(not isinstance(value, bool)
                   for value in availability.values())):
        raise ValueError('ANL component-family availability is invalid.')
    missing = {
        family for family in order
        if not availability[family]}
    available = tuple(
        family for family in order
        if availability[family])
    result = []
    for count in range(len(available) + 1):
        for extra in combinations(available, count):
            omitted = missing | set(extra)
            result.append(tuple(
                family for family in order
                if family in omitted))
    return tuple(result)


def _required_geometries(spec):
    if not spec.get('intent', {}).get('require_l3_geometry'):
        return set()
    from kinbot.anl.protocol import omitted
    return {t['id'] for t in spec['tasks'] if t['kind'] == 'ase_optimize'
            and not t.get('anharmonic_basis_extension')} - omitted(spec)


def assemble_available_profiles(run_dir, source_record, destination, *,
                                state_id, stationary_point='minimum',
                                parameters=None):
    """Assemble every complete tier without converting bad data to fallback."""
    run_dir, spec, state = _load(run_dir)
    if spec.get('name') != 'anl-automatic-post-l2':
        raise ValueError('Automatic profile assembly needs an automatic graph.')
    if stationary_point not in ('minimum', 'transition_state'):
        raise ValueError('Invalid stationary point.')
    missing_geometry = [ident for ident in _required_geometries(spec)
                        if state['tasks'].get(ident, {}).get('status') != 'complete']
    if missing_geometry:
        raise ValueError('Required L3 geometry is not complete: ' + ', '.join(missing_geometry))
    from kinbot.anl.native_minimum import require_validated
    require_validated(run_dir, spec)
    molecule = spec['molecule']
    # SO is a post-QC additive component. Resolve current input data also for
    # cached L2 reference models, without changing their native QC provenance.
    # A TS uses a reactant SMILES only as a routing anchor: it must not inherit
    # that stable species' spectroscopic correction.
    if parameters is not None and stationary_point == 'minimum':
        from kinbot.electronic_states import model_for_species
        model = model_for_species(SimpleNamespace(
            smiles=source_record['smiles'], charge=molecule['charge']), parameters)
        if model is not None:
            if model['ground_multiplicity'] != molecule['multiplicity']:
                raise ValueError('Cached QC multiplicity disagrees with its electronic-state model.')
            source_record = deepcopy(source_record)
            source_record.pop('spin_orbit_correction', None)
            if 'spin_orbit_correction' in model:
                source_record['spin_orbit_correction'] = deepcopy(model['spin_orbit_correction'])
    theory = source_record.get('l2_theory')
    if (not isinstance(theory, dict)
            or theory.get('composite_method') not in ('B3LYP',
                                                       'B2PLYP-D3BJ')
            or theory.get('basis') not in ('cc-pVTZ', 'cc-pVQZ', 'aug-cc-pVTZ', 'aug-cc-pVQZ')):
        raise ValueError('Automatic L2 theory provenance is incomplete.')
    l2_method = theory['composite_method']
    l2_label = theory['label']
    statuses = {task['id']: state['tasks'].get(task['id'], {}).get(
        'status', 'waiting') for task in spec['tasks']}
    from kinbot.anl import protocol
    statuses.update({n:'skipped' for n in protocol.omitted(spec)})
    unfinished = {key: value for key, value in statuses.items()
                  if value not in ('complete', 'unavailable', 'skipped')}
    if unfinished:
        raise RuntimeError(f'Automatic graph is unfinished: {unfinished}')
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    profiles = {'thermochemistry': {}, 'barrier': {}}

    def save(role, label, record, filename):
        correction = source_record.get('spin_orbit_correction')
        if correction is not None and 'spin_orbit' not in record['components']:
            from kinbot.anl.workflow import state_correction_component
            requirement = next(item for item in recipe('ANL0').requirements
                               if item.key == 'spin_orbit')
            component = state_correction_component(
                requirement=requirement, value_hartree=correction['value_hartree'],
                state_id=state_id, charge=molecule['charge'],
                multiplicity=molecule['multiplicity'], source=correction['source'])
            record['components']['spin_orbit'] = asdict(component)
            record['electronic_terms'].append({'component': 'spin_orbit', 'coefficient': 1})
            record['electronic_hartree'] += component.value_hartree
            record['zero_k_hartree'] += component.value_hartree
        if correction is not None:
            if abs(record['components']['spin_orbit']['value_hartree']
                   - correction['value_hartree']) > 1.e-12:
                raise ValueError('Assembled spin-orbit component disagrees with the requested correction.')
            record['spin_orbit_model'] = deepcopy(correction)
        path = destination / filename
        path.write_text(json.dumps(record, indent=2, sort_keys=True) + '\n')
        profiles[role][label] = str(path)

    declared = set(statuses)
    # The native molecule also covers disconnected product complexes. CBH
    # connectivity validation deliberately rejects those as fragmentation targets.
    from ase.data import atomic_numbers
    electrons = sum(atomic_numbers[s] for s in molecule['symbols']) - molecule.get('charge', 0)
    vpt2 = None
    if statuses.get('gaussian_vpt2') == 'complete':
        vpt2 = _vpt2_zpe_components(run_dir, state_id=state_id)
    source_harmonic = _l2_source_component(
        source_record, key='harmonic_zpe', quantity='zpe',
        value=source_record['harmonic_zpe_hartree'], method=l2_method,
        basis=theory['basis'], state_id=state_id)
    source_electronic = _l2_source_component(
        source_record, key='electronic', quantity='electronic',
        value=source_record['energy_hartree'], method=l2_method,
        basis=theory['basis'], state_id=state_id)

    common_family_tasks = {
        'dboc': ('cfour_dboc',),
        'scalar_relativistic': ('rel_dkh', 'rel_nonrel'),
        'core_valence': (() if all(
            symbol in ('H', 'He') for symbol in molecule['symbols']) else
            ('cv_ae_tz', 'cv_ae_qz', 'cv_fc_tz', 'cv_fc_qz')),
    }
    if spec.get('intent', {}).get('component_version') == 2:
        common_family_tasks['core_valence'] = tuple(
            t['id'] for t in spec['tasks'] if t['id'].startswith('cv_'))
        common_family_tasks['scalar_relativistic'] = tuple(
            t['id'] for t in spec['tasks'] if t['id'].startswith('rel_'))
    primary_geometry, harmonic_tasks = protocol.sources(spec)
    l3_status = statuses.get(primary_geometry) if primary_geometry != 'initial' else 'skipped'
    if l3_status in ('complete', 'unavailable', 'skipped'):
        common = dict(
            state_id=state_id, spin_orbit_hartree=source_record.get(
                'spin_orbit_correction', {}).get('value_hartree', 0.),
            spin_orbit_source=source_record.get('spin_orbit_correction', {}).get(
                'source', 'Spin-free approximation: no species-specific SO correction supplied.'),
            spin_orbit_backend='manual', base_run=run_dir,
            vpt2_method=l2_method,
            f12_augmented=bool(spec.get('intent', {}).get(
                'f12_augmented', False)))
        high_graph = spec['intent']['highest_tier'] in ('ANL1', 'ANL1-F12')
        recipe_configs = ((
            ('ANL1-F12', assemble_profiled_anl1_f12,
             ('f12_qz', 'f12_5z', 'anl1_5z', 'anl1_6z'), 'anl1_f12'),
            ('ANL1', assemble_profiled_anl1,
             ('anl1_5z', 'anl1_6z'), 'anl1'),
        ) if high_graph else (
            ('ANL0-F12', assemble_profiled_anl0_f12,
             ('f12_tz', 'f12_qz', 'anl0_qz', 'anl0_5z'), 'anl0_f12'),
            ('ANL0', assemble_profiled_anl0,
             ('anl0_qz', 'anl0_5z'), 'anl0'),
        ))
        if spec.get('intent', {}).get('component_version', 1) == 2:
            # F12 geometries, CV and DBOC are different components. Never
            # relabel them as a completed conventional ANL fallback.
            recipe_configs = tuple(row for row in recipe_configs
                                   if row[0] == spec['intent']['highest_tier'])
        for family, assembler, reference_ids, stem in recipe_configs:
            if not (set(reference_ids) <= declared and all(
                    statuses[key] == 'complete' for key in reference_ids)):
                continue
            family_tasks = {
                **common_family_tasks,
                'higher_order': (() if electrons <= 2 else (
                    ('ccsdt_tz', 'ccsdtq_tz',
                     'ccsdtq_dz', 'ccsdtqp_dz')
                    if family in ('ANL1', 'ANL1-F12') else
                    ('ccsdt_dz', 'ccsdtq_dz'))),
            }
            if family in ('ANL1', 'ANL1-F12'):
                family_tasks.pop('higher_order')
                family_tasks.update(higher_order_tz=() if electrons <= 2 else ('ccsdt_tz', 'ccsdtq_tz'),
                                    higher_order_dz=() if electrons <= 2 else ('ccsdtq_dz', 'ccsdtqp_dz'))
            family_available = {
                component_family: all(
                    task in declared and statuses[task] == 'complete'
                    for task in tasks)
                for component_family, tasks in family_tasks.items()
            }
            # Emit every scientifically valid subset of complete additive
            # families.  The CBH solver can then choose the best *common*
            # expression across a reaction without rerunning a species that
            # completed more corrections than another member.  Missing
            # paired corrections are always omitted atomically.
            omission_sets = _component_family_omissions(family_available)
            for index, omitted in enumerate(omission_sets):
                omission_statuses = {
                    item: {task: statuses.get(task, 'not_declared')
                           for task in family_tasks[item]}
                    for item in omitted
                }

                def annotate(record):
                    if omitted:
                        record['reduced_recipe'].update({
                            'reason': (
                                'automatic common-component fallback; no '
                                'partial correction differences are used'),
                            'omitted_family_task_statuses': omission_statuses,
                        })
                    return record

                suffix = '' if not omitted else f'_reduced_{index:02d}'
                # Build the barrier expression without the VPT2 term. The
                # separate label prevents thermochemical and barrier records
                # from ever being confused.
                harmonic = annotate(assembler(
                    run_dir, run_dir, run_dir, harmonic_only=True,
                    omitted_families=omitted,
                    l2_geometry_fallback=source_harmonic, **common))
                save('barrier', harmonic['recipe'], harmonic,
                     f'{stem}{suffix}_harmonic.json')
                if stationary_point == 'minimum' and vpt2 is not None:
                    thermal = annotate(assembler(
                        run_dir, run_dir, run_dir, harmonic_only=False,
                        omitted_families=omitted,
                        l2_geometry_fallback=source_harmonic, **common))
                    save('thermochemistry', thermal['recipe'], thermal,
                         f'{stem}{suffix}.json')

    if statuses.get(primary_geometry) == 'complete' and len(harmonic_tasks) == 1 and \
            statuses.get(harmonic_tasks[0]) == 'complete':
        geometry_profile = next(t['profile'] for t in spec['tasks']
                                if t['id'] == primary_geometry)
        geometry_method = geometry_profile['method']
        geometry_basis = geometry_profile['basis']
        geometry_label = f'{geometry_method}/{geometry_basis}'
        electronic = _ase_energy_component(
            run_dir, primary_geometry, key='electronic', method=geometry_method,
            basis=geometry_basis, state_id=state_id)
        harmonic = task_component(
            run_dir, harmonic_tasks[0], key='harmonic_zpe', state_id=state_id)
        harmonic_components = {
            'electronic': electronic, 'harmonic_zpe': harmonic}
        harmonic_label = (
            f'L3:{geometry_label}//{geometry_label}:harmonic-ZPE')
        harmonic_record = _simple_composite(
            harmonic_label, molecule, harmonic_components, ('electronic',),
            ('harmonic_zpe',))
        save('barrier', harmonic_label, harmonic_record, 'l3_harmonic.json')
        components = dict(harmonic_components)
        suffix = 'harmonic-ZPE'
        if stationary_point == 'minimum' and vpt2 is not None:
            components['vpt2_correction'] = vpt2[1]
            suffix = l2_method + '-anharmonic-correction'
        label = f'L3:{geometry_label}//{geometry_label}:{suffix}'
        save('thermochemistry', label, _simple_composite(
            label, molecule, components, ('electronic',),
            tuple(key for key in components if key != 'electronic')),
             'l3.json')

    if statuses.get('l3_sp_l2') == 'complete':
        electronic = task_component(
            run_dir, 'l3_sp_l2', key='electronic', state_id=state_id)
        harmonic_components = {
            'electronic': electronic, 'harmonic_zpe': source_harmonic}
        sp_label = f'{electronic.method}/{electronic.basis}'
        harmonic_label = (
            f'L3:{sp_label}//{l2_label}:harmonic-ZPE')
        save('barrier', harmonic_label, _simple_composite(
            harmonic_label, molecule, harmonic_components, ('electronic',),
            ('harmonic_zpe',)), 'l3_sp_l2_harmonic.json')
        components = {'electronic': electronic}
        if stationary_point == 'minimum' and vpt2 is not None:
            components.update(harmonic_zpe=vpt2[0],
                              vpt2_correction=vpt2[1])
            suffix = l2_method + '-anharmonic-ZPE'
        else:
            components['harmonic_zpe'] = source_harmonic
            suffix = l2_method + '-harmonic-ZPE'
        label = f'L3:{sp_label}//{l2_label}:{suffix}'
        save('thermochemistry', label, _simple_composite(
            label, molecule, components, ('electronic',),
            tuple(key for key in components if key != 'electronic')),
             'l3_sp_l2.json')

    # A VPT2-only refinement must not rebind old L3-SP@L2 energies. The L2
    # fallback itself uses the new electronic energy and Hessian as a pair.
    refined = next((t.get('vpt2_geometry_refinement') for t in spec['tasks']
                    if t['id'] == 'gaussian_vpt2'), None)
    if refined and all(statuses.get(refined[k]) == 'complete'
                       for k in ('geometry_task', 'harmonic_task')):
        source_electronic = _ase_energy_component(run_dir, refined['geometry_task'],
            key='electronic', method=l2_method, basis=theory['basis'], state_id=state_id)
        source_harmonic = task_component(run_dir, refined['harmonic_task'],
            key='harmonic_zpe', state_id=state_id)
    harmonic_components = {
        'electronic': source_electronic, 'harmonic_zpe': source_harmonic}
    harmonic_label = f'L2:{l2_label}:harmonic-ZPE'
    save('barrier', harmonic_label, _simple_composite(
        harmonic_label, molecule, harmonic_components, ('electronic',),
        ('harmonic_zpe',)), 'l2_harmonic.json')
    components = {'electronic': source_electronic}
    if stationary_point == 'minimum' and vpt2 is not None:
        components.update(harmonic_zpe=vpt2[0], vpt2_correction=vpt2[1])
        suffix = 'anharmonic-ZPE'
    else:
        components['harmonic_zpe'] = source_harmonic
        suffix = 'harmonic-ZPE'
    label = f'L2:{l2_label}:{suffix}'
    save('thermochemistry', label, _simple_composite(
        label, molecule, components, ('electronic',),
        tuple(key for key in components if key != 'electronic')),
         'l2.json')
    # A missing or rejected anharmonic correction must still leave a complete
    # same-method harmonic profile available to every member of a CBH
    # reaction.  Exact labels below prevent ambiguity between the two.
    for label, path in profiles['barrier'].items():
        profiles['thermochemistry'].setdefault(label, path)
    (destination / 'profiles.json').write_text(json.dumps({
        'schema': 1, 'status': 'complete', 'state_id': state_id,
        'stationary_point': stationary_point, 'task_statuses': statuses,
        'profiles': profiles,
    }, indent=2, sort_keys=True) + '\n')
    return profiles


def _read_json(path, label):
    try:
        value = json.loads(Path(path).read_text())
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError(f'{label} is not valid JSON: {path}') from error
    if not isinstance(value, dict):
        raise ValueError(f'{label} must be a JSON object: {path}')
    return value


def _state_key(smiles, charge, multiplicity):
    return f'{_canonical_smiles(smiles)}|{int(charge)}|{int(multiplicity)}'


def _safe_state_directory(smiles, charge, multiplicity):
    digest = hashlib.sha256(_state_key(
        smiles, charge, multiplicity).encode()).hexdigest()[:16]
    return f'state_{digest}'


def _reference_input(source_input, entry, directory, model_path,
                     queue_job_limit=1):
    """Create one ordinary, restartable KinBot L2/HIR reference input."""
    source = _read_json(source_input, 'parent KinBot input')
    source.update({
        'title': 'automatic_cbh_reference_' + directory.name,
        'smiles': entry['smiles'], 'structure': [], 'bimol': 0,
        'charge': entry['charge'], 'mult': entry['multiplicity'],
        # This is a different molecule, not another conformer of the parent.
        # Its explicit SMILES defines its stereochemistry; a serialized
        # parent geometry identity/population cannot be transferred to it.
        'stereo_reference': None, 'optical_population': 'specified',
        'pes_barrier_reference': None,
        'reaction_search': 0, 'selected_reactions': {},
        'pes': 0, 'specific_reaction': 0, 'skip_chemids': [],
        'stop_product_reaction_search': 1,
        'conformer_search': 1, 'high_level': 1, 'rotor_scan': 1,
        'vrc_tst_scan': 0, 'vrc_tst_noscan': 0, 'rotdpy_run': 0,
        'me': 0, 'run_me': 0, 'run_messpf': 0,
        'cbh_rung': 0, 'anl_handoff_manifest': '',
        'cbh_thermochemistry_models': '',
        'thermochemistry_model_output': str(model_path),
        # Reference drivers share a cross-process admission lock.  Each sees
        # the automatic branch's reserved total, rather than interpreting a
        # per-driver value as a user-wide queue limit.
        'queue_job_limit': int(queue_job_limit), 'do_clean': False,
    })
    for key in ('fc_model_path', 'q_temp', 'q_temp_hi', 'q_temp_mp2',
                'q_temp_l3'):
        value = source.get(key)
        if isinstance(value, str) and value and not os.path.isabs(value):
            candidate = (Path(source_input).resolve().parent / value).resolve()
            if candidate.exists():
                source[key] = str(candidate)
    path = directory / 'input.json'
    path.write_text(json.dumps(source, indent=2, sort_keys=True) + '\n')
    return path


def _model_record(model_path, entry, l2_theory):
    library = _read_json(model_path, 'automatic L2 thermochemistry model')
    models = library.get('species')
    if library.get('schema') != 1 or not isinstance(models, dict):
        raise ValueError(f'{model_path}: invalid thermochemistry model library.')
    canonical = _canonical_smiles(entry['smiles'])
    matches = [value for key, value in models.items()
               if _canonical_smiles(key) == canonical]
    if not matches:
        # Legacy exported reference models used the geometry-perceived
        # localized bond orders as the library key. Reconcile only the
        # requested reference; never broaden ATcT/database identity matching.
        from kinbot.reference_identity import reference_smiles_match
        matches = [value for key, value in models.items()
                   if reference_smiles_match(entry['smiles'], key)]
    if len(matches) != 1:
        raise ValueError(f'{model_path}: expected one model for {canonical}.')
    model = deepcopy(matches[0])
    if (model.get('charge') != entry['charge']
            or model.get('multiplicity') != entry['multiplicity']):
        raise ValueError(f'{canonical}: automatic L2 model state differs.')
    if _canonical_smiles(model['smiles']) != canonical:
        from kinbot.reference_identity import reference_smiles_match
        if not reference_smiles_match(entry['smiles'], model['smiles']):
            raise ValueError(f'{canonical}: automatic L2 model identity differs.')
        # Preserve the original source payload and its record hash. This
        # reconciliation describes the imported model, not a rewritten source.
        model['identity_reconciliation'] = {
            'perceived_smiles': model['smiles'],
            'requested_smiles': entry['smiles'],
        }
        model['smiles'] = canonical
    symbols = list(model.get('symbols', ()))
    positions = model.get('positions')
    atoms = Atoms(symbols=symbols, positions=positions)
    source = model.get('source', {})
    energy = _finite(source.get('electronic_energy_hartree'),
                     f'{canonical} L2 electronic energy')
    zpe = _finite(source.get('harmonic_zpe_hartree'),
                  f'{canonical} L2 harmonic ZPE')
    digest = _file_hash(model_path)
    geometry_hash = _geometry_hash(atoms)
    source_geometry_hash = source.get('geometry_sha256')
    legacy_geometry_hash = hashlib.sha256(np.asarray(
        atoms.positions, dtype='<f8').tobytes()).hexdigest()
    if source_geometry_hash not in (geometry_hash, legacy_geometry_hash):
        raise ValueError(
            f'{canonical}: automatic L2 model geometry hash differs.')
    molecule = {
        'symbols': symbols, 'positions': atoms.positions.tolist(),
        'charge': entry['charge'], 'multiplicity': entry['multiplicity'],
        'smiles': canonical,
        'source': {
            'provider': 'automatic-kinbot-reference-l2',
            'geometry_sha256': geometry_hash, 'record_sha256': digest,
            'exported_geometry_sha256': source_geometry_hash,
            'geometry_hash_format': (
                'symbols-and-positions-json'
                if source_geometry_hash == geometry_hash
                else 'legacy-position-bytes'),
            'energy_hartree': energy, 'harmonic_zpe_hartree': zpe,
            'model_file': str(Path(model_path).resolve()),
            'l2_theory': dict(l2_theory),
        },
    }
    if source.get('anl_basis_reuse'):
        molecule['source']['anl_basis_reuse'] = deepcopy(source['anl_basis_reuse'])
    record = {
        'schema': 1, 'provider': 'automatic-kinbot-reference-l2',
        'routing_name': model.get('name', _safe_state_directory(
            canonical, entry['charge'], entry['multiplicity'])),
        'smiles': canonical, 'molecule': molecule,
        'energy_hartree': energy, 'harmonic_zpe_hartree': zpe,
        'frequencies_cm_inverse': list(model.get(
            'frequencies_cm_inverse', ())),
        'l2_theory': dict(l2_theory),
        'geometry_sha256': geometry_hash, 'record_sha256': digest,
        **({'spin_orbit_correction': dict(source['spin_orbit_correction'])}
           if 'spin_orbit_correction' in source else {}),
        'thermochemistry_model': model,
        'thermochemistry_model_file': str(Path(model_path).resolve()),
    }
    from kinbot.anl.reference_frequencies import recover
    return recover(record)


def _pid_matches_reference(pid, input_path, directory):
    """Reject stale or reused PIDs before attaching to a child driver."""
    proc = Path('/proc') / str(pid)
    try:
        command = (proc / 'cmdline').read_bytes().replace(b'\0', b' ').decode()
        cwd = (proc / 'cwd').resolve()
    except (OSError, UnicodeDecodeError):
        return False
    return (cwd == directory.resolve() and 'kinbot.kb' in command
            and str(input_path.resolve()) in command)


def _run_reference_l2(entries, source_input, root, max_jobs, l2_theory):
    """Run external CBH references through ordinary KinBot, with one slot each."""
    root.mkdir(parents=True, exist_ok=True)
    pending = []
    records = {}
    for entry in entries:
        key = _state_key(entry['smiles'], entry['charge'],
                         entry['multiplicity'])
        directory = root / _safe_state_directory(
            entry['smiles'], entry['charge'], entry['multiplicity'])
        model = directory / 'thermochemistry_model.json'
        if model.is_file():
            records[key] = _model_record(model, entry, l2_theory)
            continue
        directory.mkdir(parents=True, exist_ok=True)
        input_path = directory/'input.json'
        pid_path = directory / 'driver.pid'
        if pid_path.is_file():
            try:
                pid = int(pid_path.read_text().strip())
                os.kill(pid, 0)
                if not _pid_matches_reference(pid, input_path, directory):
                    raise ProcessLookupError
            except (OSError, ValueError):
                pass
            else:
                pending.append((key, entry, directory, input_path, model, pid))
                continue
        input_path = _reference_input(
            source_input, entry, directory, model, queue_job_limit=max_jobs)
        pending.append((key, entry, directory, input_path, model, None))

    active = []
    while pending or active:
        from kinbot.pes_phase import checkpoint, ExplorationReopened
        try:
            checkpoint()
        except ExplorationReopened:
            # Child L2 controllers own separate reference directories. Leave
            # them running; the next branch pass adopts their recorded PIDs.
            for row in active:
                for stream in row[-2:]:
                    if stream is not None:
                        stream.close()
            raise
        while pending and len(active) < max_jobs:
            key, entry, directory, input_path, model, existing_pid = \
                pending.pop(0)
            if existing_pid is None:
                stdout = (directory / 'driver.stdout').open('a')
                stderr = (directory / 'driver.stderr').open('a')
                environment = dict(os.environ)
                # Orphaned composite jobs may still occupy branch slots while
                # a replacement controller builds missing L2 references.
                # Count the whole automatic branch, including those jobs.
                environment['KINBOT_QUEUE_LOCK'] = str(
                    (root.parent / '.submission.lock').resolve())
                environment['KINBOT_QUEUE_ROOT'] = str(root.parent.resolve())
                environment['KINBOT_QUEUE_ROOT_RECURSIVE'] = '1'
                process = subprocess.Popen(
                    [sys.executable, '-m', 'kinbot.kb', str(input_path)],
                    cwd=directory, stdout=stdout, stderr=stderr,
                    env=environment)
                pid_path = directory / 'driver.pid'
                pid_temporary = pid_path.with_suffix('.pid.tmp')
                pid_temporary.write_text(f'{process.pid}\n')
                os.replace(pid_temporary, pid_path)
                pid = process.pid
            else:
                process, pid, stdout, stderr = None, existing_pid, None, None
            active.append((process, pid, key, entry, directory, input_path,
                           model, stdout, stderr))
        if not active:
            break
        time.sleep(2.)
        remaining = []
        for (process, pid, key, entry, directory, input_path, model, stdout,
             stderr) in active:
            if process is not None:
                returncode = process.poll()
                running = returncode is None
            else:
                try:
                    os.kill(pid, 0)
                except OSError:
                    running, returncode = False, None
                else:
                    running = _pid_matches_reference(
                        pid, input_path, directory)
                    returncode = None
            if running:
                remaining.append((process, pid, key, entry, directory,
                                  input_path, model, stdout, stderr))
                continue
            if stdout is not None:
                stdout.close()
            if stderr is not None:
                stderr.close()
            if returncode in (None, 0) and not model.is_file():
                # The controller can leave the process table before its final
                # model becomes visible through a shared filesystem.
                deadline = time.monotonic() + 60.
                while time.monotonic() < deadline and not model.is_file():
                    time.sleep(1.)
            if process is None and not model.is_file():
                # A controller inherited from an earlier parent disappeared
                # without publishing its final model.  Its exit status is no
                # longer observable, so replace it exactly once with a child
                # owned by this process.  A failure of that replacement has a
                # real Popen return code and follows the hard-failure path
                # below instead of being resubmitted indefinitely.
                (directory / 'driver.pid').unlink(missing_ok=True)
                input_path = _reference_input(
                    source_input, entry, directory, model, queue_job_limit=max_jobs)
                pending.append((key, entry, directory, input_path, model,
                                None))
                continue
            if (returncode not in (None, 0)) or not model.is_file():
                diagnostic = directory / 'driver.stderr'
                tail = (diagnostic.read_text(errors='replace').splitlines()[-60:]
                        if diagnostic.is_file() else [])
                raise RuntimeError(
                    f'{entry["smiles"]}: automatic L2 reference run failed '
                    f'with status {returncode}.\n' + '\n'.join(tail))
            records[key] = _model_record(model, entry, l2_theory)
        active = remaining
    return records


def _prepare_stable_graph(plan, entry, record, graph):
    graph.parent.mkdir(parents=True,exist_ok=True)
    with (graph.parent/'.prepare.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (graph/'workflow.json').is_file():
            return
        specification = automatic_composite_spec(
            record['molecule'], highest_tier=entry['highest_tier'],
            max_nodes=plan['resources']['global_max_jobs'],
            partition=plan['resources']['partition'],
            vpt2_method=plan['l2_theory']['method'],
            vpt2_basis=plan['l2_theory']['basis'],
            vpt2_dispersion=plan['l2_theory']['dispersion'],
            scf_convergence=plan['resources']['scf_convergence'],
            cc_convergence=plan['resources']['cc_convergence'],
            geometry_fmax=plan['resources'].get('geometry_fmax', 1.e-4),
            minimum_recovery=plan['resources'].get('minimum_recovery', {}),
            f12_augmented=plan['resources'].get(
                'f12_augmented', False),
            augmented=plan['resources'].get('augmented'),
            cv_f12_auxiliary=plan['resources'].get('cv_f12_auxiliary'),
            component_version=plan['resources'].get('component_version', 1),
            require_l3_geometry=plan['resources'].get('require_l3_geometry', True),
            l3_max_retries=plan['resources'].get('l3_max_retries', 1))
        prepare(specification, graph)


def _prepare_ts_graph(plan, entry, graph):
    graph.parent.mkdir(parents=True,exist_ok=True)
    with (graph.parent/'.prepare.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (graph/'workflow.json').is_file():
            return
        specification = automatic_composite_spec(
            entry['molecule'], highest_tier=entry['highest_tier'],
            max_nodes=plan['resources']['global_max_jobs'],
            partition=plan['resources']['partition'],
            stationary_point='transition_state',
            vpt2_method=plan['l2_theory']['method'],
            vpt2_basis=plan['l2_theory']['basis'],
            vpt2_dispersion=plan['l2_theory']['dispersion'],
            scf_convergence=plan['resources']['scf_convergence'],
            cc_convergence=plan['resources']['cc_convergence'],
            geometry_fmax=plan['resources'].get('geometry_fmax', 1.e-4),
            minimum_recovery=plan['resources'].get('minimum_recovery', {}),
            f12_augmented=plan['resources'].get(
                'f12_augmented', False),
            augmented=plan['resources'].get('augmented'),
            cv_f12_auxiliary=plan['resources'].get('cv_f12_auxiliary'),
            component_version=plan['resources'].get('component_version', 1),
            require_l3_geometry=plan['resources'].get('require_l3_geometry', True),
            l3_max_retries=plan['resources'].get('l3_max_retries', 1))
        prepare(specification, graph)

def _prepare_graphs(plan, sources, root, selection=None):
    root.mkdir(parents=True, exist_ok=True)
    graphs = {}
    from kinbot.anl.ts_reuse import load as load_ts_aliases
    aliases = load_ts_aliases(plan, root.parent)
    from kinbot.pes_selection import task_names, graph_keys
    needed_ts = task_names(plan, aliases, selection)
    from kinbot.anl.pes_ts_reuse import load as load_pes_aliases
    external = load_pes_aliases(root.parent)
    required = graph_keys(plan, needed_ts)
    external = {n:v for n,v in external.items() if n in required}
    started = time.monotonic()
    total = (len(plan['cbh']['calculated_states'])
             + len(needed_ts - set(aliases)) - len(external)
             + len(plan['network'].get('product_complexes', {})))
    progress_path = root.parent / 'composite_preflight.json'

    def check_graph(graph, name):
        from kinbot.pes_phase import checkpoint
        checkpoint()
        record = {'schema': 1, 'status': 'running', 'controller_pid': os.getpid(),
                  'graph': name, 'directory': str(graph),
                  'graphs_complete': len(graphs), 'graphs_total': total}

        def publish(update):
            if update.get('phase') != 'waiting_for_scheduler':
                record.pop('detail', None)
            record.update(update, updated_at=time.time(),
                          elapsed_seconds=round(time.monotonic() - started, 1))
            atomic_json(progress_path, record)

        publish({'phase': 'checking_graph'})
        try:
            result = preflight_until_scheduler_ready(
                graph, skip_optional=True, interval=20., progress=publish)
        except Exception as error:
            publish({'status': 'failed', 'error': str(error)})
            raise
        publish({'phase': 'graph_checked', 'graphs_complete': len(graphs) + 1,
                 **result})

    stable_inputs = []
    for entry in plan['cbh']['calculated_states']:
        key = _state_key(entry['smiles'], entry['charge'],
                         entry['multiplicity'])
        record = sources[key]
        directory = root / _safe_state_directory(
            entry['smiles'], entry['charge'], entry['multiplicity'])
        stable_inputs.append(('stable:'+key, entry, record, directory))
    for route, entry in plan['network'].get('product_complexes', {}).items():
        record = entry['record']
        directory = root / ('complex_'+hashlib.sha256(route.encode()).hexdigest()[:16])
        stable_inputs.append(('complex:'+route, record, record, directory))
    for key, entry, record, directory in stable_inputs:
        if key in external:
            continue
        if entry.get('graph_revision'):
            directory = directory.with_name(directory.name+'_'+entry['graph_revision'])
        graph = directory / 'composite'
        if not (graph / 'workflow.json').is_file():
            directory.mkdir(parents=True, exist_ok=True)
            _prepare_stable_graph(plan, entry, record, graph)
        with (graph/'drive.lock').open('a+') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            check_graph(graph, key)
        graphs[key] = graph
    for name, entry in plan['network']['transition_states'].items():
        if name not in needed_ts or name in aliases or name in external:
            continue
        molecule = entry['molecule']
        directory = root / ('ts_' + hashlib.sha256(
            name.encode()).hexdigest()[:16])
        graph = directory / 'composite'
        _prepare_ts_graph(plan, entry, graph)
        with (graph/'drive.lock').open('a+') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            check_graph(graph, 'ts:' + name)
        graphs['ts:' + name] = graph
    atomic_json(progress_path, {
        'schema': 1, 'status': 'complete', 'phase': 'ready_for_dispatch',
        'controller_pid': os.getpid(), 'graphs_complete': total,
        'graphs_total': total, 'updated_at': time.time(),
        'elapsed_seconds': round(time.monotonic() - started, 1),
    })
    return graphs


def _retry_l3_execution_failures(graph, spec, state):
    """One configurable clean retry; never relax convergence or accept bad data."""
    from kinbot.anl.dispatch import retry_failed
    limit = spec.get('intent', {}).get('l3_max_retries', 0)
    if not limit:
        return state
    for ident in sorted(_required_geometries(spec)):
        from kinbot.anl.refinement import pending as pending_refinement
        if ident in pending_refinement(graph):
            continue
        entry = state['tasks'].get(ident, {})
        if (entry.get('status') not in ('failed', 'unavailable')
                or entry.get('attempt', 1) > limit):
            continue
        outcome = Path(graph) / 'tasks' / ident / 'execution.json'
        execution = json.loads(outcome.read_text()) if outcome.exists() else {}
        phase = entry.get('failure_phase') or execution.get('failure_phase')
        if phase not in ('execution', 'scheduler'):
            continue  # Invalid provenance/parser results require explicit review.
        archive = retry_failed(graph, ident)
        print(f'ANL L3 retry {ident}: archived failed attempt at {archive}',
              file=sys.stderr, flush=True)
        state = _load(graph)[2]
    return state


def _retry_vpt2_framework_failures(graph, state):
    """Apply the bounded native-diagnostic recovery before component assembly."""
    if not any(e.get('status') in ('failed', 'unavailable')
               for e in state['tasks'].values()):
        return state
    from kinbot.anl.dispatch import recover_vpt2_failures
    from kinbot.anl.refinement import pending as pending_refinement
    if pending_refinement(graph):
        return state
    spec = _load(graph)[1]
    if not spec.get('tasks'):
        return state
    return recover_vpt2_failures(graph, spec, state)[1]


def _drive_graphs(graphs, max_jobs, interval=20.):
    """Advance many dispatcher DAGs under one global live-job cap."""
    with ExitStack() as locks:
        for graph in sorted(set(Path(g).resolve() for g in graphs.values())):
            handle = locks.enter_context((graph / 'drive.lock').open('a'))
            while True:
                try:
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    # A sibling may have adopted this shared graph while its
                    # original controller was restarting. Wait; never compete
                    # for its allocations or fail the receiving network.
                    from kinbot.pes_phase import checkpoint
                    checkpoint()
                    time.sleep(interval)
        return _drive_graphs_locked(graphs, max_jobs, interval)


def _drive_graphs_locked(graphs, max_jobs, interval):
    """All composite graph locks are held by this controller."""
    from kinbot import run_policy
    names = sorted(graphs)
    specifications = {name: _load(graphs[name])[1] for name in names}
    required = {name: _required_geometries(specifications[name]) for name in names}
    from kinbot.anl.refinement import window
    for graph in graphs.values():
        window(graph)
    cursor = 0
    scheduler_error = None
    while True:
        try:
            from kinbot.anl.live_control import process as process_controls
            for graph in graphs.values():
                process_controls(graph)
            from kinbot.anl import sharing
            names = [name for name in sorted(graphs) if sharing.discover(graphs[name]) is None]
            # Scientific live edits can change the required dependency chain.
            specifications = {name: _load(graphs[name])[1] for name in names}
            required = {name: _required_geometries(specifications[name]) for name in names}
            states = {
                name: advance(graphs[name], submit=False) for name in names}
            for name in names:
                states[name] = _retry_l3_execution_failures(graphs[name], specifications[name], states[name])
                states[name] = _retry_vpt2_framework_failures(graphs[name], states[name])
            hard = []
            active = 0
            complete = True
            for name, state in states.items():
                for task, entry in state['tasks'].items():
                    status = entry['status']
                    active += status == 'submitted'
                    complete &= status in (
                        'complete', 'unavailable', 'skipped')
                    if (status in ('failed', 'blocked', 'submitting')
                            or (task in required[name] and status in ('unavailable', 'skipped'))):
                        hard.append(f'{name}/{task}={status}')
            runnable = any(e['status'] == 'staged'
                           for state in states.values() for e in state['tasks'].values())
            from kinbot.live_control import holding
            held = any(e['status'] in ('failed','unavailable') and not e.get('vpt2_refinement_exhausted') and holding(
                Path(graphs[name])/'tasks'/task) for name,state in states.items()
                for task,e in state['tasks'].items())
            from kinbot.live_control import find as live_controls
            waiting_for_operator = bool(hard and names and all(
                live_controls(graphs[n]) for n in names))
            for name in names:
                marker = Path(graphs[name])/'live_retry_status.json'
                value = dict(status='waiting_for_live_retry' if waiting_for_operator else 'running',
                             failures=hard if waiting_for_operator else [])
                if waiting_for_operator or marker.exists():
                    if not marker.exists() or json.loads(marker.read_text()) != value:
                        atomic_json(marker, value)
            if hard and not active and not runnable and not held and not waiting_for_operator:
                raise RuntimeError('Automatic composite graph failed: ' +
                                   ', '.join(hard))
            if complete and not held and not hard:
                if all(window(graph, close=True) for graph in graphs.values()):
                    return states
                # A request published before closure takes priority over
                # downstream assembly; poll it under the same graph owner.
                for graph in graphs.values():
                    window(graph)
            slots = run_policy.limit(max_jobs, graphs[names[0]]) - active if names else 0
            for offset in range(len(names)):
                if slots <= 0:
                    break
                name = names[(cursor + offset) % len(names)]
                state = states[name]
                staged = next(
                    (task for task, entry in state['tasks'].items()
                     if entry['status'] == 'staged'), None)
                if staged is None:
                    continue
                states[name] = advance(
                    graphs[name], submit=True, submit_only=[staged])
                if (run_policy.find(graphs[name]) and
                        states[name]['tasks'][staged]['status'] == 'staged'):
                    break  # Shared pool is full; avoid querying it for every graph.
                slots -= 1
        except SchedulerUnavailableError as error:
            message = str(error)
            if message != scheduler_error:
                print(
                    'Automatic composite scheduler access is unavailable; '
                    f'retaining graph state and retrying: {message}',
                    file=sys.stderr, flush=True)
                scheduler_error = message
            time.sleep(float(interval))
            continue
        if scheduler_error is not None:
            print(
                'Automatic composite scheduler access recovered; resuming.',
                file=sys.stderr, flush=True)
            scheduler_error = None
        cursor = (cursor + 1) % max(len(names), 1)
        time.sleep(float(interval))


def _terminal_formation(smiles, state, formula, table, energy):
    record = table.gas_by_smiles(smiles, formula=formula)
    if (record.formation_0k_kj_mol is None
            or record.formation_298k_kj_mol is None):
        raise ValueError(f'{smiles}: terminal ATcT record lacks 0/298 K values.')
    uncertainty = 0. if record.exact else record.uncertainty_kj_mol
    sources = {} if uncertainty is None else {f'atct:{record.atct_id}': uncertainty}
    return FormationEnthalpy(
        target_smiles=smiles, rung=0, method=energy.method,
        reaction_energy_0k_kj_mol=0.,
        formation_0k_kj_mol=record.formation_0k_kj_mol,
        references={smiles: record}, atct_version=table.version,
        atct_source_sha256=table.source_sha256,
        energy_sources={smiles: energy.source},
        stoichiometry={}, formulas={smiles: dict(formula)},
        states={smiles: tuple(state)},
        uncertainty_kj_mol=(0. if record.exact else
                            record.uncertainty_kj_mol),
        uncertainty_components_kj_mol=sources,
        uncertainty_source_sensitivities_kj_mol=sources)


def _write_formation(path, selection, *, terminal=False):
    if terminal:
        formation, reaction, skipped = selection, None, ()
    else:
        formation, reaction, skipped = (
            selection.formation, selection.reaction, selection.skipped)
    payload = {
        'schema': 1, 'status': 'complete',
        'reaction': None if reaction is None else asdict(reaction),
        'formation': asdict(formation), 'skipped_ladder_entries': list(skipped),
    }
    Path(path).write_text(json.dumps(payload, indent=2, sort_keys=True) + '\n')
    return formation


def _reference_thermochemistry_models(reference_entries, sources, graphs):
    """Return external CBH models, enriching only states with an ANL graph.

    Terminal CBH-0 leaves need an L2 partition-function model so that the
    same CBH reaction can be evaluated at finite temperature.  They do not
    need an electronic composite graph because ATcT supplies their formation
    enthalpy.  Calculated intermediate references may have both records and
    can use a completed VPT2 fundamental set when it is dimensionally valid.
    """
    models = {}
    for entry in reference_entries:
        key = _state_key(entry['smiles'], entry['charge'],
                         entry['multiplicity'])
        if sources[key].get('frequency_recovery', {}).get('thermal_spectrum_requires_reexport'):
            raise ValueError(f'{entry["smiles"]}: legacy Gaussian rotor-reduced thermal model '
                'requires re-export with the corrected Hessian frame; saved QC remains reusable: '
                + sources[key]['thermochemistry_model_file'])
        model = dict(sources[key]['thermochemistry_model'])
        graph = graphs.get('stable:' + key)
        if graph is not None:
            from kinbot.anl.thermal import enrich_reference_model
            model = enrich_reference_model(model, graph)
        models[entry['smiles']] = model
    return models


def _artifact(path, label):
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f'{label} is missing: {path}')
    return {'path': str(path), 'sha256': _file_hash(path),
            'bytes': path.stat().st_size}


def _audit_automatic_graph(path):
    """Bind every terminal dispatcher state to its staged and native files."""
    run_dir, spec, state = _load(path)
    tasks = {}
    for task in spec['tasks']:
        ident = task['id']
        entry = state['tasks'].get(ident)
        if not isinstance(entry, dict):
            raise ValueError(f'{run_dir}: task {ident} has no final state.')
        status = entry.get('status')
        if status not in ('complete', 'unavailable', 'skipped'):
            raise ValueError(
                f'{run_dir}: task {ident} is not terminal ({status!r}).')
        record = {'status': status}
        if status == 'complete':
            execution = run_dir / 'tasks' / ident / 'execution.json'
            record['execution'] = _artifact(
                execution, f'{ident} execution')
        else:
            for key in ('unavailable_reason', 'skip_reason', 'skipped_by'):
                if key in entry:
                    record[key] = entry[key]
        tasks[ident] = record
    return {
        'workflow': _artifact(run_dir / 'workflow.json', 'workflow'),
        'state': _artifact(run_dir / 'state.json', 'dispatcher state'),
        'tasks': tasks,
    }


def _audit_rotd_results(plan, parameters, run_dir):
    """Audit selected scalar or state/stage-resolved ROTD calculations."""
    from kinbot.rotdpy import read_result, result_path
    from kinbot.rotdpy_mess import locate_result
    from kinbot.vrc_multistate import channel_sources
    required = parameters.get('rotdpy_validation_profile', 'interface')
    par = {**parameters, 'rotdpy_directory': str(
        run_dir / parameters.get('rotdpy_directory', 'rotdPy'))}

    def scalar(input_path, correction):
        result = read_result(input_path, required_profile=required)
        return {'input': _artifact(input_path, 'ROTD_py input'),
                'result': _artifact(result_path(input_path), 'ROTD_py result'),
                'correction': _artifact(correction, 'VRC correction'),
                'surface_count': result['surface_count'], 'validation': result.get('validation')}

    result = {}
    for reaction in plan['network']['reactions']:
        if not reaction['barrierless']:
            continue
        name = reaction['name']
        located = locate_result(par, name)
        if located is None:
            continue  # same explicit selection/optional fallback policy as MESS
        input_path, multistate = located
        if multistate is None:
            result[name] = scalar(input_path, run_dir / 'vrctst' / f'corr_{name}.json')
            continue
        payload = channel_sources(multistate, required_profile=required)
        result[name] = {'kind': 'multistate', 'manifest': _artifact(multistate, 'ROTD channel'),
            'correction': _artifact(payload['correction'], 'VRC multistate correction'),
            'surface_model': _artifact(payload['surface_model']['source'], 'reviewed surface model'),
            'combination': payload['combination'], 'bottlenecks': [
                {'name': stage['name'], 'coordinate': stage['coordinate'], 'states': [
                    {**{key: state[key] for key in ('multiplicity', 'root', 'energy_offset_cm_inverse')},
                     **scalar(multistate.parent / state['input'], state['correction'])}
                    for state in stage['states']]} for stage in payload['bottlenecks']]}
        if parameters.get('me') and parameters.get('rotdpy_mess_mode') != 'off':
            consumed = _read_json(run_dir / 'me' / 'rotdpy_sources.json', 'MESS ROTD provenance')
            consumed = consumed.get('reactions', {}).get(name, {})
            if consumed.get('manifest_sha256') != payload['manifest_sha256']:
                raise ValueError(f'{name}: MESS consumed a different multistate ROTD manifest.')
            stages = consumed.get('staged_bottlenecks', [])
            if {s['name'] for s in stages} != {s['name'] for s in payload['bottlenecks']}:
                raise ValueError(f'{name}: MESS bottleneck provenance is incomplete.')
            for stage in stages:
                path = run_dir / 'me' / stage['file']
                if not path.is_file() or _file_hash(path) != stage['source_sha256']:
                    raise ValueError(f'{name}: MESS multistate flux table changed.')
            result[name]['mess_provenance'] = consumed
    return result


def finalize_automatic_run(automatic, parameters, *, run_dir='.'):
    """Write the self-contained audit record for a one-input automatic run.

    This is independent of the historical hand-authored end-to-end validation
    manifest. It audits the products requested by the ordinary KinBot input
    and refuses to call a partial run complete.
    """
    run_dir = Path(run_dir).expanduser().resolve()
    if not isinstance(automatic, dict) or automatic.get('status') != 'complete':
        raise ValueError('Automatic CBH/ANL execution is incomplete.')
    execution_path = Path(automatic.get(
        'execution_record', Path(automatic['plan']).with_name(
            'execution.json'))).resolve()
    execution = _read_json(execution_path, 'automatic execution')
    if execution.get('status') != 'complete':
        raise ValueError('Automatic execution record is incomplete.')
    plan_path = Path(execution['plan']).resolve()
    plan = _read_json(plan_path, 'automatic network request')

    formations = {}
    for route, value in sorted(execution.get('formations', {}).items()):
        artifact = _artifact(value, f'{route} formation')
        payload = _read_json(value, f'{route} formation')
        if (payload.get('schema') != 1 or payload.get('status') != 'complete'
                or not isinstance(payload.get('formation'), dict)):
            raise ValueError(f'{route}: automatic formation is incomplete.')
        formations[route] = {
            **artifact, 'reaction': payload.get('reaction'),
            'formation': payload['formation'],
            'skipped_ladder_entries': payload.get(
                'skipped_ladder_entries', []),
        }

    graphs = {
        name: _audit_automatic_graph(path)
        for name, path in sorted(execution.get('graphs', {}).items())}
    handoff = _artifact(execution['handoff_manifest'], 'handoff manifest')
    applied = _read_json(
        run_dir / 'me' / 'anl_handoff.json', 'applied ANL handoff')
    if (applied.get('status') != 'complete'
            or applied.get('manifest_sha256') != handoff['sha256']):
        raise ValueError('Applied ANL handoff does not match the plan.')

    messpf = None
    if parameters.get('run_messpf'):
        from kinbot.anl.thermochemistry import audit_messpf_run
        messpf = audit_messpf_run(run_dir)

    mess = {'status': 'not_requested'}
    if parameters.get('me') == 1:
        inputs = {
            path.name: _artifact(path, 'MESS input')
            for path in sorted((run_dir / 'me').glob('mess_*.inp'))}
        mess = {'status': ('requested' if parameters.get('run_me')
                           else 'prepared'), 'inputs': inputs}
        if parameters.get('run_me'):
            record_path = run_dir / 'me' / 'mess_execution.json'
            record = _read_json(record_path, 'MESS execution')
            if record.get('status') != 'complete' or not isinstance(
                    record.get('jobs'), dict):
                raise ValueError('MESS execution record is incomplete.')
            for name, job in record['jobs'].items():
                output = Path(job.get('output', '')).expanduser()
                if not output.is_absolute():
                    output = run_dir / output
                output = output.resolve()
                if (not output.is_file()
                        or _file_hash(output) != job.get('output_sha256')):
                    raise ValueError(f'{name}: MESS native output hash differs.')
                if 'input' in job or 'input_sha256' in job:
                    input_path = Path(job.get('input', '')).expanduser()
                    if not input_path.is_absolute():
                        input_path = run_dir / input_path
                    input_path = input_path.resolve()
                    if (not input_path.is_file()
                            or _file_hash(input_path)
                            != job.get('input_sha256')):
                        raise ValueError(
                            f'{name}: MESS native input hash differs.')
            status = 'complete'
            if not record['jobs']:
                network_path = run_dir / 'me' / 'mess_networks.json'
                try:
                    networks = json.loads(network_path.read_text())
                except (OSError, json.JSONDecodeError) as error:
                    raise ValueError(
                        f'MESS network manifest is not valid JSON: '
                        f'{network_path}') from error
                if (not isinstance(networks, list)
                        or any(not isinstance(entry, dict)
                               or entry.get('status') != 'no_reactions'
                               for entry in networks)):
                    raise ValueError(
                        'MESS execution has no jobs although a network is '
                        'ready for rate calculation.')
                status = 'no_reactions'
            mess.update(status=status, execution=_artifact(
                record_path, 'MESS execution'), jobs=record['jobs'])

    rotdpy = {}
    if parameters.get('rotdpy_run'):
        rotdpy = _audit_rotd_results(plan, parameters, run_dir)

    report = {
        'schema': 1, 'status': 'complete',
        'requested_method': plan['requested_method'],
        'requested_cbh_rung': plan['requested_cbh_rung'],
        'network': {
            'initial': plan['network']['initial'],
            'reactions': plan['network']['reactions'],
            'stable_species': [entry['routing_name'] for entry in
                               plan['network']['stable_species']],
            'transition_states': sorted(
                plan['network']['transition_states']),
        },
        'plan': _artifact(plan_path, 'automatic network request'),
        'execution': _artifact(execution_path, 'automatic execution'),
        'handoff': {**handoff, 'applied': applied},
        'graphs': graphs, 'formations': formations,
        'messpf': messpf, 'rotdpy': rotdpy, 'mess': mess,
        'scope': {
            'implemented_composites': [
                'ANL0', 'ANL0-F12', 'ANL1', 'ANL1-F12'],
            'cbh_rungs': [0, 1, 2, 3],
            'graph_state': [
                'integral Kekule bond order', 'formal charge',
                'atom-local radical electrons'],
        },
    }
    if plan['network'].get('product_complexes'):
        report['network']['product_complexes'] = sorted(plan['network']['product_complexes'])
    if execution.get('ts_reuse'):
        report['ts_reuse'] = _artifact(execution['ts_reuse']['path'], 'TS reuse proof')
    destination = execution_path.with_name('final_report.json')
    serialized = json.dumps(report, indent=2, sort_keys=True) + '\n'
    if destination.is_file() and destination.read_text() != serialized:
        raise ValueError(
            'Automatic final report differs from the completed artifacts; '
            'use a fresh run directory or remove only the stale report.')
    destination.write_text(serialized)
    return str(destination)


def _complex_binding_method(record, fragments, profiles, energies):
    """Choose a matched harmonic expression, preserving VPT2 for thermochemistry."""
    smiles = record['smiles']
    values = {label: zero_k_from_composite_record(smiles, path)
              for label, path in profiles['barrier'].items()}
    common = set(values)
    for fragment in fragments:
        common &= set(energies[fragment['smiles']])
    method = next((label for label in _ordered_methods({smiles: values, **energies})
                   if label in common), None)
    if method is None:
        raise ValueError('No common accepted harmonic complex/fragment binding-energy method.')
    return method, values


def _choose_common_barrier(profile_sets):
    common = set.intersection(*(set(item) for item in profile_sets))
    ordered = _ordered_methods({'barrier': {label: None
                                            for label in common}})
    if ordered:
        return ordered[0]
    raise ValueError('No common harmonic energy is available for tight barriers.')


def _ordered_methods(energies):
    """Return exact automatic labels from most to least complete."""
    labels = set()
    for profiles in energies.values():
        labels.update(profiles)

    def rank(label):
        harmonic = 'harmonic-ZPE' in label
        if label.startswith('profiled:ANL1-F12'):
            tier = 0
        elif label.startswith('profiled:ANL1') or label == 'ANL1':
            tier = 1
        elif label.startswith('profiled:ANL0-F12'):
            tier = 2
        elif label.startswith('profiled:ANL0') or label == 'ANL0':
            tier = 3
        elif label.startswith('L3:') and '//CCSD(T)/cc-pVTZ' in label:
            tier = 4
        elif label.startswith('L3:'):
            tier = 5
        elif label.startswith('L2:'):
            tier = 6
        else:
            tier = 7
        marker = 'reduced[without='
        if marker in label:
            body = label.split(marker, 1)[1].split(']', 1)[0]
            omitted = tuple(body.split('+'))
        else:
            omitted = ()
        from kinbot.anl.recipes import ANL1_INCREMENT_FAMILIES
        family_order = {name: index for index, name in enumerate(
            ANL_REDUCIBLE_FAMILIES + ANL1_INCREMENT_FAMILIES)}
        omission_order = tuple(family_order[item] for item in omitted)
        # Preserve the requested electronic tier first. Within it, retain as
        # many additive families as possible; for equal counts, the declared
        # family order drops higher-order increments before larger baseline
        # corrections. Harmonic ZPE follows the same electronic expression's
        # accepted anharmonic profile.
        return tier, len(omitted), omission_order, harmonic, label

    return tuple(sorted(labels, key=rank))


def _network_qc_contract(plan):
    """Compare frozen QC while allowing stable-species SO postprocessing edits.

    Only SO metadata and the two record hashes derived from it are omitted.
    Geometry hashes, raw energies, frequencies, states, methods, resources and
    all TS records remain part of the exact comparison.
    """
    result = deepcopy(plan)
    result['resources'].setdefault('require_l3_geometry', False)
    result['resources'].setdefault('l3_max_retries', 0)
    records = list(result['network']['stable_species'])
    records.extend(entry['network_record']
                   for entry in result['cbh']['calculated_states']
                   if entry.get('network_record') is not None)
    for record in records:
        if record.get('provider') != 'kinbot-accepted-l2':
            continue
        record.pop('spin_orbit_correction', None)
        record.pop('record_sha256', None)
        record['molecule']['source'].pop('record_sha256', None)
    return result


def prepare_automatic_cbh_anl(root_species, parameters, *,
                              directory='anl_automatic'):
    """Freeze and atomically publish the accepted network before execution.

    The returned value is plain JSON data.  A VRC worker may therefore mutate
    its private reaction objects and optimized fragment geometries while the
    composite worker consumes this immutable snapshot in parallel.
    """
    base = Path(directory).expanduser().resolve()
    base.mkdir(parents=True, exist_ok=True)
    # Keep the immutable accepted-QC catalog, including previously scheduled
    # saddles. The outer PES selection controls execution and handoff instead
    # of deleting scientific evidence or relabelling a different saddle.
    plan = build_network_request(getattr(root_species, 'anl_accepted_source', root_species), parameters)
    plan_path = base / 'network_request.json'
    if plan_path.is_file():
        previous = _read_json(plan_path, 'automatic network request')
        # Directory revisions are execution provenance, not a changed input.
        old_states = {(r['smiles'],r['charge'],r['multiplicity']):r
                      for r in previous['cbh']['calculated_states']}
        for entry in plan['cbh']['calculated_states']:
            old = old_states.get((entry['smiles'],entry['charge'],entry['multiplicity']), {})
            if 'graph_revision' in old and {k:v for k,v in old.items() if k!='graph_revision'} == entry:
                entry['graph_revision'] = old['graph_revision']
        from kinbot.anl.network_update import enrich_path_metadata
        enriched = enrich_path_metadata(previous, plan)
        if enriched != previous and enriched == plan:
            # Adding a previously unrecorded pathway class changes no QC
            # input, graph identity, energy, geometry, or network membership.
            atomic_json(base/'network_metadata_history'/(_sha256_json(previous)+'.json'), previous)
            atomic_json(plan_path, plan)
            return plan
        if _sha256_json(previous) != _sha256_json(plan):
            same_qc = (_sha256_json(_network_qc_contract(previous))
                       == _sha256_json(_network_qc_contract(plan)))
            if same_qc:
                from kinbot.electronic_states import model_for_species
                for old, new in zip(previous['network']['stable_species'],
                                    plan['network']['stable_species']):
                    if _sha256_json(old) == _sha256_json(new):
                        continue
                    # Only an explicit current input model can replace the
                    # frozen correction. Do not discard standalone source
                    # corrections, or accept unexplained record-hash changes.
                    if (old.get('spin_orbit_correction') == new.get('spin_orbit_correction')
                            or model_for_species(SimpleNamespace(
                                smiles=new['smiles'], charge=new['molecule']['charge']),
                                parameters) is None):
                        same_qc = False
                        break
            if not same_qc:
                from kinbot.anl.network_update import publish
                expanded = publish(previous, plan, base)
                if expanded:
                    return expanded
                raise ValueError(
                    'Accepted KinBot network differs from the existing automatic plan; '
                    'use a fresh calculation directory.')
            # Keep original cache hashes. Assembly reads the current input SO
            # data independently and records it in each composite expression.
            return previous
    else:
        temporary = plan_path.with_suffix('.json.tmp')
        temporary.write_text(json.dumps(
            plan, indent=2, sort_keys=True) + '\n')
        os.replace(temporary, plan_path)
    return plan


def _electronic_state_audit(plan, parameters):
    """Cover the accepted network and every planned CBH rung/reference."""
    from kinbot.electronic_states import audit_electronic_states
    states = []
    for record in [*plan['network']['stable_species'],
                   *(e['record'] for e in plan['network'].get('product_complexes',{}).values())]:
        states.append(dict(smiles=record['smiles'],
                           charge=record['molecule']['charge'],
                           multiplicity=record['molecule']['multiplicity'],
                           role='network_stable'))
    for field in ('calculated_states', 'thermochemistry_states'):
        for record in plan['cbh'][field]:
            states.append(dict(smiles=record['smiles'], charge=record['charge'],
                               multiplicity=record['multiplicity'], role='cbh_' + field))
    for smiles, record in plan['cbh']['terminal_atct_species'].items():
        states.append(dict(smiles=smiles, charge=record['state'][0],
                           multiplicity=record['state'][1], role='atct_terminal'))
    return audit_electronic_states(states, parameters)


def _shared_profiles(base, graphs, parameters, interval, required=None):
    """Carry canonical ownership through assembly, VPT2 and final QC auditing."""
    from kinbot.anl import pes_ts_reuse
    from kinbot.anl import sharing
    external = {**pes_ts_reuse.load(base), **sharing.load(base)}
    if required is not None:
        external = {n:v for n,v in external.items() if n in required}
    profiles = {}
    consumed = {}
    for name, target in external.items():
        graph = pes_ts_reuse.finish(target, interval)
        key = 'ts:'+name if target['kind']=='ts' else name
        state_id = key.removeprefix('stable:')
        profiles[key] = assemble_available_profiles(
            graph, target['record'], base/'profiles'/('shared_'+hashlib.sha256(name.encode()).hexdigest()[:16]),
            state_id=state_id, stationary_point='transition_state' if target['kind']=='ts' else 'minimum',
            parameters=parameters if target['kind']!='ts' else None)
        graphs[key] = graph
        consumed[key] = dict(graph=str(graph), canonical_name=target['name'],
            accepted_source=target['record'], scientific=pes_ts_reuse.scientific(target['plan']))
    if consumed:
        # The global registry can grow while this network assembles. Bind the
        # consumed mapping, not a checksum of that mutable global registry.
        atomic_json(base/'pes_reuse_consumed.json', dict(schema=1, graphs=consumed))
    return external, profiles


def run_automatic_cbh_anl(root_species, parameters, input_file, *,
                          directory='anl_automatic', interval=20., plan=None):
    """Build, execute, solve, and publish a complete automatic CBH/ANL DAG."""
    base = Path(directory).expanduser().resolve()
    base.mkdir(parents=True, exist_ok=True)
    if plan is None:
        plan = prepare_automatic_cbh_anl(
            root_species, parameters, directory=directory)
    elif (not isinstance(plan, dict) or plan.get('schema') != 1
          or plan.get('status') != 'planned'):
        raise ValueError('Prepared automatic CBH/ANL plan is invalid.')
    plan_path = base / 'network_request.json'
    if not plan_path.is_file():
        raise FileNotFoundError(
            'Prepared automatic CBH/ANL plan was not published.')
    saved_plan = _read_json(plan_path, 'automatic network request')
    if _sha256_json(saved_plan) != _sha256_json(plan):
        raise ValueError(
            'Prepared automatic CBH/ANL plan differs from its published file.')

    selection = getattr(root_species, 'anl_pathway_selection', None)
    from kinbot.pes_selection import bind, task_names, project, graph_keys
    bind(base, plan, selection)
    plan = project(plan, selection)

    atomic_json(base / 'electronic_state_audit.json',
                _electronic_state_audit(plan, parameters))

    # Resolve the pinned terminal thermochemistry before launching any
    # licensed electronic-structure calculation. A proxy, cache, identity,
    # or ATcT-version problem must fail cheaply at the planning boundary.
    terminals = plan['cbh']['terminal_atct_species']
    table = load_atct_references(
        terminals, plan['atct_version'],
        Path(parameters.get('atct_cache',
                            '~/.cache/kinbot/atct')).expanduser())

    sources = {}
    for entry in plan['cbh']['calculated_states']:
        record = entry.get('network_record')
        if record is not None:
            sources[_state_key(entry['smiles'], entry['charge'],
                               entry['multiplicity'])] = record
    reference_entries = [
        entry for entry in plan['cbh']['thermochemistry_states']
        if entry['source'] == 'automatic_reference_l2']
    sources.update(_run_reference_l2(
        reference_entries, input_file, base / 'reference_l2',
        plan['resources']['global_max_jobs'], plan['l2_theory']))
    missing = [entry['smiles'] for entry in plan['cbh']['calculated_states']
               if _state_key(entry['smiles'], entry['charge'],
                             entry['multiplicity']) not in sources]
    if missing:
        raise RuntimeError('Automatic L2 source records are missing: ' +
                           ', '.join(missing))

    (base/'ts_private_graphs_complete.json').unlink(missing_ok=True)
    if parameters.get('anl_ts_reuse', False) is not False:
        from kinbot.anl.ts_reuse import install_new
        install_new(plan,base,parameters['anl_ts_reuse'])
        from kinbot.anl.pes_ts_reuse import install as install_pes_reuse
        install_pes_reuse(base,parameters['anl_ts_reuse'])
    graphs = _prepare_graphs(plan, sources, base / 'states', selection=selection)
    _drive_graphs(graphs, plan['resources']['global_max_jobs'], interval)
    atomic_json(base/'ts_private_graphs_complete.json', {'plan_sha256': _sha256_json(saved_plan)})

    profile_root = base / 'profiles'
    from kinbot.anl.ts_reuse import load as load_ts_aliases
    aliases = load_ts_aliases(plan, base)
    needed_ts = task_names(plan, aliases, selection)
    external, profiles = _shared_profiles(base, graphs, parameters, interval, graph_keys(plan, needed_ts))
    for entry in plan['cbh']['calculated_states']:
        key = _state_key(entry['smiles'], entry['charge'],
                         entry['multiplicity'])
        if 'stable:'+key in external:
            profiles[key]=profiles['stable:'+key]
            continue
        profiles[key] = assemble_available_profiles(
            graphs['stable:' + key], sources[key],
            profile_root / _safe_state_directory(
                entry['smiles'], entry['charge'], entry['multiplicity']),
            state_id=key, parameters=parameters)
    for name, record in plan['network']['transition_states'].items():
        if name not in needed_ts or name in aliases or name in external:
            continue
        profiles['ts:' + name] = assemble_available_profiles(
            graphs['ts:' + name], record,
            profile_root / ('ts_' + hashlib.sha256(
                name.encode()).hexdigest()[:16]),
            state_id='ts:' + name, stationary_point='transition_state')
    for alias, canonical in aliases.items():
        if alias in needed_ts:
            profiles['ts:' + alias] = profiles['ts:' + canonical]

    for route, entry in plan['network'].get('product_complexes', {}).items():
        if 'complex:'+route in external:
            continue
        profiles['complex:'+route] = assemble_available_profiles(
            graphs['complex:'+route], entry['record'],
            profile_root/('complex_'+hashlib.sha256(route.encode()).hexdigest()[:16]),
            state_id='complex:'+route, parameters=parameters)

    energies = {}
    for entry in plan['cbh']['calculated_states']:
        key = _state_key(entry['smiles'], entry['charge'],
                         entry['multiplicity'])
        energies[entry['smiles']] = {
            label: zero_k_from_composite_record(entry['smiles'], path)
            for label, path in profiles[key]['thermochemistry'].items()}
    method_ladder = _ordered_methods(energies)
    formations = {}
    formation_paths = {}
    for record in plan['network']['stable_species']:
        route = record['routing_name']
        smiles = record['smiles']
        target = plan['cbh']['targets'][route]
        path = base / 'formations' / (hashlib.sha256(
            route.encode()).hexdigest()[:16] + '.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        if target.get('terminal_atct'):
            key = _state_key(smiles, record['molecule']['charge'],
                             record['molecule']['multiplicity'])
            try:
                method = next(label for label in method_ladder
                              if label in energies[smiles])
            except StopIteration as error:
                raise ValueError(
                    f'{smiles}: no accepted energy exists for an ATcT '
                    'network state.') from error
            energy = energies[smiles][method]
            formation = _terminal_formation(
                smiles, (record['molecule']['charge'],
                         record['molecule']['multiplicity']),
                Counter(record['molecule']['symbols']), table, energy)
            _write_formation(path, formation, terminal=True)
        else:
            point = SimpleNamespace(
                smiles=smiles, charge=record['molecule']['charge'],
                mult=record['molecule']['multiplicity'], wellorts=0,
                atom=record['molecule']['symbols'])
            ladder_selection = select_cbh_ladder(
                point, energies, table,
                max_rung=target['requested_rung'],
                method_ladder=method_ladder)
            formation = _write_formation(path, ladder_selection)
        formations[route] = formation
        formation_paths[route] = path

    # A noncovalent complex has no covalent CBH fragmentation. Its formation
    # enthalpy is the fragment sum plus the computed binding energy, with
    # matched energy methods and the ordinary recursive uncertainty model.
    from kinbot.anl.cbh import CBHReaction, solve_formation_enthalpy
    network_records = {r['routing_name']:r for r in plan['network']['stable_species']}
    for route, entry in plan['network'].get('product_complexes', {}).items():
        record = entry['record']
        fragments = [network_records[name] for name in entry['products']]
        smiles = record['smiles']
        # Binding differences use harmonic profiles for the complex AND its
        # fragments; stable fragment formation references can retain VPT2.
        method, values = _complex_binding_method(
            record, fragments, profiles['complex:'+route], energies)
        stoichiometry = dict(Counter(f['smiles'] for f in fragments))
        stoichiometry[smiles] = -1
        records = {r['smiles']:r for r in [record, *fragments]}
        reaction = CBHReaction(0, smiles, stoichiometry,
            {s:dict(Counter(r['molecule']['symbols'])) for s,r in records.items()},
            {s:(r['molecule']['charge'],r['molecule']['multiplicity']) for s,r in records.items()})
        selected = {f['smiles']:energies[f['smiles']][method] for f in fragments}
        selected[smiles] = values[method]
        formation = solve_formation_enthalpy(reaction, selected, binding_energy=True,
            reference_formations={network_records[name]['smiles']:formations[name] for name in entry['products']})
        path = base/'formations'/(hashlib.sha256(route.encode()).hexdigest()[:16]+'.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        atomic_json(path, dict(schema=1, status='complete', reaction=asdict(reaction),
                               formation=asdict(formation), skipped_ladder_entries=[]))
        formations[route], formation_paths[route] = formation, path

    root_route = plan['network']['initial']
    root_smiles = plan['network']['route_to_smiles'][root_route]
    root_state = next(record for record in plan['network']['stable_species']
                      if record['routing_name'] == root_route)['molecule']
    root_key = _state_key(root_smiles, root_state['charge'],
                          root_state['multiplicity'])
    tight = [item for item in plan['network']['reactions']
             if item['transition_state'] is not None and
             (selection is None or item['name'] in selection['selected'])]
    barrier_label = None
    if tight:
        barrier_label = _choose_common_barrier([
            profiles[root_key]['barrier'],
            *(profiles['ts:' + item['transition_state']]['barrier']
              for item in tight)])

    from kinbot.anl.thermal import handoff_options
    handoff = {
        'schema': 1, 'mode': 'cbh-anl', 'strict': True,
        'species': {}, 'transition_states': {},
    }
    for record in plan['network']['stable_species']:
        route = record['routing_name']
        molecule = record['molecule']
        key = _state_key(record['smiles'], molecule['charge'],
                         molecule['multiplicity'])
        method = formations[route].method
        composite = profiles[key]['thermochemistry'].get(method)
        if composite is None:
            raise ValueError(f'{route}: selected CBH method has no composite file.')
        entry = {
            'composite': composite, 'formation': str(formation_paths[route]),
            'geometry': molecule,
        }
        if route == root_route and barrier_label is not None:
            entry['barrier_composite'] = profiles[key]['barrier'][barrier_label]
        graph = graphs['stable:' + key]
        thermal = handoff_options(graph)
        if thermal is not None:
            entry['thermal'] = thermal
        if ('harmonic-ZPE' not in method
                and _read_json(
                    graph / 'state.json', 'dispatcher state')['tasks']
                .get('gaussian_vpt2', {}).get('status') == 'complete'):
            entry['vpt2'] = {'run': str(graph),
                             'task_id': 'gaussian_vpt2'}
        handoff['species'][route] = entry
    for route, entry in plan['network'].get('product_complexes', {}).items():
        handoff['species'][route] = dict(
            composite=profiles['complex:'+route]['barrier'][formations[route].method],
            formation=str(formation_paths[route]), geometry=entry['record']['molecule'])
        thermal = handoff_options(graphs['complex:'+route])
        if thermal is not None:
            handoff['species'][route]['thermal'] = thermal
    for reaction in tight:
        name = reaction['transition_state']
        handoff['transition_states'][name] = {
            'composite': profiles['ts:' + name]['barrier'][barrier_label],
            'identity_smiles': plan['network']['transition_states'][name][
                'smiles'],
        }
        thermal = handoff_options(graphs['ts:'+name])
        if thermal is not None:
            handoff['transition_states'][name]['thermal'] = thermal

    handoff_path = base / 'handoff.json'
    handoff_path.write_text(json.dumps(handoff, indent=2, sort_keys=True) + '\n')

    models = _reference_thermochemistry_models(
        reference_entries, sources, graphs)
    model_path = base / 'cbh_thermochemistry_models.json'
    model_path.write_text(json.dumps({
        'schema': 1, 'species': models}, indent=2, sort_keys=True) + '\n')

    result = {
        'schema': 1, 'status': 'complete', 'plan': str(plan_path),
        'handoff_manifest': str(handoff_path),
        'thermochemistry_models': str(model_path),
        'graphs': {key: str(value) for key, value in graphs.items()},
        'formations': {key: str(value)
                       for key, value in formation_paths.items()},
        'selected_barrier_method': barrier_label,
    }
    if selection is not None:
        # Final auditing must describe the selected kinetic network, while
        # the original plan remains the immutable catalog for graph reuse.
        selected_plan = deepcopy(plan)
        selected_plan['network']['reactions'] = [r for r in plan['network']['reactions']
                                                 if r['name'] in selection['selected']]
        selected_plan['network']['transition_states'] = {
            n:r for n,r in plan['network']['transition_states'].items()
            if n in selection['selected']}
        selected_path = base/'selected_network_request.json'
        atomic_json(selected_path, selected_plan)
        result.update(plan=str(selected_path),
                      accepted_plan=_artifact(plan_path, 'accepted L2 catalog'),
                      pathway_selection=deepcopy(selection))
    if (base/'ts_reuse.json').exists():
        result['ts_reuse'] = _artifact(base/'ts_reuse.json', 'TS reuse proof')
    if (base/'pes_reuse_consumed.json').exists():
        result['pes_reuse'] = _artifact(base/'pes_reuse_consumed.json', 'PES ANL reuse proof')
    result_path = base / 'execution.json'
    result['execution_record'] = str(result_path)
    result_path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    return result
