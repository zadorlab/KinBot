"""Load the coherent record selected by a completed optimization."""
import hashlib
import logging
import numpy as np

from kinbot import constants


def single_point_energy(lines, code, key):
    """Read the last matching L3 energy in hartree, or None while it is incomplete."""
    marker = 'SETTING ' + key if code == 'molpro' else key
    for line in reversed(lines):
        if marker not in line:
            continue
        fields = line.split()
        try:
            if code == 'molpro':
                value = fields[3]
            elif code == 'orca':
                value = fields[-1]
            else:
                value = fields[fields.index(key) + 2]
            energy = float(value.replace('D', 'E'))
        except (IndexError, ValueError):
            # A partial last line must not expose an earlier calculation's energy.
            return None
        return energy if np.isfinite(energy) else None
    return None


def array_fingerprint(values):
    return hashlib.sha256(np.asarray(values, dtype='<f8').tobytes()).hexdigest()


def geometry_reference(species, geometry=None):
    """Freeze the input and known source, without reading a calculation file."""
    coordinates = np.asarray(species.geom if geometry is None else geometry, dtype=float)
    return {
        'source_job': getattr(species, 'source_job', None),
        'source_row_id': getattr(species, 'source_row_id', None),
        'atoms': list(map(str, species.atom)),
        'geometry_angstrom': coordinates.tolist(),
        'geometry_sha256': array_fingerprint(coordinates),
    }


def calculation_details(row):
    """Read method details saved with this result, not the current input settings."""
    parameters = getattr(row, 'calculator_parameters', {}) or {}
    backend = row.data.get('backend') or getattr(row, 'calculator', None)
    return {
        'backend': {'gaussian': 'gauss', 'fairchemcalculator': 'fc'}.get(backend, backend),
        'method': row.data.get('method') or parameters.get('method'),
        'basis': row.data.get('basis') or parameters.get('basis'),
    }


def load_calculation_record(species, qc, job):
    """Load geometry and molecular properties from one calculation record."""
    from kinbot.conformer_records import ConformerDataError, finite_energy
    rows = list(qc.db.select(name=job))
    if not rows:
        raise ConformerDataError(f'No database record found for selected job {job}.')
    row = rows[-1]
    data = row.data
    missing = [key for key in ('energy', 'zpe', 'frequencies')
               if data.get(key) is None]
    if missing:
        raise ConformerDataError(
            f'Selected job {job} is missing properties: {missing}.')
    from kinbot.stereo_identity import configured_geometry_allowed
    if not configured_geometry_allowed(species, row.positions):
        from kinbot.stereo_routing import StereoRoutingError
        raise StereoRoutingError(f'Selected job {job} has a different configured stereoisomer.')
    energy = finite_energy(data['energy'], job)
    zpe = finite_energy(data['zpe'], job, 'zpe')
    species.geom = np.asarray(row.positions, dtype=float)
    species.energy = energy * constants.EVtoHARTREE
    species.zpe = zpe
    species.freq = [float(value) for value in data['frequencies']]
    species.kinbot_freqs = list(species.freq)
    species.reduced_freqs = list(species.freq)
    hessian = data.get('hess')
    # Native Hessians can require formchk or a frequency calculation. Defer
    # that work until projection actually needs it; raw thermochemistry does not.
    if hessian is None:
        hessian = []
    species.hess = np.asarray(hessian).tolist() if len(hessian) else []
    species.hessian_source_job = row.name if len(hessian) else None
    species.source_job = row.name
    species.source_row_id = row.id
    species.optical_hessian_reference = None
    mc = getattr(species, 'conformer_representation', None) == 'MC-RRHO'
    if mc or len(hessian):
        from kinbot.conformer_records import hessian_record
        optical_hessian = hessian_record(qc, row.name, species.geom, species.atom,
                                        row=None if mc else row)
        species.optical_hessian_reference = optical_hessian.get('hessian_reference')
        # read_qc_hess also understands existing native-backend Hessian files.
        if optical_hessian.get('hessian') is not None:
            species.hess = np.asarray(optical_hessian['hessian']).tolist()
    parameters = getattr(qc, 'par', {})
    species.calculation_provenance = {
        'source_job': row.name, 'source_row_id': row.id,
        'record_status': data.get('status'),
        **(calculation_details(row) if parameters.get('bimol') or parameters.get('rotor_scan')
           else {key: data.get(key) for key in ('backend', 'method', 'basis')}),
        'description': 'selected database row; absent electronic-structure details are unknown',
    }
    if parameters.get('rotor_scan'):
        backend = qc.for_job(row.name) if hasattr(qc, 'for_job') else qc
        level = getattr(backend, 'theory_level', None)
        if level in ('l0', 'l1', 'l2'):
            profile = getattr(backend, 'theory_profile', None) or getattr(qc, 'profiles', {}).get(level)
            if profile is not None:
                from kinbot.profiled_qc import _profile_payload
                species.calculation_provenance.update(level=level,
                    theory_profile=_profile_payload(profile, parameters))
    if row.name != job:
        species.requested_source_job = job
    else:
        species.__dict__.pop('requested_source_job', None)
    return job


def selected_calculation_job(optimization):
    """Return the one job selected by an Optimize instance."""
    if getattr(optimization, 'selected_job', None):
        return optimization.selected_job
    if optimization.par['high_level'] and optimization.shigh == 1:
        return optimization.log_name(1)
    conformers = getattr(optimization.species, 'confs', None)
    selected = getattr(conformers, 'selected_job', None)
    if optimization.par['conformer_search'] and selected:
        return selected
    return optimization.log_name(0)


def publish_optimization_result(optimization):
    """Publish the complete accepted calculation under its conventional name.

    Keep the original calculation as evidence. PES and current restart readers
    continue to use the latest result under the usual well/high/low job name.
    """
    logger = logging.getLogger('KinBot')
    point = optimization.species
    job = getattr(point, 'source_job', None)
    if (not job or optimization.shigh != 1 or optimization.shir != 1
            or getattr(optimization, 'defer_hir', False)):
        logger.debug('Not publishing %s: optimization is not final or has no selected source.',
                     optimization.name)
        return
    sources = list(optimization.qc.db.select(name=job))
    if not sources:
        logger.warning('Cannot publish accepted result for %s: source %s is missing.',
                       optimization.name, job)
        return
    source = sources[-1]
    # Do not substitute a later observation for the result accepted by Optimize.
    if (source.data.get('status') != 'normal'
            or source.data.get('energy') is None
            or not np.isfinite(point.energy) or not np.isfinite(point.zpe)
            or point.energy != source.data['energy'] * constants.EVtoHARTREE
            or point.zpe != source.data.get('zpe')
            or not np.array_equal(point.geom, source.positions)
            or not np.array_equal(point.freq, source.data.get('frequencies'))):
        logger.warning('Cannot publish accepted result for %s: latest source %s '
                       'does not match the accepted calculation.', optimization.name, job)
        return
    if optimization.par['high_level']:
        target = optimization.log_name(1)
    elif optimization.par['conformer_search'] and not optimization.just_high:
        target = f'conf/{optimization.name}_low'
    else:
        target = optimization.log_name(0)
    optimization.qc.publish_result(source, target)
