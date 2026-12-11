"""Native harmonic acceptance after parallel geometry-dependent calculations.

Geometry convergence releases independent jobs. Native frequencies gate use
of their results. No additional Hessian is calculated by the optimizer.
"""


def matching_harmonics(spec, identifiers=None):
    """Identify same-level native Hessians, without adding submission edges."""
    result = {}
    if len(spec['molecule']['symbols']) == 1:
        return result
    for task in spec['tasks']:
        if identifiers is not None and task['id'] not in identifiers:
            continue
        options = task.get('optimizer', {})
        profile = task.get('profile', {})
        if (task['kind'] != 'ase_optimize' or options.get('order', 0)
                or options.get('constraints') or profile.get('calculator') != 'molpro'):
            continue
        matches = []
        for native in spec['tasks']:
            parser = native.get('result_parser', {})
            if (native.get('geometry_from') == task['id']
                    and parser.get('kind') == 'molpro_harmonic'
                    and parser.get('stationary_point', 'minimum') == 'minimum'
                    and parser.get('basis', '').lower() == profile['basis'].lower()
                    and parser.get('method', 'CCSD(T)').lower() == profile['method'].lower()):
                matches.append(native['id'])
        if len(matches) != 1:
            raise ValueError(f"{task['id']}: need one same-level native minimum Hessian.")
        result[task['id']] = matches[0]
    return result


def require_validated(graph, spec, *, geometry=None):
    """Gate scientific consumption, never submission of independent jobs."""
    from kinbot.anl.workflow import _verified_task_result
    from kinbot.anl.model import IncompleteRecipeError
    from kinbot.anl import dispatch
    mapping = spec.get('intent', {}).get('native_minimum_validation', {})
    if geometry is not None:
        mapping = {k: v for k, v in mapping.items() if k == geometry}
    if not mapping:
        return
    pairs = matching_harmonics(spec, set(mapping))
    _, _, state = dispatch._load(graph)
    for source, harmonic in mapping.items():
        if pairs.get(source) != harmonic:
            raise ValueError('Native minimum validation does not match the geometry theory.')
        _, _, task, execution, _, parsed = _verified_task_result(graph, harmonic)
        if (execution['geometry_sha256'] != state['tasks'].get(source, {}).get('final_geometry_sha256')
                or parsed.get('stationary_point') != 'minimum'
                or parsed.get('imaginary_wavenumbers_cm_inverse')
                or parsed.get('review_required')):
            raise IncompleteRecipeError(f'{source}: native minimum validation is not accepted.')


