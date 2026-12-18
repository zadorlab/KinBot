"""Gaussian route keywords shared by the input writer and QC profiles."""
import re


def route_options(value):
    """Split top-level commas, preserving groups such as ReadAtoms(C,H)."""
    if isinstance(value, (list, tuple)):
        return [part for item in value for part in route_options(item)]
    if value is None or value is False or value == '':
        return []
    text = str(value).strip()
    start = depth = 0
    parts = []
    for index, char in enumerate(text + ','):
        depth += (char == '(') - (char == ')')
        if depth < 0:
            break
        if char == ',' and depth == 0:
            part = text[start:index].strip()
            if not part or part.startswith('('):
                if part.startswith('(') and part.endswith(')') and start == 0 and index == len(text):
                    return route_options(part[1:-1])
                break
            parts.append(part)
            start = index + 1
    if start != len(text) + 1:
        raise ValueError(f'Invalid Gaussian option list: {value!r}')
    return parts


def keyword(option):
    name = re.split('[=(]', option, maxsplit=1)[0].strip().lower()
    return 'maxcycle' if name == 'maxcycles' else name


def merge_gaussian_kwargs(base, override):
    """Only compound route values merge. Scalar and Link 0 overrides replace."""
    keys = {key.lower(): key for key in base}
    result = base.copy()
    for name, value in override.items():
        key = keys.setdefault(name.lower(), name.lower())
        if value and name.lower() in {'opt', 'freq', 'irc', 'scf', 'guess', 'integral', 'pop', 'geom'}:
            default = result.get(key)
            entries = [] if str(default).lower() in {key.lower(), 'none'} else route_options(default)
            parts = {keyword(entry): entry for entry in entries + route_options(value)}
            value = ','.join(parts.values())
        result[key] = value
    return result


def fresh_guess(params):
    """Drop only the checkpoint dependency for a new calculation."""
    key = next((k for k in params if k.lower() == 'guess'), 'guess')
    options = [opt for opt in route_options(params.pop(key, None))
               if keyword(opt) != 'read']
    if options:
        params['guess'] = ','.join(options)


def scf_route(params, *, symmetry=False, retry=False):
    """Adjust algorithm controls without relaxing the requested thresholds."""
    flags = {'varacc', 'novaracc', 'varint', 'novarint', 'incfock', 'noincfock', 'maxcycle'}
    algorithm = []
    if symmetry:
        flags.update(('symm', 'nosymm'))
        algorithm.append('Symm')
    if retry:
        flags.update('qc xqc yqc sd ssd dm diis nodiis cdiis ediis fermi nofermi damp '
                     'nodamp maxconventionalcycles maxconventional'.split())
        algorithm.append('CDIIS')
    result = dict(params)
    if symmetry:
        for key in params:
            if key.lower() in {'symm', 'symmetry', 'nosymm', 'nosymmetry'}:
                result.pop(key)
    key = next((k for k in params if k.lower() == 'scf'), 'scf')
    options = route_options(result.pop(key, None))
    cycles = next((int(opt.split('=')[1]) for opt in options if keyword(opt) == 'maxcycle'), 256)
    kept = [opt for opt in options if keyword(opt) not in flags]
    algorithm.extend(['NoVarAcc', 'NoIncFock', f'MaxCycle={max(256, cycles) if retry else cycles}'])
    result['scf'] = ','.join(kept + algorithm)
    return result
