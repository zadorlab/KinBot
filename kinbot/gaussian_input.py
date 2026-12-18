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
