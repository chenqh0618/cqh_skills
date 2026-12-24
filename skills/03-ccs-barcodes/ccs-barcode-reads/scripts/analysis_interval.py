"""Biological calling interval in full reference coordinates (1-based, inclusive)."""
from hmf import bundled_entry


def resolve_interval(value, target, sequence):
    if value is None:
        value = bundled_entry(target, sequence).get('cdna_analysis_interval', 'full')
    if value == 'full':
        return [1, len(sequence)]
    if not (isinstance(value, list) and len(value) == 2 and all(type(x) is int for x in value)
            and 1 <= value[0] <= value[1] <= len(sequence)):
        raise ValueError(f'analysis_interval must be "full" or [first,last] within 1..{len(sequence)}')
    return value
