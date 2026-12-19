"""Biological calling interval in full reference coordinates (1-based, inclusive)."""
from functools import lru_cache
import hashlib
import json
from pathlib import Path


def bundled_entry(target, sequence):
    """Use project-specific defaults only for a verified target and sequence."""
    catalog = Path(__file__).resolve().parents[1] / 'assets/references/manifest.json'
    entry = json.loads(catalog.read_text())['references'].get(target.lower(), {})
    if entry.get('sequence_sha256') == hashlib.sha256(sequence.encode()).hexdigest():
        return entry
    return {}


def resolve_interval(value, target, sequence):
    if value is None:
        value = bundled_entry(target, sequence).get('cdna_analysis_interval', 'full')
    if value == 'full':
        return [1, len(sequence)]
    if not (isinstance(value, list) and len(value) == 2 and all(type(x) is int for x in value)
            and 1 <= value[0] <= value[1] <= len(sequence)):
        raise ValueError(f'analysis_interval must be "full" or [first,last] within 1..{len(sequence)}')
    return value


def compact(value):
    return json.dumps(value, separators=(',', ':'))


@lru_cache(maxsize=32768)
def project(encoded_coverage, encoded_variants, first, last):
    """Clip read evidence while retaining the fixed anchors used by the source alignment."""
    left = first - 1
    ranges = [(max(left, a), min(b, last)) for a, b in json.loads(encoded_coverage)
              if max(left, a) < min(b, last)]
    events = []
    excluded_spans = []
    for event in json.loads(encoded_variants):
        pos, ref, alt, kind = event
        stop = pos - 1 + len(ref)
        if first <= pos and stop <= last and not any(a <= pos-1 < b for a, b in excluded_spans):
            events.append(event)
        elif kind == 'DEL' and pos < last and stop > left:
            # The observed anchor is still callable. The excluded deletion cannot
            # supply reference-base evidence over any of its deleted bases.
            excluded_spans.append((pos, stop))
            ranges = [(a, b) for lo, hi in ranges for a, b in
                      ((lo, min(hi, pos)), (max(lo, stop), hi)) if a < b]
    return compact(ranges), compact(events)
