"""Assign pooled CCS reads before considering any cell barcode or UMI."""
import re
from typing import NamedTuple

from hmf import bundled_entry
from barcode_core import reverse_complement


DEFAULTS = {"primer": None, "min_suffix_length": 4, "tag_length": 11}


def resolve_assignment(cfg, reference, tags):
    """Validate pooled inputs and record the primer used for suffix assignment."""
    settings = cfg["sample_assignment"]
    length = settings["tag_length"]
    if type(length) is not int or length < 5:
        raise ValueError("sample_assignment.tag_length must be an integer >= 5")
    minimum = settings["min_suffix_length"]
    if type(minimum) is not int or not 4 <= minimum < length:
        raise ValueError("sample_assignment.min_suffix_length must be an integer >= 4 and shorter than tag_length")
    primer = settings["primer"]
    if primer is not None:
        if not isinstance(primer, str) or not re.fullmatch("[ACGTacgt]+", primer):
            raise ValueError("sample_assignment.primer must be a nonempty ACGT sequence")
        primer = primer.upper()
    if all(item["sample"] is not None for item in cfg["inputs"]):
        settings["primer"] = primer or bundled_entry(cfg["reference"]["target"], reference).get("sample_primer")
        return
    if not tags or any(len(tag) != length or set(tag) - set("ACGT") for tag in tags.values()):
        raise ValueError(f"Pooled input requires {length} bp ACGT sample tags")
    if primer is None:
        entry = bundled_entry(cfg["reference"]["target"], reference)
        primer = entry.get("sample_primer")
        if not primer:
            raise ValueError("Provide sample_assignment.primer for a pooled input with an unrecognized reference")
        start, end = entry["sample_primer_interval"]
        if reference.count(primer) != 1 or reference[start-1:end] != primer:
            raise ValueError("Bundled sample primer does not match the expected HMF reference boundary")
    if cfg["filters"]["sample_search_bases"] < max(length, len(primer) + minimum):
        raise ValueError("sample_search_bases must fit a complete tag and a primer with the shortest suffix")
    settings["primer"] = primer


class SampleCall(NamedTuple):
    sample: str | None
    method: str
    reason: str = "assigned"
    tag: str = ""
    tag_start: int | None = None
    primer_start: int | None = None


def _index(index, word, sample, method):
    """Keep a tied sequence ambiguous, independent of FASTA order."""
    call = (sample, method)
    if index.setdefault(word, call) != call:
        index[word] = (None, "ambiguous_sample")


class SampleMatcher:
    """Compiled once per library. Sequences are in the HMF reference orientation."""

    def __init__(self, cfg, tags):
        self.primer = cfg["sample_assignment"]["primer"]
        self.length = cfg["sample_assignment"]["tag_length"]
        self.minimum = cfg["sample_assignment"]["min_suffix_length"]
        self.window = cfg["filters"]["sample_search_bases"]
        if self.primer is None:
            return
        self.full = {}
        self.suffix = {}
        for sample, tag in tags.items():
            _index(self.full, tag, sample, "exact")
            _index(self.full, reverse_complement(tag), None, "reverse_sample_tag")
            for length in range(self.minimum, self.length):
                _index(self.suffix, tag[-length:], sample, "primer_suffix")
        self.search = re.compile("|".join(self.full)).search

    def assign(self, seq, declared=None):
        if declared is not None:
            return SampleCall(declared, "provided")
        if self.primer is None:
            raise ValueError("Pooled read requires a sample primer")

        # A complete tag always takes precedence, including a blocking reverse/tied hit.
        word = seq[:self.length]
        start = 0
        call = self.full.get(word)
        if call is None:
            hit = self.search(seq, 1, self.window)
            if hit is not None:
                word, start = hit[0], hit.start()
                call = self.full[word]
        if call is not None:
            sample, method = call
            if sample is None:
                return SampleCall(None, "unassigned", method, word, start)
            return SampleCall(sample, method, "assigned", word, start)

        # Bound the first occurrence by the head window and check uniqueness on
        # the *entire* read, including overlapping occurrences and the distal end.
        k = seq.find(self.primer, 0, self.window)
        if k < 0:
            return SampleCall(None, "unassigned", "no_front_primer")
        if seq.find(self.primer, k + 1) >= 0:
            return SampleCall(None, "unassigned", "multiple_sample_primers", primer_start=k)
        if k < self.minimum:
            return SampleCall(None, "unassigned", "sample_suffix_too_short", primer_start=k)
        if k >= self.length:
            return SampleCall(None, "unassigned", "sample_tag_not_truncated", primer_start=k)
        # Test all observed bases exactly once. Never retry with a shorter suffix.
        word = seq[:k]
        sample, method = self.suffix.get(word, (None, "sample_suffix_mismatch"))
        if sample is None:
            return SampleCall(None, "unassigned", method, word, 0, k)
        return SampleCall(sample, method, "assigned", word, 0, k)
