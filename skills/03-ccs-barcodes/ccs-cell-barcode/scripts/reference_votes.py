"""A sample background is estimated per measured coordinate, never per PCR copy."""
from collections import Counter, defaultdict
from typing import NamedTuple

from molecular import DNA, Depth, passes, ratio

ALGORITHM = "acgt_one_vote_per_umi_v2"
DEFAULTS = {"min_valid_umis": 100, "min_valid_fraction": 0.5, "alt_frequency": 0.9,
            "min_trusted_umis": 3, "min_support_cells": 3}


def reference_config(*sections):
    params = DEFAULTS.copy()
    for section in sections:
        if not isinstance(section, dict) or set(section) - DEFAULTS.keys():
            raise ValueError("Invalid or unknown sample_reference_config settings")
        params.update(section)
        for name in ("min_valid_umis", "min_trusted_umis", "min_support_cells"):
            if type(params[name]) is not int or params[name] < 1:
                raise ValueError(f"{name} must be a positive integer")
        for name in ("min_valid_fraction", "alt_frequency"):
            value = params[name]
            if type(value) not in (int, float) or not 0 <= value <= 1:
                raise ValueError(f"{name} must be a fraction in [0,1]")
    return params


class Vote(NamedTuple):
    covered: int
    mixed: int
    discordant: int
    calls: list
    trusted: list
    replicated: list
    cells: list


COUNTS = ["covered_umis", "mixed_umis", "discordant_umis"]
GROUPS = ["umi", "trusted", "replicated", "trusted_cells"]
VOTE_FIELDS = [*COUNTS, *[g + "_" + base for g in GROUPS for base in DNA],
               "valid_umis", "valid_fraction", "leading_base", "leading_fraction",
               "trusted_umis", "trusted_leading_fraction", "directional_alt_fraction",
               "change_class", "decision_reason"]


class VoteCensus:
    """One physical observation per (sample, cell, UMI, coordinate)."""

    def __init__(self):
        self.depths = defaultdict(lambda: [Depth() for _ in range(len(COUNTS) + 4 * len(GROUPS))])
        self.umis = Counter()
        self.reads = Counter()

    def observe(self, sample, umis):
        if not umis:
            return
        d = self.depths[sample]
        cells = [0] * 4
        for u in umis:
            self.umis[sample] += 1
            self.reads[sample] += u.tally.n
            m = u.molecule
            d[0].add(u.covered)
            d[1].add(m.mixed)
            d[2].add(m.discordant)
            for j, mask in enumerate(m.calls):
                d[3+j].add(mask)
                if not m.near:
                    core = mask & m.core
                    cells[j] |= core
                    d[7+j].add(core)
                    d[11+j].add(mask & m.twice)
        for j, mask in enumerate(cells):
            d[15+j].add(mask)

    def snapshot(self, length):
        return {"umis": dict(self.umis), "reads": dict(self.reads),
                "counts": {s: [[d.at(i) for d in depths] for i in range(length)]
                           for s, depths in self.depths.items()}}


def choose(ref, counts, params, in_interval=True):
    if len(counts) != 19 or any(type(n) is not int or n < 0 for n in counts):
        raise ValueError("Invalid molecular vote counts")
    v = Vote(*counts[:3], *(counts[j:j+4] for j in range(3, 19, 4)))
    valid, trusted = sum(v.calls), sum(v.trusted)
    if (not v.discordant <= v.mixed <= v.covered or valid + v.discordant > v.covered
            or any(not (s <= t <= n and r <= t) for n, t, r, s in
                   zip(v.calls, v.trusted, v.replicated, v.cells))):
        raise ValueError("Inconsistent A/C/G/T depths")
    j = max(range(4), key=v.calls.__getitem__)
    winner = DNA[j] if valid and v.calls.count(v.calls[j]) == 1 else ""
    directional = {"C": "T", "G": "A"}.get(ref)
    a, b = ratio(params["alt_frequency"])
    new = ref
    if not in_interval:
        reason = "outside_interval"
    elif ref not in DNA:
        reason = "unknown_reference"
    elif not v.covered:
        reason = "no_coverage"
    elif valid < params["min_valid_umis"]:
        reason = "low_valid_umis"
    elif not passes(valid, v.covered, params["min_valid_fraction"]):
        reason = "low_valid_fraction"
    elif not winner:
        reason = "tie"
    elif winner == ref:
        reason = "reference_leads"
    elif v.calls[j] * b <= valid * a:
        reason = "low_alt_frequency"
    elif v.trusted[j] < params["min_trusted_umis"]:
        reason = "low_trusted_umis"
    elif v.trusted[j] * b <= trusted * a or max(v.trusted) != v.trusted[j] or v.trusted.count(v.trusted[j]) > 1:
        reason = "trusted_disagreement"
    elif v.cells[j] < params["min_support_cells"]:
        reason = "low_support_cells"
    else:
        new, reason = winner, "changed"
    change = ("none" if new == ref else
              "directional" if new == directional else "other_background")
    return new, [*counts, valid, valid / v.covered if v.covered else None, winner,
                 v.calls[j] / valid if winner else None, trusted,
                 v.trusted[j] / trusted if winner and trusted else None,
                 v.calls[DNA.index(directional)] / valid if valid and directional else None,
                 change, reason]
