"""Two nested, disjoint partitions of measured bases on one fixed reference.

A read votes once within its UMI cluster. Each such cluster, including the
minor ones, votes once at cell level. Its read depth is used only for QC.
"""
from collections import defaultdict
from dataclasses import dataclass, field
import math

from molecular import DNA, Depth, bits, minimum, passes

DEFAULTS = {
    "marker_bases": "directional",
    "marker_min_count": 1,
    "marker_min_fraction": 0.1,
    "min_raw_fraction": 0.4,
    "min_raw_reads": 3,
    "min_consensus_fraction": 0.3,
    "min_distinct_umis": 3,
    "min_covered_frac": 0.8,
}
ZERO = (0, 0, 0, 0)


def validate(params):
    if params.keys() != DEFAULTS.keys():
        raise ValueError("Incomplete or unknown cluster_vote consensus parameters")
    for name, v in params.items():
        if name == "marker_bases":
            valid = v in ("acgt", "directional")
        elif name in ("marker_min_count", "min_distinct_umis", "min_raw_reads"):
            valid = type(v) is int and v > 0
        else:
            valid = type(v) in (float, int) and 0 < v <= 1 and math.isfinite(v)
            if name == "marker_min_fraction":
                valid = valid and v <= 0.5
        if not valid:
            raise ValueError(f"Invalid consensus.{name}: {v!r}")


def repeated(masks):
    """Sites in two or more masks. All masks use original reference coordinates."""
    seen = overlap = 0
    for m in masks:
        overlap |= seen & m
        seen |= m
    return overlap


def majority_mask(votes, total):
    """Compare 2*votes > total in parallel at every position, using binary planes."""
    win = 0
    for j in range(max(len(votes.planes) + 1, len(total.planes))):
        a = votes.planes[j-1] if 0 < j <= len(votes.planes) else 0
        b = total.planes[j] if j < len(total.planes) else 0
        win = (a & ~b) | (win & ~(a ^ b))
    return win


class Ballots:
    """Four observed alleles. Unmeasured bases never vote, including deletions."""
    __slots__ = ("n", "depths", "total")

    def __init__(self):
        self.n = 0
        self.depths = [Depth() for _ in DNA]
        self.total = Depth()

    def add(self, bases):
        self.n += 1
        self.total.add(sum(bases))
        for d, m in zip(self.depths, bases):
            d.add(m)

    def calls(self):
        if self.n == 1:
            return tuple(d.any for d in self.depths)
        return tuple(majority_mask(d, self.total) for d in self.depths)

    def markers(self, ref, params):
        if self.n < 2:
            return 0
        required = 1 if self.n == 2 else max(params["marker_min_count"],
                                            minimum(self.n, params["marker_min_fraction"]))
        masks = tuple(d.at_least(required) for d in self.depths)
        if params["marker_bases"] == "directional":
            a, c, g, t = masks
            return (a & g & ref.masks[2]) | (c & t & ref.masks[1])
        return repeated(masks)


def signature(bases, markers, ref, params):
    """N is a separate state, never a wildcard. The final bit distinguishes no data."""
    if not any(bases):
        return (*ZERO, 1)
    if not markers:
        return (*ZERO, 0)
    a, c, g, t = (m & markers for m in bases)
    if params["marker_bases"] == "directional":
        c_ref, g_ref = ref.masks[1], ref.masks[2]
        a, c, g, t = a & g_ref, c & c_ref, g & g_ref, t & c_ref
    return a, c, g, t, 0


def marker_string(pattern, markers):
    return "".join(next((a for a, mask in zip(DNA, pattern) if (mask >> i) & 1), "N")
                   for i in bits(markers))


@dataclass(slots=True)
class UmiCluster:
    umi: str
    index: int
    markers: int
    pattern: tuple
    witness: str
    raw: int = 0
    grade1: int = 0
    trusted: int = 0
    bases: tuple = ZERO
    cell_cluster: int = 0


def cluster_umi(umi, reads, ref, params, emit=None):
    """Return every cluster. Large read groups may be an indexed, replayable stream."""
    total = Ballots()
    for r in reads:
        total.add(r.bases)
    if not total.n:
        raise ValueError(f"Empty read group: {umi}")
    markers = total.markers(ref, params)
    clusters = {}
    for r in reads:
        key = signature(r.bases, markers, ref, params)
        if key not in clusters:
            clusters[key] = (UmiCluster(umi, len(clusters) + 1, markers, key, r.key), Ballots())
        cluster, votes = clusters[key]
        cluster.raw += 1
        cluster.grade1 += r.grade == 1
        cluster.trusted += r.trusted
        votes.add(r.bases)
        if emit is not None:
            emit(r, cluster.index)
    if sum(c.raw for c, _ in clusters.values()) != total.n:
        raise ValueError("Read group must be replayable and conserved")
    result = []
    for c, votes in clusters.values():
        c.bases = votes.calls()
        result.append(c)
    return result


@dataclass(slots=True)
class CellCluster:
    pattern: tuple
    members: list = field(default_factory=list)
    votes: Ballots = field(default_factory=Ballots)
    raw: int = 0
    grade1: int = 0
    trusted: int = 0
    bases: tuple = ZERO

    @property
    def size(self):
        return len(self.members)

    @property
    def distinct(self):
        return len({c.umi for c in self.members})

    def add(self, c):
        self.members.append(c)
        self.votes.add(c.bases)
        self.raw += c.raw
        self.grade1 += c.grade1
        self.trusted += c.trusted

    def independent(self):
        """One support count per original UMI/base. Conflicting UMI positions abstain.

        This diagnostic has no effect on the one-vote-per-cluster consensus.
        """
        per_umi = defaultdict(lambda: [0, 0, 0, 0])
        for c in self.members:
            row = per_umi[c.umi]
            for j, mask in enumerate(c.bases):
                row[j] |= mask
        valid = Ballots()
        for row in per_umi.values():
            mixed = repeated(row)
            valid.add(tuple(x & ~mixed for x in row))
        return valid


@dataclass(slots=True)
class CellCall:
    clusters: list
    markers: int
    n_raw: int
    n_consensuses: int
    status: str
    independent: Ballots | None
    supported: tuple
    supported_pass: bool

    @property
    def top(self):
        return self.clusters[0] if self.clusters else None

    @property
    def tie(self):
        return len(self.clusters) > 1 and self.clusters[1].size == self.top.size

    @property
    def resolved(self):
        return sum(self.top.bases).bit_count() if self.top and not self.tie else 0


def decide(top, runner_size, n_raw, n_consensuses, params):
    if top is None:
        return "no_matched_reads"
    if top.size == runner_size:
        return "tied_largest"
    if not any(top.bases):
        return "no_call"
    if top.raw < params["min_raw_reads"]:
        return "low_raw_reads"
    raw_pass = passes(top.raw, n_raw, params["min_raw_fraction"])
    consensus_pass = passes(top.size, n_consensuses, params["min_consensus_fraction"])
    if raw_pass and consensus_pass:
        return "pass"
    if raw_pass:
        return "low_consensus_fraction"
    if consensus_pass:
        return "low_raw_fraction"
    return "low_both_fractions"


def cluster_cell(entries, ref, params):
    """Rank by number of UMI-cluster consensuses only. Never break a tie by PCR."""
    total = Ballots()
    for c in entries:
        total.add(c.bases)
    markers = total.markers(ref, params)
    groups = {}
    for c in entries:
        key = signature(c.bases, markers, ref, params)
        if key not in groups:
            groups[key] = CellCluster(key)
        groups[key].add(c)
    ordered = sorted(groups.values(), key=lambda g: (-g.size, g.pattern))
    for rank, g in enumerate(ordered, 1):
        g.bases = g.votes.calls()
        for c in g.members:
            c.cell_cluster = rank
    n_raw = sum(c.raw for c in entries)
    top = ordered[0] if ordered else None
    runner = ordered[1].size if len(ordered) > 1 else 0
    status = decide(top, runner, n_raw, total.n, params)
    independent, supported, strong = None, ZERO, False
    if top and top.size > runner:
        independent = top.independent()
        supported = tuple(m & d.at_least(params["min_distinct_umis"])
                          for m, d in zip(top.bases, independent.depths))
        strong = status == "pass" and passes(sum(supported).bit_count(), ref.length,
                                              params["min_covered_frac"])
    return CellCall(ordered, markers, n_raw, total.n, status, independent, supported, strong)
