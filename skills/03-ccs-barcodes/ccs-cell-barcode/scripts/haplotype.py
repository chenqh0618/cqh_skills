"""Fixed-coordinate HMF haplotypes. Bits are zero-based reference positions.

Only directly measured C/T and G/A states can distinguish templates. Keep
RNA observations, candidate DNA states and strict calls separate.
"""
from collections import Counter
from dataclasses import dataclass, field
from functools import lru_cache
import json
import math
from molecular import (DNA, CellBases, Depth, Molecule, allele_masks, bits,
                       checked_quality, passes, ratio, secondary_minimum, span)


DEFAULTS = {
    "min_covered_frac": 0.80,
    "min_complete_frac": 0.80,
    "dominant_frac": 2 / 3,
    "dominant_ratio": 4,
    "secondary_reads": 2,
    "secondary_frac": 0.10,
    "min_cell_umis": 3,
    "min_base_frac": 0.70,
    "rescued_weight": 0.75,
    "molecule_error": 0.01,
    "rna_rate": 0.05,
    "rna_high_rate": 0.50,
    "min_likelihood_ratio": 10,
}


def validate(params):
    if set(params) != set(DEFAULTS):
        raise ValueError("Use the current haplotype consensus configuration")
    for name, value in params.items():
        if type(value) not in (float, int) or (type(value) is float and not math.isfinite(value)):
            raise ValueError(f"Invalid consensus parameter {name}")
        if name in ("min_cell_umis", "secondary_reads"):
            valid = type(value) is int and value >= 2
        elif name in ("dominant_ratio", "min_likelihood_ratio"):
            valid = value > 1
        elif name in ("dominant_frac", "min_base_frac"):
            valid = 0.5 < value <= 1
        elif name == "molecule_error":
            valid = 0 < value < 0.5
        elif name in ("rna_rate", "rna_high_rate"):
            valid = 0 <= value < 1
        else:
            valid = 0 < value <= 1
        if not valid:
            raise ValueError(f"Invalid consensus parameter {name}: {value}")
    if params["rna_high_rate"] < params["rna_rate"]:
        raise ValueError("rna_high_rate must be >= rna_rate")


def ranges(mask):
    while mask:
        start = (mask & -mask).bit_length() - 1
        tail = mask >> start
        end = start + ((tail ^ (tail + 1)).bit_length() - 1)
        yield start, end
        mask ^= span(start, end)


@lru_cache(maxsize=32768)
def coverage_mask(encoded):
    result = 0
    for lo, hi in json.loads(encoded):
        if lo < 0 or lo >= hi:
            raise ValueError("Invalid coverage interval")
        result |= span(lo, hi)
    return result


class Reference:
    def __init__(self, original, sequence, interval, min_bq=20):
        if (len(original) != len(sequence) or not 1 <= interval[0] <= interval[1] <= len(sequence)
                or type(min_bq) is not int or not 1 <= min_bq <= 93):
            raise ValueError("Invalid reference length, interval or quality threshold")
        self.original, self.seq, self.min_bq = original, sequence, min_bq
        self.changed = sum(1 << i for i, (a, b) in enumerate(zip(original, sequence)) if a != b)
        self.masks = [sum(1 << i for i, b in enumerate(sequence) if b == a) for a in DNA]
        self.known = sum(self.masks)
        axis = {"A": (0,), "C": (1, 3), "G": (2, 0), "T": (3,), "N": ()}
        self.axis = [axis[a] for a in sequence]
        self.start, self.stop = interval[0] - 1, interval[1]
        self.length = self.stop - self.start
        self.region = span(self.start, self.stop)
        self.common_a = self.g = self.targets = 0
        for i in range(self.start, self.stop):
            if sequence[i] == original[i] == "A":
                self.common_a |= 1 << i
            if sequence[i] == "G":
                self.g |= 1 << i
            if sequence[i] in "CG":
                self.targets |= 1 << i

    def observed(self, masks):
        seq = bytearray(self.render(sum(masks), 0), "ascii")
        for j, mask in enumerate(masks):
            for i in bits(mask & ~self.masks[j]):
                seq[i] = ord(DNA[j])
        return seq.decode()

    def render(self, direct, alt):
        if alt & ~direct or alt & ~self.targets or direct & ~self.region:
            raise ValueError("Call outside direct target evidence")
        if not direct:
            return "N" * len(self.seq)
        seq = bytearray(b"N" * len(self.seq))
        for lo, hi in ranges(direct):
            seq[lo:hi] = self.seq[lo:hi].encode()
        for i in bits(alt):
            seq[i] = ord("A" if self.seq[i] == "G" else "T")
        return seq.decode()


@dataclass(slots=True)
class Read:
    key: str
    grade: int
    covered: int
    direct: int
    alt: int
    ag: int
    indel: int
    quality: bytes
    coverage_text: str
    variant_text: str

    bases: tuple
    q: bytes
    tag_length: int | None = None

    @property
    def trusted(self):
        return self.grade == 1 and self.tag_length in (0, 11)

    @classmethod
    def decode(cls, ref, key, grade, coverage, variants, events, quality, tag_length=None):
        covered = coverage_mask(coverage)
        if (type(grade) is not int or grade not in (1, 2) or covered & ~(ref.region & ref.known)
                or tag_length is not None and (type(tag_length) is not int or
                                              tag_length != 0 and not 4 <= tag_length <= 11)):
            raise ValueError(f"Invalid grade, tag or interval: {key}")
        direct, alt, ag, indel = covered, 0, 0, 0
        snvs = anchors = deleted = deletion_ends = 0
        substitutions = []
        for pos, a, b, kind in events:
            if (type(pos) is not int or not 1 <= pos <= len(ref.seq) or not a or not b
                    or not isinstance(a, str) or not isinstance(b, str) or set(b) - set(DNA)):
                raise ValueError(f"Invalid variant: {key}")
            i = pos - 1
            bit = 1 << i
            if not covered & bit or ref.seq[i:i + len(a)] != a:
                raise ValueError(f"Invalid variant anchor or REF: {key} at {pos}")
            anchors |= bit
            if kind == "SNV":
                if len(a) != 1 or len(b) != 1 or a == b or snvs & bit:
                    raise ValueError(f"Invalid or duplicate SNV: {key} at {pos}")
                snvs |= bit
                substitutions.append((i, a, b))
                if (a, b) in (("C", "T"), ("G", "A")):
                    alt |= bit
                else:
                    if a == "A" and b == "G":
                        ag |= bit
                    direct &= ~bit
            elif kind in ("INS", "DEL"):
                end = i + len(a)
                indel |= span(max(0, i - 10), end + 10)
                if kind == "DEL":
                    removed = span(pos, end)
                    if (len(b) != 1 or not a.startswith(b) or not removed or
                            removed & (~covered | deleted)):
                        raise ValueError(f"Invalid deletion: {key} at {pos}")
                    deleted |= removed
                    deletion_ends |= 1 << (end - 1)
                elif len(a) != 1 or not b.startswith(a) or len(b) < 2:
                    raise ValueError(f"Invalid insertion: {key} at {pos}")
            else:
                raise ValueError(f"Unknown variant type: {kind}")
        # In D-I CIGAR runs an insertion may use the final deleted coordinate
        # as its left anchor. This is notation, never an A/C/G/T observation.
        if snvs & deleted or anchors & deleted & ~deletion_ends:
            raise ValueError(f"Variant inside a deletion: {key}")
        measured = covered & ~deleted
        q = checked_quality(ref, key, quality, measured)
        bases = allele_masks(ref, substitutions, measured)
        return cls(key, grade, covered, direct & ~deleted, alt, ag, indel, quality,
                   coverage, variants, bases, q, tag_length)


class Tally:
    def __init__(self):
        self.n = self.covered = self.refs = 0
        self.direct, self.alt = Depth(), Depth()

    def add(self, obj, exclude=0):
        self.n += 1
        self.covered |= obj.covered
        self.refs |= obj.direct & ~obj.alt & ~exclude
        self.direct.add(obj.direct & ~exclude)
        self.alt.add(obj.alt & ~exclude)

    def discard(self, mask):
        if mask:
            self.refs &= ~mask
            for d in (self.direct, self.alt):
                d.any &= ~mask
                d.planes = [v & ~mask for v in d.planes]

    def markers(self, minimum):
        # Compare the whole recurrent haplotype, not percent identity or a
        # chain of pairwise neighbours. Unopposed ALT also requires a witness.
        return self.alt.at_least(minimum) | (self.alt.any & ~self.refs)


@dataclass(slots=True)
class Cluster:
    pattern: int
    tally: Tally = field(default_factory=Tally)
    exact: int = 0
    direct: int = 0
    alt: int = 0
    score: float = 0.0
    witness: str = ""
    weights: dict = field(default_factory=dict)

    @property
    def n(self):
        return self.tally.n


@dataclass(slots=True)
class Call:
    key: str
    tally: Tally
    markers: int
    clusters: list
    status: str
    direct: int
    alt: int
    conflict: bool = False
    exact: int = 0
    best: Cluster | None = None
    rna: int = 0
    gap: float | None = None
    rna_resolved: bool = False
    # Membership of this UMI at cell level, set only after read rechecking.
    cell_pattern: int | None = None
    high: int = 0
    known: int = 0
    read_witness: str = ""
    trusted_witness: str = ""
    trusted_joint_reads: int = 0
    molecule: Molecule | None = None
    excluded: int = 0

    @property
    def covered(self):
        return self.tally.covered

    @property
    def complete(self):
        return sum(c.n for c in self.clusters)

    @property
    def runner(self):
        return max((c.n for c in self.clusters if c is not self.best), default=0)

    @property
    def eligible(self):
        return self.status in ("singleton", "dominant")


def unanimous(tally, minimum):
    direct = tally.direct.at_least(minimum) & ~(tally.refs & tally.alt.any)
    # A partial report is not a license to join 11? with ?11 as 111.
    # Keep common edits only when the entire group shares direct coverage.
    common = tally.direct.at_least(tally.n) if tally.n else 0
    direct &= ~(tally.alt.any & ~common)
    return direct, direct & tally.alt.any


def dominant(n, best, runner, p):
    return passes(best, n, p["dominant_frac"]) and passes(best, runner, p["dominant_ratio"])


class QualitySum:
    """Add capped Phred support. Dense groups use separate 64-bit lanes.

    A packed integer addition handles thousands of coordinates at once.
    Individual lanes cannot carry for any feasible number of CCS reads.
    """
    cap = bytes(max(0, min(40, i - 1)) for i in range(256))

    def __init__(self, sites):
        self.sites = sites
        self.total = [Counter(), Counter()]
        self.alt = [Counter(), Counter()]
        self.packed = [0, 0]
        self.dense = sites.bit_count() >= 32

    def add(self, read, size):
        if not self.sites:
            return
        q = read.q
        if len(q) != size:
            raise ValueError(f"Invalid reference quality length: {read.key}")
        g = read.grade - 1
        if self.dense:
            buf = bytearray(8 * len(q))
            buf[::8] = q.translate(self.cap)
            for i in bits((read.covered & ~read.direct) & self.sites):
                buf[8 * i] = 0
            self.packed[g] += int.from_bytes(buf, "little")
        else:
            for i in bits(self.sites & read.direct):
                self.total[g][i] += self.cap[q[i]]
        for i in bits(self.sites & read.alt):
            self.alt[g][i] += self.cap[q[i]]

    def scaled(self, i, rescue):
        if self.dense:
            q1, q2 = ((x >> (8 * 8 * i)) & ((1 << 64) - 1) for x in self.packed)
        else:
            q1, q2 = self.total[0][i], self.total[1][i]
        a, b = ratio(rescue)
        return b * self.alt[0][i] + a * self.alt[1][i], b * q1 + a * q2, b

    def get(self, i, rescue):
        a, total, scale = self.scaled(i, rescue)
        return a / scale, total / scale


def read_pattern(read, markers, exclude=0):
    if read.direct & ~exclude and read.direct & markers == markers:
        return read.alt & markers
    return None


def call_umi(key, reads, ref, p, emit=None, *, exclude=0, molecule=None):
    """Replayable group. Incomplete markers abstain from full-cluster counts."""
    root = Tally()
    exact = 0
    evidence = molecule or Molecule()
    for r in reads:
        root.add(r)
        if molecule is None:
            evidence.add(r)
        exact += r.grade == 1
    if molecule is None:
        evidence.finish(reads, ref, p)
    exclude |= evidence.blocked
    root.discard(exclude)
    k = secondary_minimum(root.n, p)
    markers = root.markers(k) if root.n > 2 else root.alt.any
    groups, sums = {}, {}
    # Only non-unanimous sites need sums. All other usable columns have a
    # single allele and therefore a quality fraction of one.
    variable = root.alt.any & root.refs
    for r in reads:
        h = read_pattern(r, markers, exclude)
        if emit:
            emit(r, h)
        if h is None:
            continue
        if h not in groups:
            groups[h] = Cluster(h)
            sums[h] = QualitySum(variable)
        c = groups[h]
        c.tally.add(r, exclude)
        c.exact += r.grade == 1
        sums[h].add(r, len(ref.seq))
        if not c.witness:
            c.witness = r.key

    clusters = sorted(groups.values(), key=lambda c: (-c.n, c.pattern))
    verify = set()
    for c in clusters:
        c.direct = c.tally.direct.any
        c.alt = c.tally.alt.any
        for i in bits(variable & c.direct):
            bit = 1 << i
            a, total, scale = sums[c.pattern].scaled(i, p["rescued_weight"])
            c.weights[i] = (a / scale, total / scale)
            if not total or not passes(max(a, total - a), total, p["min_base_frac"]):
                c.direct &= ~bit
                c.alt &= ~bit
            elif total - a > a:
                c.alt &= ~bit
        if c.alt & ~markers:
            verify.add(c.pattern)
            c.witness = ""
    # Weak-site calls outside the clustering panel must also co-occur on
    # one real read. Never synthesize a haplotype by stitching columns.
    if verify:
        for r in reads:
            h = read_pattern(r, markers, exclude)
            if h in verify and r.alt & groups[h].alt == groups[h].alt:
                groups[h].witness = r.key
                verify.remove(h)
                if not verify:
                    break
        for h in verify:
            c = groups[h]
            c.direct &= ~(c.alt & ~markers)
            c.alt &= markers

    best = clusters[0] if clusters else None
    runner = clusters[1].n if len(clusters) > 1 else 0
    if not root.direct.any:
        status = "no_coverage"
    elif not best or not passes(sum(c.n for c in clusters), root.n, p["min_complete_frac"]):
        status = "partial"
    elif not dominant(root.n, best.n, runner, p):
        status = "ambiguous"
    elif not best.witness or markers & ~best.direct:
        status = "partial"
    else:
        status = "singleton" if root.n == 1 else "dominant"
    if status in ("singleton", "dominant"):
        direct, alt = best.direct, best.alt
    else:
        direct, alt = unanimous(root, 2)
    return Call(key, root, markers, clusters, status, direct, alt, runner >= k, exact, best, molecule=evidence, excluded=exclude)


def trace_umi(umi, reads, markers, mixed_g, ref):
    """Require a joint original read. Measure exposure once per transcript."""
    umi.cell_pattern = None
    umi.known = umi.high = 0
    umi.read_witness = umi.trusted_witness = ""
    umi.trusted_joint_reads = 0
    if not umi.eligible or umi.direct & markers != markers:
        return
    pattern = umi.alt & markers
    panel = markers | umi.markers | umi.alt
    # Record a grade-1 full-tag (or preassigned) read that itself spans
    # the panel, never a proxy based on membership of the same cluster.
    remote = {i: ref.common_a & ~span(max(0, i - 50), i + 51) for i in bits(mixed_g)}
    high, low = Counter(), Counter()
    for r in reads:
        if read_pattern(r, umi.markers, umi.excluded) != umi.best.pattern:
            continue
        if r.direct & panel != panel or (r.alt ^ umi.alt) & panel:
            continue
        if not umi.read_witness:
            umi.read_witness = r.key
            umi.cell_pattern = pattern
        if r.trusted and not panel & r.indel:
            umi.trusted_joint_reads += 1
            if not umi.trusted_witness:
                umi.trusted_witness = r.key
        for i, possible in remote.items():
            possible &= ~r.indel
            observed = possible & (r.direct | r.ag)
            if possible and 10 * observed.bit_count() >= 7 * possible.bit_count():
                if (r.ag & observed).bit_count() >= 2:
                    high[i] += 1
                else:
                    low[i] += 1
    for i in remote:
        if 5 * max(high[i], low[i]) >= 4 * umi.tally.n:
            umi.known |= 1 << i
            if high[i] > low[i]:
                umi.high |= 1 << i


@dataclass(slots=True)
class Site:
    n_alt: int = 0
    n_ref: int = 0
    high_alt: int = 0
    high_ref: int = 0
    unknown: int = 0
    log_odds: float = 0.0


def score_dna(clusters, umis, markers, ref, p):
    """Joint log likelihood of observed whole patterns under one DNA type.

    Scores differ from log likelihoods by a common reference log likelihood.
    One observation per UMI. Molecular error and RNA effects are distinct.
    """
    sites = {i: Site() for i in bits(markers)}
    for u in umis:
        if u.cell_pattern is None:
            continue
        for i, site in sites.items():
            bit = 1 << i
            if u.cell_pattern & bit:
                site.n_alt += 1
                site.high_alt += bool(u.high & bit)
            else:
                site.n_ref += 1
                site.high_ref += bool(u.high & bit)
            site.unknown += not (u.known & bit)
    error = p["molecule_error"]
    for i, site in sites.items():
        is_g = ref.seq[i] == "G"
        for high, na, nr in ((True, site.high_alt, site.high_ref),
                             (False, site.n_alt - site.high_alt, site.n_ref - site.high_ref)):
            rho = p["rna_high_rate" if high else "rna_rate"] if is_g else 0
            miss = rho * (1 - error) + (1 - rho) * error
            site.log_odds += na * (math.log1p(-miss) - math.log(error))
            site.log_odds += nr * (math.log(miss) - math.log1p(-error))
    for c in clusters:
        c.score = math.fsum(sites[i].log_odds for i in bits(c.pattern))
    clusters.sort(key=lambda c: (-c.score, -c.n, c.pattern))
    return sites


def call_cell(key, umis, replay, ref, p, *, observed=None, exclude=0):
    """Infer a candidate DNA type, separately decide whether to publish it."""
    root = Tally()
    unresolved = 0
    for u in umis:
        if u.eligible:
            root.add(u)
        else:
            root.n += 1
            root.covered |= u.covered
            unresolved |= u.tally.alt.any
    observed = observed or CellBases(umis, ref, p)
    exclude |= observed.blocked
    root.discard(exclude)
    markers = root.markers(2) if root.n > 2 else root.alt.any
    mixed_g = markers & root.refs & ref.g
    groups = {}
    for u in umis:
        trace_umi(u, replay(u.key), markers, mixed_g, ref)
        h = u.cell_pattern
        if h is None:
            continue
        if h not in groups:
            groups[h] = Cluster(h)
        c = groups[h]
        c.tally.add(u, exclude)
        c.exact += u.best.exact > 0
        if not c.witness:
            c.witness = u.key

    clusters = list(groups.values())
    sites = score_dna(clusters, umis, markers, ref, p)
    minimum = p["min_cell_umis"]
    # Outside the panel, only confidently supported reference calls survive.
    # Never turn a low-frequency ALT into an extra DNA edit by site voting.
    weak = root.alt.any & ~markers
    uncertain = unresolved & ~root.alt.any
    for i in bits(weak):
        if 10 * root.alt.at(i) > root.direct.at(i):
            uncertain |= 1 << i
    for c in clusters:
        c.direct = c.tally.direct.any & ~uncertain & ~(weak & ~c.tally.refs)
        c.alt = c.pattern
    best = clusters[0] if clusters else None
    runner = max((c.n for c in clusters[1:]), default=0)
    complete = sum(c.n for c in clusters)
    gap = best.score - clusters[1].score if len(clusters) > 1 else None
    if gap is not None and gap < 1e-10:
        gap = 0.0
    multi = sum(c.n >= minimum for c in clusters) >= 2
    rna = 0
    high_only = True
    if best and gap != 0:
        for u in umis:
            h = u.cell_pattern
            if h is None or h == best.pattern:
                continue
            different = h ^ best.pattern
            lost_a = different & best.pattern & ref.g
            if different == lost_a:
                rna |= lost_a
            if different != lost_a or lost_a & ~u.high:
                high_only = False
    rna_resolved = False
    if not root.n:
        status = "no_matched_reads"
    elif not root.covered:
        status = "no_coverage"
    elif multi:
        # Even if the likelihood prefers A, a recurrent G branch could be
        # an independent DNA copy. Keep each observed alternative.
        status = "multiple_haplotypes"
    elif root.n < minimum:
        status = "low_umi_depth"
    elif not best or not passes(complete, root.n, p["min_complete_frac"]):
        status = "partial"
    elif best.n < minimum or (gap is not None and gap < math.log(p["min_likelihood_ratio"])):
        status = "ambiguous"
    elif dominant(root.n, best.n, runner, p):
        status = "pass"
    elif (rna and high_only and p["rna_high_rate"] > 0 and
          passes(best.n, root.n, p["dominant_frac"]) and runner < minimum):
        # Only relax dominance over the runner-up for high-exposure losses
        # of A. No reconstructed A ever counts toward actual support.
        rna_resolved = True
        status = "pass"
    else:
        status = "ambiguous"

    if status == "pass":
        # Apply the same minimum to every reported base, including A/T
        # and bases absorbed into the sample-specific reference.
        direct = best.direct & best.tally.direct.at_least(minimum)
        for i in bits(weak & direct):
            if best.tally.direct.at(i) - best.tally.alt.at(i) < minimum:
                direct &= ~(1 << i)
        alt = best.pattern
        if not passes(direct.bit_count(), ref.length, p["min_covered_frac"]):
            status = "low_coverage"
    else:
        direct, alt = unanimous(root, minimum)
        direct &= ~uncertain
        alt &= direct
    return Call(key, root, markers, clusters, status, direct, alt, multi,
                sum(u.eligible and u.best.exact > 0 for u in umis), best, rna, gap, rna_resolved, excluded=exclude), sites
