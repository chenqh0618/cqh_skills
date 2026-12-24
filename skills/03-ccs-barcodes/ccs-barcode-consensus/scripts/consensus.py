"""Site support, evidence and majority calls on a shared reference grid."""
from collections import defaultdict
from fractions import Fraction
from itertools import groupby

from ballots import DNA, Depth, Votes, bits, greater, minimum
from storage import NA

DEFAULTS = {
    "marker_fraction": 0.10,
    "min_support_units": 2,
    "min_support_reads": 3,
    "multi_umis": 2,
    "strong_umis": 3,
    "coverage": 0.80,
    "qc_min_cluster_reads": 3,
    "qc_min_read_fraction": 0.40,
    "qc_min_cluster_fraction": 0.30,
}

SITE_COLUMNS = ("pos ref base tier reason candidate selected_depth voting_umis conflicting_umis "
                "units_A units_C units_G units_T weight_A weight_C weight_G weight_T "
                "support_units supporting_umis independent_umis support_reads exact_support_reads "
                "max_unit_support_reads").split()
LEVELS = ("S3", "S2", "S1R", "S1C")
EVENT_LEVELS = ("S1", "REF")
EVENT_MASKS = ("deleted", "conflict")
FAILURES = ("unobserved", "no_unit_vote", "no_majority", "low_support")


def normalize(units):
    """Count one ballot for each nonconflicting UMI. Only conflicts need exact fractions."""
    plain = Votes()
    mixed = defaultdict(lambda: [Fraction(0) for _ in DNA])
    any_support = [Depth() for _ in DNA]
    disagreements = Depth()
    seen_umis = set()
    for umi, family in groupby(units, key=lambda unit: unit.umi):
        if umi in seen_umis:
            raise ValueError("UMI clusters must be grouped by original UMI")
        seen_umis.add(umi)
        items = list(family)
        observed = [0] * 4
        for unit in items:
            for j, value in enumerate(unit.calls):
                observed[j] |= value
        seen = conflicting = 0
        for depth, mask in zip(any_support, observed):
            depth.add(mask)
            conflicting |= seen & mask
            seen |= mask
        plain.add(tuple(mask & ~conflicting for mask in observed))
        if conflicting:
            disagreements.add(conflicting)
            for i in bits(conflicting):
                counts = [sum((u.calls[j] >> i) & 1 for u in items) for j in range(4)]
                total = sum(counts)
                for j, n in enumerate(counts):
                    if n:
                        mixed[i][j] += Fraction(n, total)
    winners = [mask & ~disagreements.seen for mask in plain.call()]
    for i, weights in mixed.items():
        for j, d in enumerate(plain.bases):
            weights[j] += d.at(i)
        total = plain.coverage.at(i) + disagreements.at(i)
        if sum(weights) != total:
            raise ValueError("Normalized weight differs from number of observed UMIs")
        for j, weight in enumerate(weights):
            if 2 * weight > total:
                winners[j] |= 1 << i
    return tuple(winners), plain, mixed, any_support, disagreements


class SiteCall:
    """Measure directly supported bases independently of the admission rule."""
    event_depth = None

    def measure(self, units, winners, any_support):
        self.support_reads = Depth()
        self.exact_support = Depth()
        self.support_units = Depth()
        self.independent = Depth()
        self.supporting_umis = Depth()
        self.maximum = Depth()
        self.candidates = winners
        self.known = sum(winners)
        for j, winner in enumerate(winners):
            self.support_units.merge(self.votes.bases[j], winner)
            self.independent.merge(self.plain.bases[j], winner)
            self.supporting_umis.merge(any_support[j], winner)
        for unit in units:
            for j, winner in enumerate(winners):
                same = winner & unit.calls[j]
                if not same:
                    continue
                d = unit.reads.bases[j]
                self.support_reads.merge(d, same)
                self.exact_support.merge(unit.exact[j], same)
                # Replace the binary lanes in which this unit has a new maximum.
                larger = same & greater(d.planes, self.maximum.planes)
                if larger:
                    for k in range(len(self.maximum.planes)):
                        self.maximum.planes[k] &= ~larger
                    self.maximum.merge(d, larger)

    def finish(self, cfg):
        ref, passed = self.ref, self.valid
        if sum(self.masks.values()) != ref.region or sum(m.bit_count() for m in self.masks.values()) != ref.size:
            raise ValueError("Site categories do not partition the effective BED")
        self.counts = {k: v.bit_count() for k, v in self.masks.items()}
        limit = minimum(ref.size, cfg["coverage"])
        self.grade = ("Fail" if self.status != "pass" else "A" if self.strong.bit_count() >= limit else
                      "B" if self.multi.bit_count() >= limit else "C" if passed.bit_count() >= limit else "D")
        self.sequence = ref.sequence(self.bases)
        self.snvs = ref.snvs(self.bases)
        self.lineage = ref.alt(self.bases)

    def evidence(self):
        """Include every effective site, even if no unit voted or the base was masked."""
        length = self.ref.length
        units = [d.values(length) for d in self.votes.bases]
        raw = self.raw_depth.values(length)
        conflicts = self.conflicts.values(length)
        covers = self.event_depth.values(length) if self.event_depth is not None else None
        if covers is None:
            weights = units if self.plain is self.votes else [d.values(length) for d in self.plain.bases]
            plain = self.plain.coverage.values(length)
        support, any_umi, independent, reads, exact, largest = [
            d.values(length) for d in (self.support_units, self.supporting_umis, self.independent,
                                       self.support_reads, self.exact_support, self.maximum)]
        candidates = self.ref.sequence(self.candidates)
        labels = [None] * length
        for category, mask in self.masks.items():
            for i in bits(mask):
                labels[i] = category
        for i in self.ref.sites:
            category = labels[i]
            tier, reason = (category, "pass") if category in LEVELS + EVENT_LEVELS else ("N", category)
            counts = (units[0][i], units[1][i], units[2][i], units[3][i])
            if covers is None:
                n_umis = plain[i] + conflicts[i]
                vote = counts if weights is units else self.mixed.get(i) or (
                    weights[0][i], weights[1][i], weights[2][i], weights[3][i])
            else:
                # Candidate-specific denominators and weights are in the event ledgers.
                n_umis = covers[i]
                vote = (NA,) * 4
                if tier == "REF":
                    reason = "reference_fallback"
            yield (i + 1, self.ref.seq[i], self.sequence[i], tier, reason, candidates[i],
                   raw[i], n_umis, conflicts[i], *counts, *vote, support[i],
                   any_umi[i], independent[i], reads[i], exact[i], largest[i])


class Call(SiteCall):
    """One selected cell cluster or the complete list of raw UMI consensuses in fast."""
    def __init__(self, units, ref, cfg):
        self.ref = ref
        self.raw_depth = Depth()
        self.votes = Votes()
        # A fast cell and an unsplit cluster cell share exactly the same path.
        for u in units:
            self.votes.add(u.calls)
            self.raw_depth.merge(u.reads.coverage)
        if len({u.umi for u in units}) == len(units):
            winners, self.plain, self.mixed = self.votes.call(), self.votes, {}
            any_support, self.conflicts = self.votes.bases, Depth()
        else:
            winners, self.plain, self.mixed, any_support, self.conflicts = normalize(units)
        self.measure(units, winners, any_support)
        deep = self.maximum.at_least(cfg["min_support_reads"])
        passed = self.known & (self.support_units.at_least(cfg["min_support_units"]) | deep)
        self.bases = tuple(mask & passed for mask in winners)
        self.valid = passed
        self.strong = passed & self.independent.at_least(cfg["strong_umis"])
        self.multi = passed & self.independent.at_least(cfg["multi_umis"])
        weak = passed & ~self.multi
        self.masks = {
            "S3": self.strong, "S2": self.multi & ~self.strong,
            "S1R": weak & deep, "S1C": weak & ~deep,
            "unobserved": ref.region & ~self.raw_depth.seen,
            "no_unit_vote": self.raw_depth.seen & ~self.votes.coverage.seen,
            "no_majority": self.votes.coverage.seen & ~self.known,
            "low_support": self.known & ~passed,
        }
        self.status = "pass" if passed else "no_supported_bases" if ref.size else "no_effective_sites"
        self.finish(cfg)
