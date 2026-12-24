"""Two rounds of candidate-wise event voting on the sample reference."""
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
import json

from ballots import DNA, Depth, Votes, bits, fraction, minimum, span
from consensus import SiteCall
from storage import check, frac, output


PREVIOUS_DEFAULTS = {
    "lineage_weight": 10,
    "lineage_min_frac": 0.3,
    "other_min_frac": 0.7,
    "strong_umi_min_reads": 4,
    "weak_min_umis": 3,
    "min_covered_frac": 0.5,
}

EVENT_FIELDS = ("pos ref alt type directional n_cover n_support strong_support weight min_fraction "
                "weighted_fraction passes_vote passes_confidence accepted conflict").split()
CELL_EXTRA = ("covered_bases covered_fraction n_accepted_variants n_conflicting_variants "
              "n_insertions n_deletions S1 REF deleted conflict").split()
UMI_EXTRA = "covered_bases coverage_0based n_accepted_variants n_conflicting_variants".split()


def intervals(mask):
    """Serialize the union, including eligible deletions, in BED coordinates."""
    runs = []
    while mask:
        start = (mask & -mask).bit_length() - 1
        nxt = mask + (1 << start)
        runs.append([start, (nxt & -nxt).bit_length() - 1])
        mask &= nxt
    return json.dumps(runs, separators=(",", ":"))


def deleted_span(event):
    pos, ref, _, _ = event
    return span(pos, pos + len(ref) - 1)


def read_support(unit, ref):
    """Recover SNVs from raw base counters, never from the majority sequence."""
    coverage = unit.reads.coverage
    support = Counter()
    if unit.indels:
        # A deletion covers its span even when the subsequent event vote rejects it.
        # Copy the depth so neither of the other callers sees this extra coverage.
        coverage = Depth()
        coverage.merge(unit.reads.coverage)
        for event, count in unit.indels.items():
            support[event] = count
            if event[3] == "DEL":
                for j in bits(count):
                    coverage.add(deleted_span(event), j)
    for alt, depth, ref_mask in zip(DNA, unit.reads.bases, ref.masks):
        for i in bits(depth.seen & ~ref_mask):
            support[i + 1, ref.seq[i], alt, "SNV"] = depth.at(i)
    return coverage, support


@lru_cache(maxsize=64)
def parameters(weight, threshold):
    w, t = fraction(weight), fraction(threshold)
    return w.numerator, w.denominator, t.numerator, t.denominator


@dataclass(frozen=True, slots=True)
class Decision:
    event: tuple
    directional: bool
    cover: int
    support: int
    strong: int
    weight: float
    threshold: float
    ratio: float
    passes_vote: bool
    passes_confidence: bool

    @property
    def accepted(self):
        return self.passes_vote and self.passes_confidence

    def fields(self, conflicts):
        return (*self.event, int(self.directional), self.cover, self.support, self.strong,
                self.weight, self.threshold, self.ratio, int(self.passes_vote),
                int(self.passes_confidence), int(self.accepted), int(self.event in conflicts))


def vote(ref, rules, coverage, support, strong=None):
    """None means read-level ballots. An empty Counter is a cell with no deep UMI."""
    decisions = []
    for event, n in sorted(support.items()):
        pos, base, alt, kind = event
        i = pos - 1
        total = coverage.at(i)
        check(0 < n <= total and ref.region >> i & 1 and ref.seq.startswith(base, i),
              "Invalid candidate or coverage", event, n, total)
        directional = bool(kind == "SNV" and ref.cg >> i & 1 and
                           (base, alt) in (("C", "T"), ("G", "A")))
        weight = rules["lineage_weight"] if directional else 1
        threshold = rules["lineage_min_frac"] if directional else rules["other_min_frac"]
        a, b, c, d = parameters(weight, threshold)
        num = n * a
        denom = num + (total - n) * b
        # Compare exact rational numbers, including equality at the configured threshold.
        enough = num * d >= denom * c
        deep = strong[event] if strong is not None else (n if rules["strong_umi_min_reads"] == 1 else 0)
        confident = strong is None or deep >= 1 or n >= rules["weak_min_umis"]
        decisions.append(Decision(event, directional, total, n, deep, weight, threshold,
                                  num / denom, enough, confident))
    return decisions


def conflicts(events):
    """In sorted order any overlap with a deletion includes the later anchor."""
    bad = set()
    for j, first in enumerate(events):
        pos, base, _, kind = first
        last = pos + len(base) - 1 if kind == "DEL" else pos
        for k in range(j + 1, len(events)):
            other = events[k]
            if other[0] > last:
                break
            if other[0] > pos or other[3] == kind:
                bad.update((first, other))
    return bad


class Projection:
    """Keep all accepted events for the next vote. Mask conflicts only for display."""
    def __init__(self, ref, covered, decisions):
        self.accepted = [d.event for d in decisions if d.accepted]
        self.conflicts = conflicts(self.accepted)
        self.uncertain = self.deleted = 0
        self.insertions = {}
        bases = [m & covered for m in ref.masks]
        for event in self.accepted:
            pos, base, alt, kind = event
            bit = 1 << (pos - 1)
            if event in self.conflicts:
                self.uncertain |= deleted_span(event) if kind == "DEL" else bit
            elif kind == "SNV":
                bases[DNA.index(base)] &= ~bit
                bases[DNA.index(alt)] |= bit
            elif kind == "DEL":
                self.deleted |= deleted_span(event)
            elif kind == "INS":
                self.insertions[pos - 1] = alt[1:]
        masked = self.uncertain | self.deleted
        self.bases = tuple(m & ~masked for m in bases)
        check(not (covered & ~ref.region) and not (masked & ~covered) and sum(self.bases) == (covered & ~masked),
              "Invalid effective-region event projection")

    def aligned(self, sequence):
        if not self.deleted:
            return sequence
        bases = list(sequence)
        for i in bits(self.deleted):
            bases[i] = "-"
        return "".join(bases)

    def molecule(self, sequence):
        if not self.insertions:
            return self.aligned(sequence).replace("-", "")
        return "".join(("" if b == "-" else b) + self.insertions.get(i, "")
                       for i, b in enumerate(self.aligned(sequence)))


@dataclass(slots=True)
class DirectSupport:
    """Measured UMI support, including competing accepted substitutions."""
    calls: tuple
    reads: Votes
    exact: list


class PreviousCall(SiteCall):
    def __init__(self, units, ref, cfg, rules, emit_umi=None):
        self.ref = ref
        self.event_depth, self.raw_depth, self.conflicts = Depth(), Depth(), Depth()
        self.umi_votes = Votes()
        self.votes, self.plain = Votes(), Votes()
        support, strong = Counter(), Counter()
        direct = []
        for u in units:
            depth, candidates = read_support(u, ref)
            votes = vote(ref, rules, depth, candidates)
            projection = Projection(ref, depth.seen, votes)
            if emit_umi:
                emit_umi(u, depth.seen, votes, projection)
            self.event_depth.add(depth.seen)
            support.update(projection.accepted)
            if u.reads.n >= rules["strong_umi_min_reads"]:
                strong.update(projection.accepted)

            # These layers describe the evidence, never filter the event vote above.
            self.umi_votes.add(projection.bases)
            self.raw_depth.merge(u.reads.coverage)
            self.conflicts.add(projection.uncertain)
            measured = [m & d.seen for m, d in zip(projection.bases, u.reads.bases)]
            self.plain.add(measured)
            # Retain these SNV supports in the event count, but not as independent
            # evidence. The cell-level vote can resolve a disagreement within one UMI.
            if projection.conflicts:
                for pos, _, alt, kind in projection.accepted:
                    if kind == "SNV":
                        measured[DNA.index(alt)] |= 1 << (pos - 1)
            self.votes.add(measured)
            direct.append(DirectSupport(tuple(measured), u.reads, u.exact))

        self.covered = self.event_depth.seen
        self.decisions = vote(ref, rules, self.event_depth, support, strong)
        p = self.projection = Projection(ref, self.covered, self.decisions)
        if not ref.size:
            self.status = "no_effective_sites"
        elif not self.covered:
            self.status = "no_coverage"
        elif p.conflicts:
            self.status = "ambiguous"
        elif self.covered.bit_count() < minimum(ref.size, rules["min_covered_frac"]):
            self.status = "low_coverage"
        else:
            self.status = "pass"

        self.bases = p.bases
        self.valid = sum(self.bases)
        self.measure(direct, self.bases, self.votes.bases)
        for d in self.decisions:
            pos, _, _, kind = d.event
            if d.accepted and kind == "SNV" and self.valid >> (pos - 1) & 1:
                check(d.support == self.support_units.at(pos - 1), "Lost accepted SNV support", d.event)
        self.strong = self.independent.at_least(cfg["strong_umis"])
        self.multi = self.independent.at_least(cfg["multi_umis"])
        weak = self.valid & ~self.multi
        deep = self.maximum.at_least(cfg["min_support_reads"])
        fallback = weak & ~self.support_reads.seen & ~ref.snvs(self.bases)
        self.masks = {
            "S3": self.strong, "S2": self.multi & ~self.strong,
            "S1R": weak & deep, "S1": weak & ~deep & ~fallback, "REF": fallback,
            "unobserved": ref.region & ~self.covered, "deleted": p.deleted, "conflict": p.uncertain,
        }
        self.finish(cfg)
        if self.status == "pass":
            check(self.snvs.bit_count() + len(p.insertions) + sum(v[3] == "DEL" for v in p.accepted)
                  == len(p.accepted), "Accepted event count disagrees with consensus")

    def stats(self):
        p = self.projection
        return dict(covered_bases=self.covered.bit_count(), covered_fraction=frac(self.covered.bit_count(), self.ref.size),
                    n_accepted_variants=len(p.accepted), n_conflicting_variants=len(p.conflicts),
                    n_insertions=sum(v[3] == "INS" for v in p.accepted),
                    n_deletions=sum(v[3] == "DEL" for v in p.accepted))


class EventTables:
    """Record all vote decisions, including rejected candidates and non-passing cells."""
    def __init__(self, stack, folder, sheet):
        self.umi = sheet("umi_variant_votes", ["cell_key", "umi", *EVENT_FIELDS])
        self.cell = sheet("cell_variant_votes", ["cell_key", *EVENT_FIELDS])
        self.aligned = sheet("cell_consensus.aligned", ["cell_key", "cell_id", "sample", "target",
                                                         "status", "aligned_sequence"])
        self.molecules = stack.enter_context(output(folder / "cell_consensus.molecule.fasta.gz"))

    def call(self, stats, units, ref, cfg, rules, write_umi):
        key = stats["cell_key"]

        def family(u, covered, decisions, projection):
            write_umi([key, u.umi, u.reads.n, u.n_exact, u.reads.n-u.n_exact, sum(projection.bases).bit_count(),
                       ref.sequence(projection.bases), covered.bit_count(), intervals(covered),
                       len(projection.accepted), len(projection.conflicts)])
            for d in decisions:
                self.umi([key, u.umi, *d.fields(projection.conflicts)])

        call = PreviousCall(units, ref, cfg, rules, family)
        stats.update(call.stats())
        for d in call.decisions:
            self.cell([key, *d.fields(call.projection.conflicts)])
        self.aligned([key, stats["cell_id"], stats["sample"], stats["target"], call.status,
                      call.projection.aligned(call.sequence)])
        if call.status == "pass":
            self.molecules.write(f">{key}\n{call.projection.molecule(call.sequence)}\n")
        return call
