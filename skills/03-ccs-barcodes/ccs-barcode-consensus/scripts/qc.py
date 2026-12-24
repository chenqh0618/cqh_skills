"""Per-sample metrics. Counts, opportunities and confidence strata stay separate."""
from collections import Counter, defaultdict
from itertools import product
import hashlib

from ballots import DNA, Votes, bits
from consensus import LEVELS, FAILURES, EVENT_LEVELS, EVENT_MASKS
from storage import NA, check, frac, table

TIERS = ("A", "B", "C", "D", "Fail")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SIX = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
TWELVE = [f"{b}>{a}" for b in DNA for a in DNA if a != b]
SBS = [f"{left}[{sub}]{right}" for sub in SIX for left, right in product(DNA, repeat=2)]
DEPTH_BINS = ("0", "1", "2", "3–4", "5–9", "10–19", "20–49", "50–99", "100+")
COV_BINS = ("0", "<20%", "20–40%", "40–60%", "60–80%", "80–90%", "90–<100%", "100%")
BIN_LABELS = {k: DEPTH_BINS for k in ("reads", "umis", "umi_depth", "clusters_per_umi", "snvs", "lineage")}
BIN_LABELS.update(coverage=COV_BINS, multi_coverage=COV_BINS, strong_coverage=COV_BINS)


def depth_bin(n):
    for j, stop in enumerate((1, 2, 3, 5, 10, 20, 50, 100)):
        if n < stop:
            return j
    return 8


def coverage_bin(n, d):
    if n == 0:
        return 0
    for j, stop in enumerate((20, 40, 60, 80, 90, 100), 1):
        if 100 * n < stop * d:
            return j
    return 7


def folded(ref, alt):
    sub = f"{ref}>{alt}"
    return sub.translate(COMPLEMENT) if ref in "AG" else sub


def context(ref, i, alt):
    if not (0 < i < ref.length - 1 and (ref.region >> (i-1)) & 7 == 7):
        return None
    tri = ref.seq[i-1:i+2]
    if tri[1] in "AG":
        tri, alt = tri.translate(COMPLEMENT)[::-1], alt.translate(COMPLEMENT)
    return f"{tri[0]}[{tri[1]}>{alt}]{tri[2]}"


def cell_layers(raw_units, clusters):
    read, umi = Votes(), Votes()
    for u in raw_units:
        read.merge(u.reads)
        umi.add(u.calls)
    result = {"read": read, "umi": umi}
    if clusters is not None:
        cluster = Votes()
        for u in clusters:
            cluster.add(u.calls)
        result["umi_cluster"] = cluster
    return result


HOT_FIELDS = ("scope level pos ref effective units covered A C G T nonref nonref_frequency "
              "directional directional_frequency").split()


def hotspots(ref, scopes, folder):
    """Every frequency is per measured unit at that position. Retain off-BED audit rows."""
    top = defaultdict(list)
    with table(folder / "hotspots.tsv.gz", HOT_FIELDS) as emit:
        for scope, layers in scopes.items():
            for layer, votes in layers.items():
                data = [d.values(ref.length) for d in votes.bases]
                for i, base in enumerate(ref.seq):
                    counts = [col[i] for col in data]
                    depth = sum(counts)
                    snv = depth - counts[DNA.index(base)] if base in DNA else 0
                    directional = counts[3] if base == "C" else counts[0] if base == "G" else 0
                    freq = frac(directional, depth) if base in "CG" else NA
                    emit([scope, layer, i+1, base, (ref.region >> i) & 1, votes.n, depth,
                          *counts, snv, frac(snv, depth), directional, freq])
                    if layer == "cell" and scope == "pass" and snv:
                        top["snv"].append([i+1, base, snv, depth, snv/depth])
                        if directional:
                            top["lineage"].append([i+1, base, directional, depth, freq])
    return {name: sorted(top[name], key=lambda r: (-r[2], -r[3], r[0]))[:12] for name in ("snv", "lineage")}


def combinations(folder, counts):
    summaries = {}
    fields = ("scope events signature_id n_cells n_events").split()
    with table(folder / "combinations.tsv.gz", fields) as emit:
        for scope, counter in counts.items():
            for combo, size in sorted(counter.items(), key=lambda item: (-item[1], item[0])):
                emit([scope, combo or ".", hashlib.sha256(combo.encode()).hexdigest(), size,
                      combo.count(",") + 1 if combo else 0])
            summaries[scope] = {
                "cells": counter.total(), "zero": counter[""],
                "distinct_nonempty": len(counter) - int("" in counter),
                "singletons": sum(1 for k, n in counter.items() if k and n == 1),
                "cells_in_shared": sum(n for k, n in counter.items() if k and n > 1),
            }
    return summaries


def rates(ref, votes, events):
    """Each callable center contributes one opportunity to each possible ALT."""
    opportunities = Counter()
    for i, depth in enumerate(votes.coverage.values(ref.length)):
        if not depth:
            continue
        base = ref.seq[i]
        for alt in DNA:
            if base == alt:
                continue
            opportunities[f"{base}>{alt}"] += depth
            opportunities["fold" + folded(base, alt)] += depth
            label = context(ref, i, alt)
            if label:
                opportunities[label] += depth
    classes = Counter()
    for (i, alt), n in events.items():
        base = ref.seq[i]
        classes[f"{base}>{alt}"] += n
        classes["fold" + folded(base, alt)] += n
        label = context(ref, i, alt)
        classes[label or "unclassified"] += n
    check(sum(classes[k] for k in TWELVE) == sum(classes["fold" + k] for k in SIX)
          == sum(classes[k] for k in SBS) + classes["unclassified"] == events.total(), "Spectrum mismatch")
    for scheme, labels in (("SNV12", TWELVE), ("SNV6", SIX), ("SBS96", SBS + ["unclassified"])):
        for label in labels:
            k = "fold" + label if scheme == "SNV6" else label
            n, d = classes[k], opportunities[k]
            check(n <= d or k == "unclassified", "Invalid opportunity count", k)
            yield scheme, label, n, d if k != "unclassified" else NA, frac(n * 1_000_000, d)


class QC:
    def __init__(self, ref, method, compare):
        self.ref, self.method = ref, method
        layers = ["read", "umi"] + (["umi_cluster"] if method == "cluster_based" else []) + ["cell"]
        self.scopes = {scope: {k: Votes() for k in layers}
                       for scope in ["all", "pass"] + (["shared_pass"] if compare else [])}
        self.profile = {t: Counter() for t in TIERS}
        self.status = Counter()
        self.hist = {t: {k: [0] * len(v) for k, v in BIN_LABELS.items()} for t in TIERS}
        self.snv = {t: Counter() for t in TIERS[:-1]}
        self.by_grade = {t: Votes() for t in TIERS[:-1]}
        self.combos = {s: Counter() for s in ("pass", "full_effective", "lineage", "full_lineage")}

    def observe(self, stats, call, layers, shared, raw, sizes):
        grade = stats["confidence"]
        p, h = self.profile[grade], self.hist[grade]
        passed = grade != "Fail"
        self.status[stats["status"]] += 1
        p["cells"] += 1
        p["passed"] += passed
        p["matched"] += stats["matched_reads"] > 0
        p["included"] += stats["n_reads"] > 0
        for metric in ("n_reads", "n_umis", "exact_reads", "rescued_reads", "split_umis",
                       "tied_umis", "n_umi_clusters", "n_cell_clusters", "no_full_witness",
                       "all_marker_N", "umi_conflict_sites", "rescue_only_sites", "weak_snvs", *LEVELS, *FAILURES,
                       *EVENT_LEVELS, *EVENT_MASKS, "n_accepted_variants", "n_conflicting_variants",
                       "n_insertions", "n_deletions"):
            if stats.get(metric, NA) != NA:
                p[metric] += stats[metric]
        p["single_umi_cells"] += stats["n_umis"] == 1
        p["extreme_amplification"] += stats["max_umi_size"] >= 100 and stats["max_umi_size"] * 2 >= stats["n_reads"]
        p["qc_gate_failed"] += stats.get("qc_gate", NA) == 0
        p["dominant_cluster"] += stats.get("qc_gate", NA) == 1
        p["all_N_members"] += stats.get("all_marker_N", NA) not in (0, NA)
        p["ties"] += stats["status"] == "tied_largest"
        for metric in ("reads", "umis"):
            h[metric][depth_bin(stats["n_" + metric])] += 1
        for u in raw:
            h["umi_depth"][depth_bin(u.reads.n)] += 1
        for size in sizes:
            h["clusters_per_umi"][depth_bin(size)] += 1
        if not layers:
            return
        for scope, pool in self.scopes.items():
            if scope == "pass" and not passed or scope == "shared_pass" and not shared:
                continue
            for k, votes in layers.items():
                if k in pool:
                    pool[k].merge(votes)
            if passed:
                pool["cell"].add(call.bases)
        if not passed:
            return
        self.by_grade[grade].add(call.bases)
        events = []
        directed = []
        for i in bits(call.snvs):
            alt = call.sequence[i]
            self.snv[grade][i, alt] += 1
            event = f"{i+1}:{self.ref.seq[i]}>{alt}"
            events.append(event)
            if call.lineage >> i & 1:
                directed.append(event)
        combo = ",".join(events)
        self.combos["pass"][combo] += 1
        if call.valid == self.ref.region:
            self.combos["full_effective"][combo] += 1
        if stats["lineage_callable"]:
            self.combos["lineage"][",".join(directed)] += 1
            if stats["lineage_callable"] == len(self.ref.lineage):
                self.combos["full_lineage"][",".join(directed)] += 1
        for metric in ("snvs", "lineage"):
            n = stats["n_" + metric]
            p[metric] += n
            p[metric + "_cells"] += n > 0
            h[metric][depth_bin(n)] += 1
        for field, mask in (("coverage", call.valid), ("multi_coverage", call.multi),
                            ("strong_coverage", call.strong)):
            h[field][coverage_bin(mask.bit_count(), self.ref.size)] += 1

    def unmatched(self, n):
        # The common zero-read path never allocates a site-level object.
        self.profile["Fail"]["cells"] += n
        self.status["no_matched_reads"] += n
        for metric in ("reads", "umis"):
            self.hist["Fail"][metric][0] += n

    def write(self, folder):
        top = hotspots(self.ref, self.scopes, folder)
        combos = combinations(folder, self.combos)
        counts = Counter(dict.fromkeys(("cells matched included passed n_reads n_umis exact_reads rescued_reads "
                                       "snvs snvs_cells lineage lineage_cells weak_snvs").split(), 0))
        for profile in self.profile.values():
            profile.setdefault("cells", 0)
            counts.update(profile)
        check(combos["pass"]["cells"] == counts["passed"] == self.scopes["pass"]["cell"].n and
              self.status.total() == counts["cells"], "Inconsistent QC totals")
        check(counts["n_reads"] == self.scopes["all"]["read"].n and
              counts["n_umis"] == self.scopes["all"]["umi"].n and
              counts["snvs"] == sum(v.total() for v in self.snv.values()), "Evidence denominators disagree")
        with table(folder / "distributions.tsv", ["confidence", "metric", "bin", "n", "denominator", "fraction"]) as emit:
            for g, h in self.hist.items():
                for metric, histogram in h.items():
                    total = sum(histogram)
                    for label, n in zip(BIN_LABELS[metric], histogram):
                        emit([g, metric, label, n, total, frac(n, total)])
        spectrum = {}
        with table(folder / "spectrum.tsv", ["confidence", "scheme", "substitution", "events",
                                             "opportunities", "per_million"]) as emit:
            for g in ("all", *self.by_grade):
                v = self.scopes["pass"]["cell"] if g == "all" else self.by_grade[g]
                events = sum(self.snv.values(), Counter()) if g == "all" else self.snv[g]
                spectrum[g] = []
                for scheme, label, n, d, per_million in rates(self.ref, v, events):
                    emit([g, scheme, label, n, d, per_million])
                    spectrum[g].append([n, d])
        return dict(counts=counts, profile=self.profile, distribution=self.hist, status=self.status,
                    combinations=combos, hotspots=top, spectrum=spectrum)
