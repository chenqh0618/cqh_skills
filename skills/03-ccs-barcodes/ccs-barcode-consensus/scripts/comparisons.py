"""Pairwise comparisons on the common, fixed-coordinate A/C/G/T projection."""
from collections import Counter
from itertools import combinations

from ballots import bits
from consensus import LEVELS, EVENT_LEVELS
from storage import NA, check, load, rows, save, table

ORIGINAL_PAIR = ("fast", "cluster_based")
PAIR = ["method_a", "method_b"]
CELL = ("cell_key a_status b_status a_confidence b_confidence result "
        "common_bases discordant_bases comparable_lineage discordant_lineage "
        "a_only_bases b_only_bases joint_S3_bases joint_S3_discordant "
        "joint_S3_lineage_discordant").split()
SITE = ("cell_key pos ref lineage_conflict a_base a_tier a_umis a_reads "
        "b_base b_tier b_umis b_reads support_clusters conflicting_umis "
        "n_umis top_umis top_units total_units top_reads total_reads joint_S3 qc_gate").split()
SUMMARY = ("whitelist both a_only b_only neither common_bases discordant_bases "
           "discordant_cells mask_only_cells no_overlap comparable_lineage discordant_lineage "
           "directional_conflict_cells joint_S3_bases joint_S3_discordant joint_S3_conflict_cells "
           "joint_S3_lineage_discordant").split()


def fields(columns, multi):
    """Preserve the published two-method table headers and result labels."""
    if multi:
        return PAIR + columns
    return ["fast_" + k[2:] if k.startswith("a_") else "cluster_" + k[2:] if k.startswith("b_")
            else k for k in columns]


def compare(key, outputs, ref, emit, disagreement, counts, pair=()):
    left, right = pair or ORIGINAL_PAIR
    a, x = outputs[left]
    b, y = outputs[right]
    common = conflicts = comparable = directional = only_x = only_y = 0
    strong_n = strong_diff = strong_lineage = 0
    passed_x, passed_y = a["status"] == "pass", b["status"] == "pass"
    if passed_x and passed_y:
        same = sum(s & t for s, t in zip(x.bases, y.bases))
        known = x.valid & y.valid
        common, conflicts = known.bit_count(), (known & ~same).bit_count()
        cg = known & ref.cg & ~(x.snvs & ~x.lineage) & ~(y.snvs & ~y.lineage)
        comparable = cg.bit_count()
        directional = (cg & (x.lineage ^ y.lineage)).bit_count()
        jointly_strong = x.strong & y.strong
        strong_n = jointly_strong.bit_count()
        strong_diff = (jointly_strong & ~same).bit_count()
        strong_lineage = (jointly_strong & cg & ~same).bit_count()
        counts["joint_S3_bases"] += strong_n
        counts["joint_S3_discordant"] += strong_diff
        counts["joint_S3_lineage_discordant"] += strong_lineage
        counts["joint_S3_conflict_cells"] += strong_diff > 0

        def details(call, i):
            tier = next(k for k in LEVELS + EVENT_LEVELS if call.masks.get(k, 0) >> i & 1)
            return call.sequence[i], tier, call.independent.at(i), call.support_reads.at(i)

        for i in bits(known & ~same):
            if "cluster_based" in (left, right):
                stats, cluster = outputs["cluster_based"]
                extra = [cluster.support_units.at(i), cluster.conflicts.at(i), stats["n_umis"],
                         stats["top_umis"], stats["top_units"], stats["n_umi_clusters"],
                         stats["top_reads"], stats["n_reads"]]
                gate = stats["qc_gate"]
            else:
                extra = [NA, NA, a["n_umis"], NA, NA, NA, NA, a["n_reads"]]
                gate = NA
            disagreement([*pair, key, i+1, ref.seq[i], int(cg >> i & 1), *details(x, i),
                          *details(y, i), *extra, int(jointly_strong >> i & 1), gate])
        only_x = (x.valid & ~y.valid).bit_count()
        only_y = (y.valid & ~x.valid).bit_count()
        counts["discordant_cells"] += conflicts > 0
        counts["directional_conflict_cells"] += directional > 0
        counts["no_overlap"] += common == 0
        counts["mask_only_cells"] += int(bool(only_x or only_y) and common > 0 and not conflicts)
        result = "both"
    elif passed_x or passed_y:
        labels = ("a_only", "b_only") if pair else ("fast_only", "cluster_only")
        result = labels[0] if passed_x else labels[1]
    else:
        result = "neither"
    counts[result] += 1
    counts["common_bases"] += common
    counts["discordant_bases"] += conflicts
    counts["comparable_lineage"] += comparable
    counts["discordant_lineage"] += directional
    counts[a["confidence"] + "_to_" + b["confidence"]] += 1
    emit([*pair, key, a["status"], b["status"], a["confidence"], b["confidence"], result,
          *([common, conflicts, comparable, directional, only_x, only_y, strong_n, strong_diff, strong_lineage]
            if result == "both" else [NA] * 9)])


class Comparisons:
    def __init__(self, stack, directory, methods):
        self.path = directory / "method_comparison.json"
        self.multi = len(methods) > 2
        self.counts = {pair: Counter() for pair in combinations(methods, 2)}
        if self.counts:
            self.cell = stack.enter_context(table(directory / "method_comparison.tsv.gz", fields(CELL, self.multi)))
            self.site = stack.enter_context(table(directory / "discordant_sites.tsv.gz", fields(SITE, self.multi)))

    def observe(self, key, outputs, ref):
        for pair, counts in self.counts.items():
            compare(key, outputs, ref, self.cell, self.site, counts, pair if self.multi else ())

    def finish(self, missing, total):
        results = []
        for (left, right), counts in self.counts.items():
            counts["neither"] += missing
            counts["Fail_to_Fail"] += missing
            only = ("a_only", "b_only") if self.multi else ("fast_only", "cluster_only")
            check(sum(counts[k] for k in ("both", *only, "neither")) == total,
                  "Method comparison total disagrees with whitelist", left, right)
            results.append(dict(counts, method_a=left, method_b=right))
        if results:
            save(self.path, results if self.multi else self.counts[ORIGINAL_PAIR])


def verify(directory, grouped, sample, target, write):
    multi = len(grouped) > 2
    data = load(directory / "method_comparison.json")
    if not multi:
        data = [dict(data, method_a=ORIGINAL_PAIR[0], method_b=ORIGINAL_PAIR[1],
                     a_only=data.get("fast_only", 0), b_only=data.get("cluster_only", 0))]
    expected = list(combinations(grouped, 2))
    check([(r["method_a"], r["method_b"]) for r in data] == expected, "Wrong method pairs", directory)
    tally = {pair: Counter() for pair in expected}
    columns = fields(SITE, multi)
    for row in rows(directory / "discordant_sites.tsv.gz"):
        pair = (row["method_a"], row["method_b"]) if multi else ORIGINAL_PAIR
        left, right = ("a", "b") if multi else ("fast", "cluster")
        strong = row[left + "_tier"] == row[right + "_tier"] == "S3"
        check(int(row["joint_S3"]) == strong, "Inconsistent S3 evidence", directory)
        directed = int(row["lineage_conflict"])
        tally[pair].update(discordant_bases=1, discordant_lineage=directed, joint_S3_discordant=strong,
                           joint_S3_lineage_discordant=strong * directed)
        write([sample, target, *(row[k] for k in columns)])
    for item in data:
        pair = item["method_a"], item["method_b"]
        a, b = (grouped[m] for m in pair)
        c = Counter(item)
        check(c["both"] + c["a_only"] == a["passed"] and c["both"] + c["b_only"] == b["passed"],
              "Paired recovery mismatch", directory, pair)
        for key in ("discordant_bases", "discordant_lineage", "joint_S3_discordant", "joint_S3_lineage_discordant"):
            check(tally[pair][key] == c[key], "Discordance counts disagree", directory, pair, key)
        yield dict(item, sample=sample, target=target, whitelist=a["whitelist"])
