#!/usr/bin/env python3
"""Post-call check of sample enrichment against the second tier and low-depth mice.

Reads the long table written by scripts/site_flags.py. It needs no raw input
or library workspace. The input may contain different animals per target.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path


TIERS = ("dual", "supported")
PREFIX = "sample target pos ref alt change directional".split()
DETAIL = ("flag alt_cells called frequency others_evaluable other_max_frequency "
          "others_alt_cells others_called low_depth_mice low_depth_alt_cells low_depth_called").split()
COLUMNS = [*PREFIX, *(t+"_"+k for t in TIERS for k in DETAIL), "concordant"]
BY_SAMPLE = "sample target dual_evaluable supported_evaluable concordant changes review_only".split()


def load_sites(path):
    matrix = defaultdict(dict)
    samples = defaultdict(set)
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample, target = row["sample"], row["target"]
            tier, pos = row["tier"], int(row["pos"])
            group = matrix[target, pos, tier]
            if tier not in TIERS or sample in group or pos < 1 or not sample or not target:
                raise ValueError("Missing, duplicate or invalid sample/target/position/tier")
            counts = [int(row[b]) for b in "ACGT"]
            if min(counts) < 0 or sum(counts) != int(row["called"]):
                raise ValueError("Invalid A/C/G/T counts")
            if row["cohort_flag"] == "sample_enriched" and (
                    row["local_flag"] != "background_alt" or row["top_base"] not in list("ACGT")
                    or row["top_base"] == row["ref"]):
                raise ValueError("Inconsistent sample enrichment label")
            group[sample] = row
            samples[target].add(sample)
    if not matrix:
        raise ValueError("No sample sites")
    for target, pos in {(t, i) for t, i, _ in matrix}:
        refs = set()
        for tier in TIERS:
            g = matrix.get((target, pos, tier), {})
            if set(g) != samples[target]:
                raise ValueError(f"Missing tier or sample at {target}:{pos}")
            refs.update(r["ref"] for r in g.values())
        if len(refs) != 1:
            raise ValueError(f"Inconsistent reference at {target}:{pos}")
    return matrix


def describe(group, sample, alt):
    row = group[sample]
    n = int(row["called"])
    others = [v for s, v in group.items() if s != sample]
    good = [v for v in others if v["local_flag"] != "insufficient"]
    low = [v for v in others if v["local_flag"] == "insufficient"]
    if int(row["other_evaluable"]) != len(good):
        raise ValueError("Evaluator set differs from the original cohort")
    flag = row["cohort_flag"]
    if row["local_flag"] == "background_alt" and row["top_base"] != alt:
        flag = "different_background"
    return dict(flag=flag, alt_cells=int(row[alt]), called=n,
                frequency=int(row[alt])/n if n else "", others_evaluable=len(good),
                other_max_frequency=max((int(v[alt])/int(v["called"]) for v in good), default=""),
                others_alt_cells=sum(int(v[alt]) for v in good),
                others_called=sum(int(v["called"]) for v in good),
                low_depth_mice=len(low), low_depth_alt_cells=sum(int(v[alt]) for v in low),
                low_depth_called=sum(int(v["called"]) for v in low))


def compare(matrix):
    eligible = Counter()
    pairs, candidates = set(), set()
    for (target, pos, tier), group in matrix.items():
        for sample, row in group.items():
            pairs.add((sample, target))
            eligible[sample, target, tier] += row["local_flag"] != "insufficient"
            if row["cohort_flag"] == "sample_enriched":
                candidates.add((sample, target, pos, row["ref"], row["top_base"]))
    consistent, review, summaries = [], [], []
    for s, t, i, ref, alt in sorted(candidates):
        result = dict(sample=s, target=t, pos=i, ref=ref, alt=alt, change=f"{ref}{i}{alt}",
                      directional=int(ref+alt in ("CT","GA")))
        for tier in TIERS:
            detail = describe(matrix[t, i, tier], s, alt)
            result.update({tier+"_"+k:v for k, v in detail.items()})
        agreed = all(result[tier+"_flag"] == "sample_enriched" for tier in TIERS)
        result["concordant"] = int(agreed)
        (consistent if agreed else review).append(result)
    marks = defaultdict(list)
    for item in [*consistent, *review]:
        marks[item["sample"], item["target"], item["concordant"]].append(item["change"])
    for s, t in sorted(pairs, key=lambda pair: (pair[0], len(pair[1]), pair[1])):
        summaries.append(dict(sample=s, target=t, dual_evaluable=eligible[s,t,"dual"],
            supported_evaluable=eligible[s,t,"supported"], concordant=len(marks[s,t,1]),
            changes=",".join(marks[s,t,1]), review_only=",".join(marks[s,t,0])))
    return consistent, review, summaries


def tables(matrix):
    consistent, review, summaries = compare(matrix)
    yield "sample_specific_sites.tsv", COLUMNS, consistent
    yield "sample_specific_review.tsv", COLUMNS, review
    yield "sample_specific_by_sample.tsv", BY_SAMPLE, summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    data = list(tables(load_sites(args.sites)))
    args.output_dir.mkdir(parents=True, exist_ok=False)
    for name, fields, rows in data:
        with (args.output_dir/name).open("x", newline="") as f:
            writer = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
