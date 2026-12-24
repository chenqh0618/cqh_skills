"""Check fast and cluster_based in a small both/all delivery with scalar counts.

Read assignments come from the BAM and cluster membership tables. This check is for pilots,
not full libraries: it keeps one sample's reads in memory. Search is checked separately.
"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import pysam

DNA = "ACGT"
DIR = {"C": "T", "G": "A"}


def check(ok, *detail):
    if not ok:
        raise ValueError(detail)


def rows(p):
    with (gzip.open(p, "rt") if p.suffix == ".gz" else p.open()) as f:
        yield from csv.DictReader(f, delimiter="\t")


def sequences(p):
    result = {}
    with gzip.open(p, "rt") as f:
        for key in f:
            check(key.startswith(">") and key.strip()[1:] not in result, p, key)
            result[key.strip()[1:]] = next(f).strip()
    return result


def project(bam, sample, target, ref, effective, min_q, only_g1):
    records = defaultdict(dict)
    with pysam.AlignmentFile(bam, "rb") as src:
        for aln in src:
            g = aln.get_tag("zg")
            if only_g1 and g != 1:
                continue
            check(aln.reference_name == target and aln.get_tag("zs") == sample, bam)
            cell = sample + "_" + aln.get_tag("CB")
            key = aln.get_tag("zk")
            seq, qual = aln.query_sequence, aln.query_qualities
            data = ["N"] * len(ref)
            for q, i in aln.get_aligned_pairs(matches_only=True):
                if i in effective and qual[q] >= min_q and seq[q] in DNA:
                    data[i] = seq[q]
            check(key not in records[cell], key)
            records[cell][key] = (aln.get_tag("UR"), g, "".join(data))
    return records


def majority(seqs):
    if len(seqs) == 1:
        return seqs[0]
    def vote(row):
        n = len(row) - row.count("N")
        return next((b for b in DNA if 2 * row.count(b) > n), "N")
    return "".join(vote(col) for col in zip(*seqs))


def calculate(units, records, params, positions, ref, stream, cell):
    sequence = ["N"] * len(ref)
    tiers = ["N"] * len(ref)
    counts = Counter()
    for i in positions:
        fields = next(stream).rstrip("\n").split("\t")
        check(fields[0] == cell and int(fields[1]) == i+1 and fields[2] == ref[i], cell, i+1, fields[:3])
        by_umi, support = defaultdict(list), defaultdict(list)
        depth = 0
        for umi, seq, ids in units:
            base = seq[i]
            depth += sum(records[k][2][i] in DNA for k in ids)
            if base in DNA:
                by_umi[umi].append(base)
                support[base].append(ids)
        differing = sum(len(set(u)) > 1 for u in by_umi.values())
        if differing:
            weights = [sum(Fraction(row.count(b), len(row)) for row in by_umi.values()) for b in DNA]
        else:
            weights = [sum(v[0] == b for v in by_umi.values()) for b in DNA]
        best = next((b for b, w in zip(DNA, weights) if 2*w > len(by_umi)), "N")
        votes = support[best]
        raw = [sum(records[k][2][i] == best for k in ids) for ids in votes]
        exact = sum(records[k][1] == 1 and records[k][2][i] == best for ids in votes for k in ids)
        independent = sum(set(row) == {best} for row in by_umi.values())
        distinct = sum(best in row for row in by_umi.values())
        largest = max(raw, default=0)
        deep = largest >= params["min_support_reads"]
        passed = len(votes) >= params["min_support_units"] or deep
        grade = ("N" if not passed else "S3" if independent >= params["strong_umis"] else
                 "S2" if independent >= params["multi_umis"] else "S1R" if deep else "S1C")
        reason = ("pass" if passed else "unobserved" if not depth else "no_unit_vote" if not by_umi else
                  "no_majority" if best == "N" else "low_support")
        sequence[i] = best if passed else "N"
        tiers[i] = grade
        result = [sequence[i], grade, reason, best, depth, len(by_umi), differing,
                  *(len(support[b]) for b in DNA), *weights, len(votes), distinct, independent, sum(raw), exact, largest]
        check(list(map(str, result)) == fields[3:], cell, i+1, result, fields[3:])
        counts["checked_sites"] += 1
        counts["mixed_votes"] += bool(differing)
        counts["confident"] += grade in ("S2", "S3")
    return "".join(sequence), tiers, counts


def verify_pair(job):
    folder, sample, target, source, q, cfg = job
    ref = "".join((source / "sample_reference.fasta").read_text().splitlines()[1:])
    effective = set()
    for line in (source / "effective_regions.bed").read_text().splitlines():
        key, lo, hi = line.split("\t")
        check(key == target, key)
        effective.update(range(int(lo), int(hi)))
    coords = sorted(effective)
    cg = [i for i in coords if ref[i] in DIR]
    records = project(source / "matched.bam", sample, target, ref, effective, q, cfg["match_grade"] == "G1")
    expected_keys = {r["cell_key"] for r in rows(source / "cell_stats.tsv.gz")}
    params = cfg["thresholds"]
    cutoff = len(coords) * Fraction(str(params["coverage"]))
    counts = Counter()
    both, strong_sites = {}, {"fast": {}, "cluster_based": {}}
    for method in ("fast", "cluster_based"):
        d = folder / method
        members = defaultdict(lambda: defaultdict(list))
        groups = {}
        if method == "cluster_based":
            seen = set()
            for r in rows(d / "read_clusters.tsv.gz"):
                cell, key = r["cell_key"], r["read_key"]
                umi, grade, _ = records[cell][key]
                check(umi == r["umi"] and grade == int(r["grade"]) and key not in seen, cell, key)
                seen.add(key)
                members[cell][umi + "." + r["cluster"]].append(key)
            check(len(seen) == sum(map(len, records.values())), d)
            for r in rows(d / "top_candidates.tsv.gz"):
                if r["selected"] == "1":
                    check(r["cell_key"] not in groups, "multiple selections")
                    groups[r["cell_key"]] = set(r["umi_cluster_members"].split(","))
        else:
            for cell, data in records.items():
                for key, (umi, grade, seq) in data.items():
                    members[cell][umi].append(key)
        units = defaultdict(list)
        uv = "umi_clusters" if method == "cluster_based" else "umi_consensus"
        for r in rows(d / (uv + ".tsv.gz")):
            cell, umi = r["cell_key"], r["umi"]
            token = umi + "." + r["cluster"] if method == "cluster_based" else umi
            keys = members[cell].pop(token)
            seq = majority([records[cell][k][2] for k in keys])
            check(seq == r["sequence"] and len(keys) == int(r["reads"]), d, cell, token)
            if method == "fast" or token in groups.get(cell, ()):
                units[cell].append((umi, seq, keys))
            counts[uv] += 1
        check(not any(members.values()), "Unaccounted first-level units")
        fasta = {kind: sequences(d / ("cell_consensus" + kind + ".fasta.gz"))
                 for kind in ("", ".multi_umi", ".strong")}
        both[method] = dict(fasta[""])
        events = {(r["cell_key"], int(r["pos"])): (r["base"], r["tier"]) for r in rows(d / "cell_variants.tsv.gz")}
        codes = {r["cell_key"]: r["code"] for r in rows(d / "cell_lineage.tsv.gz")}
        snvs, sbs, opportunities = 0, 0, 0
        seen = set()
        with gzip.open(d / "cell_site_evidence.tsv.gz", "rt") as sites:
            next(sites)
            for r in rows(d / "cell_stats.tsv.gz"):
                cell = r["cell_key"]
                check(cell not in seen, "Repeated cell", cell)
                seen.add(cell)
                if cell not in units:
                    check(r["confidence"] == "Fail" and r["n_snvs"] == "NA" and
                          (cell not in records or r["status"] == "tied_largest"), d, cell)
                    continue
                seq, tiers, tally = calculate(units[cell], records[cell], params, coords, ref, sites, cell)
                counts.update(tally)
                valid = sum(b in DNA for b in seq)
                if not valid:
                    check(r["confidence"] == "Fail" and r["n_snvs"] == "NA", d, cell)
                    continue
                strong = tiers.count("S3")
                strong_sites[method][cell] = bytes(t == "S3" for t in tiers)
                multi = strong + tiers.count("S2")
                grade = "A" if strong >= cutoff else "B" if multi >= cutoff else "C" if valid >= cutoff else "D"
                check(grade == r["confidence"] and fasta[""].pop(cell) == seq, d, cell)
                counts[method] += 1
                for tier, threshold, include in ((".strong", strong, {"S3"}), (".multi_umi", multi, {"S2", "S3"})):
                    if threshold >= cutoff:
                        expected = "".join(b if t in include else "N" for b, t in zip(seq, tiers))
                        check(fasta[tier].pop(cell) == expected, cell, tier)
                code = "".join("0" if seq[i] == ref[i] else "1" if seq[i] == DIR[ref[i]] else "N" for i in cg)
                check(codes.pop(cell) == code and code.count("1") == int(r["n_lineage"]), d, cell)
                local = 0
                for i, b in enumerate(seq):
                    if b not in DNA:
                        continue
                    inside = i-1 in effective and i+1 in effective
                    opportunities += 3 * inside
                    if b != ref[i]:
                        local += 1
                        snvs += 1
                        sbs += inside
                        check(events.pop((cell,i+1)) == (b,tiers[i]), cell, i+1)
                check(int(r["n_snvs"]) == local, cell)
            check(not next(sites, None), "Unexpected extra site rows", d)
        check(seen == expected_keys and not any(fasta.values()) and not codes and not events, d)
        spectrum = [r for r in rows(d / "spectrum.tsv") if r["confidence"] == "all"]
        for scheme in ("SNV6", "SNV12", "SBS96"):
            check(sum(int(r["events"]) for r in spectrum if r["scheme"] == scheme) == snvs, d, scheme)
        good = [r for r in spectrum if r["scheme"] == "SBS96" and r["substitution"] != "unclassified"]
        check(sum(int(r["events"]) for r in good) == sbs and
              sum(int(r["opportunities"]) for r in good) == opportunities, d, "SBS96")
        counts["snvs"] += snvs
    first, second = both.values()
    comparison = json.loads((folder / "method_comparison.json").read_text())
    multi = cfg["method"] == "all"
    if multi:
        comparison, = [r for r in comparison if (r["method_a"], r["method_b"]) == ("fast", "cluster_based")]
    conflicts = common = directional = joint = both_s3 = direct_s3 = 0
    expected_conflicts = {}
    for cell in first.keys() & second.keys():
        for i, (a,b) in enumerate(zip(first[cell], second[cell])):
            if a in DNA and b in DNA:
                common += 1
                conflicts += a != b
                directed = a != b and ref[i] in DIR and {a,b} == {ref[i],DIR[ref[i]]}
                directional += directed
                confident = strong_sites["fast"][cell][i] and strong_sites["cluster_based"][cell][i]
                joint += confident
                both_s3 += confident and a != b
                direct_s3 += confident and directed
                if a != b:
                    expected_conflicts[cell, i+1] = (a, b, int(directed), int(confident))
    for row in rows(folder / "discordant_sites.tsv.gz"):
        if multi and (row["method_a"], row["method_b"]) != ("fast", "cluster_based"):
            continue
        expected = expected_conflicts.pop((row["cell_key"], int(row["pos"])))
        check(expected == (row["a_base" if multi else "fast_base"], row["b_base" if multi else "cluster_base"],
                           int(row["lineage_conflict"]),
                           int(row["joint_S3"])), folder, "discordant site")
    check(not expected_conflicts, folder, "missing discordant site")
    check((joint, both_s3, direct_s3) == tuple(comparison.get(k, 0) for k in
          ("joint_S3_bases", "joint_S3_discordant", "joint_S3_lineage_discordant")), folder, "paired S3")
    check((conflicts, common, directional) == tuple(comparison.get(k,0) for k in
          ("discordant_bases","common_bases","discordant_lineage")), folder, "paired calls")
    counts.update(common_bases=common, conflicts=conflicts, directional_conflicts=directional,
                  joint_S3=joint, both_S3_conflicts=both_s3, both_S3_lineage_conflicts=direct_s3,
                  whitelist=len(expected_keys), pairs=1)
    return counts


def verify(out, workers):
    manifest = json.loads((out / "run_manifest.json").read_text())
    check(manifest["status"] == "complete", out)
    for f in manifest["files"]:
        with (out / f["path"]).open("rb") as stream:
            check(hashlib.file_digest(stream, "sha256").hexdigest() == f["sha256"], f["path"])
    cfg = manifest["config"]
    check(cfg["method"] in ("both", "all"), "Expected both or all")
    jobs = []
    for run in map(Path, cfg["runs"]):
        info = json.loads((run / "run_manifest.json").read_text())
        for r in rows(run / "qc/recovery.tsv"):
            path = Path("samples") / r["sample"] / r["target"]
            jobs.append((out / path, r["sample"], r["target"], run / path,
                         info["config"]["filters"]["min_base_quality"], cfg))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        totals = sum(pool.map(verify_pair, jobs), Counter())
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    verify(args.output, args.workers)
