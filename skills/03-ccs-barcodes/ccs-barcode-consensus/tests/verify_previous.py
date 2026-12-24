"""Scalar replay of a small previous or all delivery, without importing the caller."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
from pathlib import Path

import pysam

from verify_pilot import DNA, check, rows, sequences


def observe(read, ref, region, min_q):
    """Independent per-read sets. Positions in memory are zero-based."""
    bases, covered, events = {}, set(), set()
    q, p = 0, read.reference_start
    seq, qual = read.query_sequence, read.query_qualities
    for op, n in read.cigartuples:
        if op in (0, 7, 8):
            for i in range(p, p + n):
                b = seq[q]
                if i in region and b in DNA and min_q <= qual[q] <= 93:
                    bases[i] = b
                    covered.add(i)
                    if b != ref[i]:
                        events.add((i, ref[i], b, "SNV"))
                q += 1
            p += n
        elif op == 1:
            extra = seq[q:q+n]
            if (p - 1 in covered and all(b in DNA for b in extra)
                    and sum(qual[q:q+n]) / n >= min_q):
                events.add((p-1, ref[p-1], ref[p-1] + extra, "INS"))
            q += n
        elif op == 2:
            missing = set(range(p, p+n))
            if p-1 in covered and missing <= region:
                covered.update(missing)
                events.add((p-1, ref[p-1:p+n], ref[p-1], "DEL"))
            p += n
        elif op == 3:
            p += n
        elif op == 4:
            q += n
        else:
            check(op in (5, 6), read.query_name, op)
    return covered, events, bases


def render(ref, coverage, events):
    """Check each pair of affected-position sets rather than using a sorted sweep."""
    deleted = {e: set(range(e[0]+1, e[0]+len(e[1]))) for e in events}
    bad = set()
    for j, a in enumerate(events):
        for b in events[j+1:]:
            if ((a[0], a[3]) == (b[0], b[3]) or deleted[a] & deleted[b]
                    or a[0] in deleted[b] or b[0] in deleted[a]):
                bad.update((a, b))
    aligned, after = [b if i in coverage else "N" for i, b in enumerate(ref)], {}
    for e in events:
        i, _, alt, kind = e
        if e in bad:
            continue
        if kind == "SNV":
            aligned[i] = alt
        elif kind == "INS":
            after[i] = alt[1:]
        else:
            for k in deleted[e]:
                aligned[k] = "-"
    for e in bad:
        for k in deleted[e] or {e[0]}:
            aligned[k] = "N"
    molecule = "".join(b + after.get(i, "") for i, b in enumerate(aligned)).replace("-", "")
    return "".join(aligned), molecule, bad


def replay(items, ref, directions, rules, ledger, key, umi=None):
    depth, support, strong = Counter(), Counter(), Counter()
    for coverage, events, n in items:
        depth.update(coverage)
        support.update(events)
        if n >= rules["strong_umi_min_reads"]:
            strong.update(events)
    accepted, recorded = [], set()
    for event in sorted(support):
        i, base, alt, kind = event
        direct = directions.get(i) == alt and kind == "SNV"
        n = support[event]
        weight = Fraction(str(rules["lineage_weight"])) if direct else 1
        threshold = Fraction(str(rules["lineage_min_frac" if direct else "other_min_frac"]))
        ratio = Fraction(n * weight) / (n * weight + depth[i] - n)
        confident = umi is not None or strong[event] > 0 or n >= rules["weak_min_umis"]
        passed = ratio >= threshold and confident
        if passed:
            accepted.append(event)
        r = next(ledger)
        check((r["cell_key"], r.get("umi"), int(r["pos"]), r["ref"], r["alt"], r["type"]) ==
              (key, umi, i+1, base, alt, kind), "event drift", key, umi, event)
        for name, expected in dict(directional=direct, n_cover=depth[i], n_support=n, strong_support=strong[event],
                                   weight=weight, min_fraction=threshold, weighted_fraction=ratio,
                                   passes_vote=ratio >= threshold, passes_confidence=confident, accepted=passed).items():
            check(float(r[name]) == float(expected), key, umi, event, name)
        if int(r["conflict"]):
            recorded.add(event)
    aligned, molecule, bad = render(ref, depth, accepted)
    check(bad == recorded, "conflicts", key, umi)
    return depth, accepted, aligned, molecule, bad, len(support)


def verify(job):
    src, folder, q, cfg = job
    ref = "".join((src / "sample_reference.fasta").read_text().splitlines()[1:])
    region = set()
    for line in (src / "effective_regions.bed").read_text().splitlines():
        _, lo, hi = line.split("\t")
        region.update(range(int(lo), int(hi)))
    dirs = {int(r["pos"])-1: r["lineage_direction"][-1] for r in rows(src / "lineage_sites.tsv")}
    rules, limits = cfg["previous"], cfg["thresholds"]
    groups = defaultdict(lambda: defaultdict(list))
    with pysam.AlignmentFile(src / "matched.bam", "rb") as bam:
        for read in bam:
            if cfg["match_grade"] == "G1" and read.get_tag("zg") != 1:
                continue
            key = read.get_tag("zs") + "_" + read.get_tag("CB")
            groups[key][read.get_tag("UR")].append(read)
    umi_rows, uv, cv, aligned_rows, sites = (rows(folder / (f+".tsv.gz")) for f in (
        "umi_consensus", "umi_variant_votes", "cell_variant_votes", "cell_consensus.aligned", "cell_site_evidence"))
    fasta = {s: sequences(folder / ("cell_consensus" + s + ".fasta.gz"))
             for s in ("", ".molecule", ".multi_umi", ".strong")}
    codes = {r["cell_key"]: r["code"] for r in rows(folder / "cell_lineage.tsv.gz")}
    count = Counter(sample_targets=1)
    for cell in rows(folder / "cell_stats.tsv.gz"):
        key = cell["cell_key"]
        if key not in groups:
            reason = "no_eligible_reads" if int(cell["matched_reads"]) else "no_matched_reads"
            check(cell["status"] == reason and cell["confidence"] == "Fail", key, reason)
            continue
        families, direct = [], Counter()
        for umi, reads in sorted(groups.pop(key).items()):
            seen = set()
            def records():
                for read in reads:
                    cov, events, bases = observe(read, ref, region, q)
                    seen.update(bases.items())
                    yield cov, events, 1
            depth, events, aligned, _, bad, n = replay(records(), ref, dirs, rules, uv, key, umi)
            u = next(umi_rows)
            intervals = json.loads(u["coverage_0based"])
            check({i for a, b in intervals for i in range(a, b)} == set(depth), key, umi, "coverage")
            check((u["cell_key"], u["umi"], int(u["reads"]), u["sequence"], int(u["n_accepted_variants"]),
                   int(u["n_conflicting_variants"])) ==
                  (key, umi, len(reads), aligned.replace("-", "N"), len(events), len(bad)), key, umi)
            direct.update((i, b) for i, b in seen if aligned[i] == b)
            families.append((set(depth), events, len(reads)))
            count.update(reads=len(reads), umis=1, umi_votes=n)
        depth, accepted, aligned, molecule, bad, n = replay(families, ref, dirs, rules, cv, key)
        limit = Fraction(str(rules["min_covered_frac"])) * len(region)
        status = ("no_effective_sites" if not region else "no_coverage" if not depth else "ambiguous" if bad
                  else "low_coverage" if len(depth) < limit else "pass")
        row = next(aligned_rows)
        check((row["cell_key"], row["status"], row["aligned_sequence"]) == (key, status, aligned), key)
        check((cell["status"], int(cell["covered_bases"]), int(cell["n_accepted_variants"]),
               int(cell["n_conflicting_variants"])) == (status, len(depth), len(accepted), len(bad)), key)
        count.update(cell_votes=n, checked_sites=len(region), matched_targets=1)
        count[status] += 1
        seq = aligned.replace("-", "N")
        for i in sorted(region):
            r = next(sites)
            check((r["cell_key"], int(r["pos"]), r["base"], int(r["voting_umis"]), int(r["independent_umis"])) ==
                  (key, i+1, seq[i], depth[i], direct[i,seq[i]]), key, i+1, "site")
        if status != "pass":
            check(cell["confidence"] == "Fail" and cell["n_snvs"] == "NA", key)
            continue
        code = "".join("0" if seq[i] == ref[i] else "1" if seq[i] == alt else "N" for i, alt in dirs.items())
        check(codes.pop(key) == code and code.count("1") == int(cell["n_lineage"]), key, "lineage")
        check(fasta[""].pop(key) == seq and fasta[".molecule"].pop(key) == molecule, key, "sequence")
        count.update("pass_" + e[3] for e in accepted)
        count["pass_lineage"] += code.count("1")
        limit = Fraction(str(limits["coverage"])) * len(region)
        grade = "C" if len(seq)-seq.count("N") >= limit else "D"
        for suffix, name, tier in ((".multi_umi", "multi_umis", "B"), (".strong", "strong_umis", "A")):
            mask = "".join(b if direct[i,b] >= limits[name] else "N" for i,b in enumerate(seq))
            if len(mask)-mask.count("N") >= limit:
                check(fasta[suffix].pop(key) == mask, key, suffix)
                grade = tier
        check(grade == cell["confidence"], key, "grade")
    check(not groups and not codes and not any(fasta.values()), folder, "extra records")
    check(all(next(it, None) is None for it in (umi_rows, uv, cv, aligned_rows, sites)), folder, "extra rows")
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    manifest = json.loads((args.output / "run_manifest.json").read_text())
    cfg = manifest["config"]
    check(manifest["status"] == "complete" and cfg["method"] in ("previous","all"), "Expected previous or all")
    jobs = []
    for lib in map(Path, cfg["runs"]):
        q = json.loads((lib / "run_manifest.json").read_text())["config"]["filters"]["min_base_quality"]
        for r in rows(lib / "qc/recovery.tsv"):
            sub = Path("samples") / r["sample"] / r["target"]
            jobs.append((lib / sub, args.output / sub / "previous", q, cfg))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        print(json.dumps(sum(pool.map(verify, jobs), Counter()), indent=2))
