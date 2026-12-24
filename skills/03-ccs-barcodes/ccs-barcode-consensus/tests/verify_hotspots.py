"""Optional pilot-scale check of every denominator in the offline hotspot explorer."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
import json
from pathlib import Path

from verify_pilot import DIR, check, rows, project, sequences


def verify(job):
    folder, src, sample, target, min_q, g1, methods = job
    reference = "".join((folder / "sample_reference.fasta").read_text().splitlines()[1:])
    effective = set()
    for line in (folder / "effective_regions.bed").read_text().splitlines():
        chrom, start, end = line.split("\t")
        effective.update(range(int(start), int(end)))
    records = project(src / "matched.bam", sample, target, reference, effective, min_q, g1)
    fasta = {m: sequences(folder / m / "cell_consensus.fasta.gz") for m in methods}
    shared = set.intersection(*(set(d) for d in fasta.values()))
    counted = 0
    for m in methods:
        d = folder / m
        layers = {"read": [(cell, x[2]) for cell, reads in records.items() for x in reads.values()],
                  "cell": list(fasta[m].items())}
        for label, file in [("umi","umi_consensus"), ("umi_cluster","umi_clusters")]:
            if m != "cluster_based" and label == "umi_cluster":
                continue
            layers[label] = [(r["cell_key"], r["sequence"]) for r in rows(d / (file + ".tsv.gz"))]
        scopes = {"all": set(records), "pass": set(fasta[m]), "shared_pass": shared}
        if len(methods) == 1:
            del scopes["shared_pass"]
        expected = {(scope, layer) for scope in scopes for layer in layers}
        for (scope, layer), sites in groupby(rows(d / "hotspots.tsv.gz"), lambda r: (r["scope"], r["level"])):
            expected.remove((scope, layer))
            strings = [seq for key, seq in layers[layer] if key in scopes[scope]]
            iterator = zip(*strings) if strings else iter([()] * len(reference))
            for i, (row, bases) in enumerate(zip(sites, iterator, strict=True)):
                called = len(bases)-bases.count("N")
                snvs = called-bases.count(reference[i]) if reference[i] != "N" else 0
                direction = bases.count(DIR.get(reference[i], "-"))
                check(tuple(int(row[k]) for k in ("pos", "units", "covered", "nonref", "directional")) ==
                      (i+1, len(strings), called, snvs, direction), d, scope, layer, i+1)
                check(row["nonref_frequency"] == (str(snvs/called) if called else "NA") and
                      row["directional_frequency"] == (str(direction/called) if called and reference[i] in DIR else "NA"),
                      d, scope, layer, i+1, "denominator")
                counted += 1
        check(not expected, "Missing scope/level rows", d, expected)
    return counted


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    cfg = json.loads((args.output / "config.resolved.json").read_text())
    methods = json.loads((args.output / "validation.json").read_text())["methods"]
    jobs = []
    for run in map(Path, cfg["runs"]):
        info = json.loads((run / "run_manifest.json").read_text())
        for row in rows(run / "qc/recovery.tsv"):
            sub = Path("samples") / row["sample"] / row["target"]
            jobs.append((args.output/sub, run/sub, row["sample"], row["target"],
                         info["config"]["filters"]["min_base_quality"], cfg["match_grade"] == "G1", methods))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        print(json.dumps({"hotspot_rows": sum(pool.map(verify, jobs)), "sample_targets": len(jobs)}))
