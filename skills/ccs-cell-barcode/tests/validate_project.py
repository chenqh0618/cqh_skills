#!/usr/bin/env python3
"""Optional bounded HMF10 validation against an archive; writes only work-dir.

Run with the same Python/tools as the workflow. No archive data are bundled.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import fastq_records, read_fasta, reverse_complement


def read_table(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(config_path):
    with open(config_path.parent / (config_path.stem + ".log"), "w") as log:
        subprocess.run([sys.executable, "-B", str(ROOT / "scripts/ccs_cell_barcode.py"),
                        "--config", str(config_path)], stdout=log, stderr=subprocess.STDOUT, check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--project", required=True)
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--tool-dir", required=True)
    args = ap.parse_args()
    project, work, tools = Path(args.project).resolve(), Path(args.work_dir).resolve(), Path(args.tool_dir).resolve()
    work.mkdir(parents=True, exist_ok=False)
    res = project / "parse_barcode_v3/res"
    reference = res / "ref/ref.fa"
    tags = res / "ref/sample_barcodes.fa"
    # Entire cell groups, not a prefix sampling of their reads.
    cells = {"AAACACCTGTGAGGGT", "AAACAGATGTCGTAGT"}
    wrong_sample_cell = "AAACACGCTAGATAGT"
    selected = cells | {wrong_sample_cell}
    rows = [r for r in read_table(res / "03_cellBC/Ctrl6_cellBC_umi.tab") if r["cellbc"] in selected]
    expected = {r["seq"]: r for r in rows}
    assert len(expected) == len(rows) and expected
    whitelist_ids = {f"Ctrl6_{reverse_complement(c)}" for c in cells}
    actual_whitelist = set((res / "ref/cell_whitelist").read_text().splitlines())
    assert whitelist_ids <= actual_whitelist
    wrong_id = f"CS6_{reverse_complement(wrong_sample_cell)}"
    assert wrong_id in actual_whitelist
    assert f"Ctrl6_{reverse_complement(wrong_sample_cell)}" not in actual_whitelist
    (work / "cells.txt").write_text("\n".join(sorted(whitelist_ids | {wrong_id})) + "\n")
    copied = set()
    with open(work / "complete_groups.fastq", "w") as handle:
        for name, seq, qual in fastq_records(res / "02_sampleSplit/samples/Ctrl6.fq"):
            if name in expected:
                handle.write(f"@{name}\n{seq}\n+\n{qual}\n")
                copied.add(name)
    assert copied == set(expected), "Selected complete cell groups absent from saved CCS FASTQ"
    base = {"reference": {"fasta": str(reference), "target": "HMF10"}, "threads": 2,
            "tools": {t: str(tools / t) for t in ("pbmm2", "seqkit")}}
    config = {**base, "inputs": [{"id": "ctrl6", "path": "complete_groups.fastq", "sample": "Ctrl6"}],
              "whitelist": "cells.txt", "sample_tags": None, "output_dir": "groups_result"}
    (work / "groups.json").write_text(json.dumps(config, indent=2))
    run(work / "groups.json")
    mapping = read_table(work / "groups_result/read_cell_map.tsv.gz")
    expected_matched = {k for k, v in expected.items() if v["cellbc"] in cells}
    assert {r["read_id"] for r in mapping} == expected_matched
    audit = read_table(work / "groups_result/matching_audit.tsv.gz")
    rejected = [r for r in audit if r["reason"] == "not_in_sample_whitelist"]
    assert len(rejected) == len(expected) - len(expected_matched)
    for row in mapping:
        old = expected[row["read_id"]]
        assert row["cell_barcode_raw"] == old["cellbc"] and row["umi"] == old["umi"]
        assert row["cell_key"] == f"Ctrl6_{reverse_complement(old['cellbc'])}"
    old_umi = {(reverse_complement(r["cell"]), r["umi"]): int(r["n_reads"])
               for r in read_table(res / "05_umiConsensus/Ctrl6/umi_stats.tsv") if r["cell"] in cells}
    new_umi = {(r["cell_key"].removeprefix("Ctrl6_"), r["umi"]): int(r["n_reads"])
               for r in read_table(work / "groups_result/umi_stats.tsv.gz")}
    assert old_umi == new_umi
    old_vars = {(f"Ctrl6_{reverse_complement(r['cell'])}", int(r["pos"]), r["ref"], r["alt"], r["type"])
                for r in read_table(res / "results/07_mutation/Ctrl6/cell_variants_all.tsv") if r["cell"] in cells}
    new_vars = {(r["cell_key"], int(r["pos"]), r["ref"], r["alt"], r["type"])
                for r in read_table(work / "groups_result/cell_variants.tsv.gz") if r["accepted"] == "True"}
    # A separate genuine raw-CCS BAM test covers mixed samples and original orientations.
    import pysam
    raw_source = res / "data/raw_ccs.bam"
    n_raw = 0
    with pysam.AlignmentFile(raw_source, "rb", check_sq=False) as source, \
            pysam.AlignmentFile(work / "raw_1000.bam", "wb", template=source) as dest:
        for aln in source.fetch(until_eof=True):
            dest.write(aln)
            n_raw += 1
            if n_raw == 1000:
                break
    raw_cfg = {**base, "inputs": [{"id": "raw", "path": "raw_1000.bam", "sample": None}],
               "whitelist": str(res / "ref/cell_whitelist"), "sample_tags": str(tags),
               "output_dir": "raw_result", "filters": {"min_read_length": 700, "max_read_length": 1600,
                                                           "min_aligned_bases": 700}}
    (work / "raw.json").write_text(json.dumps(raw_cfg, indent=2))
    run(work / "raw.json")
    summary = {
        "complete_groups": {"input_reads": len(expected), "matched_reads": len(mapping),
                            "cross_sample_rejected": len(rejected), "cells": len(cells), "umis": len(new_umi),
                            "identity_matches_archive": True, "umi_counts_match_archive": True,
                            "old_variants": len(old_vars), "new_variants": len(new_vars),
                            "added_variants": sorted(new_vars - old_vars), "removed_variants": sorted(old_vars - new_vars),
                            "source": "Archived oriented, filtered sample CCS FASTQ; complete cell groups"},
        "raw_ccs": {"sampled_records": n_raw, "source": str(raw_source),
                    "qc": json.loads((work / "raw_result/run_manifest.json").read_text())["qc"]},
        "work_dir": str(work),
    }
    (work / "validation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
