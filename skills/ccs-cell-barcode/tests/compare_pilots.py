"""Compare small independent runs to the retained baseline; optionally replay its aligned BAM."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ccs_cell_barcode import inspect_inputs, load_config
from evidence_parallel import extract


ORDERED = ("cell_consensus.fasta.gz", "cell_consensus.aligned.tsv.gz", "umi_stats.tsv.gz",
           "umi_variants.tsv.gz", "cell_variants.tsv.gz", "cell_stats.tsv", "qc_summary.tsv")
PER_READ = ("matched_reads.fastq.gz", "read_cell_map.tsv.gz", "alignment_audit.tsv.gz", "matching_audit.tsv.gz")


def content(path):
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


def records(name, data):
    lines = data.splitlines(keepends=True)
    if name.endswith(".fastq.gz"):
        if len(lines) % 4:
            raise ValueError("Truncated FASTQ")
        return sorted(b"".join(lines[i:i + 4]) for i in range(0, len(lines), 4))
    return lines[:1] + sorted(lines[1:])


def compare(baseline, config, replay):
    cfg = load_config(config)
    reference, _, _ = inspect_inputs(cfg, require_tools=False)
    out = Path(cfg["output_dir"])
    run = json.loads((out / "state/run.json").read_text())
    if run["scratch_state"] != "cleaned" or Path(cfg["work_dir"]).exists():
        raise ValueError(f"Scratch still present: {out}")
    manifest = json.loads((out / "run_manifest.json").read_text())
    if manifest["qc"] != json.loads((baseline / "run_manifest.json").read_text())["qc"]:
        raise ValueError(f"Different QC counts: {out}")
    result = {"primary_reads": manifest["qc"]["alignment"]["primary_reads"],
              "matched_reads": manifest["qc"]["matching"].get("matched", 0),
              "scratch_bytes_before_cleanup": run["scratch_file_bytes_before_cleanup"],
              "scratch_bytes_after_cleanup": 0, "content_sha256": {}, "order_only": []}
    for name in ORDERED + PER_READ:
        old, new = content(baseline / name), content(out / name)
        if old != new:
            if name not in PER_READ or records(name, old) != records(name, new):
                raise ValueError(f"Different record content: {out / name}")
            result["order_only"].append(name)
        result["content_sha256"][name] = hashlib.sha256(new).hexdigest()
    if replay:
        import pysam
        # Establish whether observed differences are confined to ties in coordinate sorting.
        positions = {}
        for item in cfg["inputs"]:
            with pysam.AlignmentFile(str(baseline / "work" / (item["id"] + ".aligned.bam")), "rb") as bam:
                for read in bam:
                    if not read.is_secondary and not read.is_supplementary:
                        positions[item["id"], read.query_name] = (read.reference_id, read.reference_start)
        def coordinates(path):
            with gzip.open(path / "alignment_audit.tsv.gz", "rt") as handle:
                return [positions[row["input_id"], row["read_id"]] for row in csv.DictReader(handle, delimiter="\t")]
        if coordinates(out) != coordinates(baseline):
            raise ValueError(f"Reordered distinct coordinates: {out}")
        with tempfile.TemporaryDirectory(dir=cfg["scratch_root"], prefix="pilot-replay-") as tmp, \
             tempfile.TemporaryDirectory(dir=out.parent, prefix="pilot-audit-") as tmp_out:
            work = Path(tmp)
            replay_out = Path(tmp_out)
            (replay_out / "state").mkdir(parents=True)
            for item in cfg["inputs"]:
                name = item["id"] + ".aligned.bam"
                (work / name).symlink_to(baseline / "work" / name)
            extract({**cfg, "work_dir": str(work), "output_dir": str(replay_out)}, reference, run["signature"])
            for name in ("normalized.fastq.gz", "heads.fastq.gz", "alignment_audit.tsv.gz"):
                old = baseline / name if name.startswith("alignment") else baseline / "work" / name
                new = replay_out / name if name.startswith("alignment") else work / name
                if content(old) != content(new):
                    raise ValueError(f"Fixed-BAM replay differs: {name}")
        result["fixed_bam_extraction_identical"] = True
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", type=Path, required=True)
    parser.add_argument("--baseline-root", type=Path, required=True,
                        help="Baseline run folders named after each config stem")
    parser.add_argument("--replay-aligned-bam", action="store_true")
    args = parser.parse_args()
    results = {}
    for entry in json.loads(args.batch.read_text())["configs"]:
        config = (args.batch.parent / entry).resolve()
        results[config.stem] = compare(args.baseline_root.resolve() / config.stem, config, args.replay_aligned_bam)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
