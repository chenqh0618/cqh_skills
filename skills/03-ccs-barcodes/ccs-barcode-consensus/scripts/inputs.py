"""Read the published ccs-barcode-reads interface. Never consult its raw inputs."""
from collections import Counter
from dataclasses import dataclass
import math
import os
from pathlib import Path
import re
import sys
import tempfile

import pysam

from ballots import Reference, span
from consensus import DEFAULTS
from previous import PREVIOUS_DEFAULTS
from storage import check, digest, load, rows

ROOT = Path(__file__).resolve().parents[1]
PAIR_FILES = ("matched.bam matched.bam.bai read_metadata.tsv.gz umi_stats.tsv.gz cell_stats.tsv.gz "
              "raw_reference.fasta sample_reference.fasta effective_regions.bed lineage_sites.tsv "
              "site_statistics.tsv.gz summary.json").split()
LIB_FILES = ["qc/recovery.tsv", "qc/raw_qc.tsv", "qc/flow.tsv"]
METHODS = ("fast", "cluster_based", "previous")
COMBINED = {"both": ("fast", "cluster_based"), "all": METHODS}


def name(x):
    check(isinstance(x, str) and re.fullmatch(r"[A-Za-z0-9_.-]+", x) and x not in (".", ".."),
          "Unsafe or empty identifier:", x)
    return x


def config(path):
    path = Path(path).resolve()
    cfg = load(path)
    allowed = {"runs", "output_dir", "scratch_root", "method", "match_grade", "workers", "run_label",
               "annotations", "thresholds", "previous", "family_memory_limit"}
    check(isinstance(cfg, dict) and set(cfg) <= allowed, "Unknown configuration setting(s):",
          sorted(set(cfg) - allowed) if isinstance(cfg, dict) else path)

    def resolve(s):
        check(isinstance(s, str) and s, "Expected a nonempty path")
        return (path.parent / Path(s).expanduser()).resolve()

    check(isinstance(cfg.get("runs"), list) and cfg["runs"], "runs must list library output directories")
    check(isinstance(cfg.setdefault("run_label", ""), str), "run_label must be text")
    cfg["runs"] = [str(resolve(s)) for s in cfg["runs"]]
    check(len(set(cfg["runs"])) == len(cfg["runs"]), "Repeated library directory")
    check(isinstance(cfg.get("output_dir"), str) and cfg["output_dir"] and
          not (path.parent / Path(cfg["output_dir"]).expanduser()).is_symlink(), "Invalid output_dir")
    out = resolve(cfg["output_dir"])
    cfg["output_dir"] = str(out)
    check(not path.is_relative_to(out), "Keep the config outside output_dir")
    scratch = resolve(cfg["scratch_root"] if "scratch_root" in cfg else tempfile.gettempdir())
    check(scratch.is_dir() and os.access(scratch, os.X_OK | os.W_OK) and not scratch.is_relative_to(out),
          "Use a writable scratch_root outside output_dir:", scratch)
    cfg["scratch_root"] = str(scratch)
    for run in map(Path, cfg["runs"]):
        check(not out.is_relative_to(run) and not run.is_relative_to(out) and not scratch.is_relative_to(run),
              "Inputs must not overlap output or contain scratch_root:", run)
    if cfg.get("annotations") is not None:
        ann = resolve(cfg["annotations"])
        check(ann.is_file() and not ann.is_relative_to(out), "Invalid annotation TSV:", ann)
        cfg["annotations"] = str(ann)
    cfg.setdefault("annotations", None)
    check(cfg.setdefault("method", "fast") in (*METHODS, *COMBINED),
          "Use fast, cluster_based, previous, both or all")
    check(cfg.setdefault("match_grade", "all") in ("all", "G1"), "Use match_grade all or G1")
    for key, default in (("workers", 2), ("family_memory_limit", 4096)):
        check(type(cfg.setdefault(key, default)) is int and cfg[key] >= 1, "Invalid", key)
    thresholds = cfg.get("thresholds", {})
    check(isinstance(thresholds, dict) and set(thresholds) <= set(DEFAULTS), "Unknown threshold", thresholds)
    opts = cfg["thresholds"] = {**DEFAULTS, **thresholds}
    for k, v in opts.items():
        if type(DEFAULTS[k]) is int:
            check(type(v) is int and v >= 1, "Invalid integer threshold", k)
        else:
            check(type(v) in (int, float) and math.isfinite(v) and 0 < v <= 1, "Invalid fraction", k)
    check(opts["marker_fraction"] <= 0.5 and opts["min_support_units"] >= 2
          and 2 <= opts["multi_umis"] < opts["strong_umis"], "Invalid marker or UMI thresholds")
    previous = cfg.get("previous", {})
    check(isinstance(previous, dict) and set(previous) <= set(PREVIOUS_DEFAULTS),
          "Unknown previous setting", previous)
    previous = cfg["previous"] = {**PREVIOUS_DEFAULTS, **previous}
    for k, v in previous.items():
        if k in ("strong_umi_min_reads", "weak_min_umis"):
            check(type(v) is int and v >= 1, "Invalid previous integer", k)
        else:
            check(type(v) in (int, float) and math.isfinite(v) and v > 0
                  and (k == "lineage_weight" or v <= 1), "Invalid previous parameter", k)
    return cfg


def methods(cfg):
    return COMBINED.get(cfg["method"], (cfg["method"],))


@dataclass(frozen=True)
class Pair:
    root: Path
    library: str
    sample: str
    target: str
    min_q: int
    umi_length: int
    cell_length: int

    @property
    def subdir(self):
        return Path("samples") / self.sample / self.target

    @property
    def source(self):
        return self.root / self.subdir


def records(root, manifest):
    source_root = Path(manifest["config"]["output_dir"])
    book = {}
    for item in manifest["files"]:
        relative = Path(item["path"]).relative_to(source_root)
        check(".." not in relative.parts and relative not in book, "Bad file identity", relative)
        book[relative] = item
    return book


def check_files(root, book, paths, full):
    for key in paths:
        path = root / key
        item = book.get(Path(key))
        check(item and path.is_file() and path.stat().st_size == item["bytes"], "Missing or changed delivery:", path)
        if full or item["bytes"] <= 131072:
            check(digest(path) == item["sha256"], "Upstream SHA256 mismatch:", path)


def fasta(path, target):
    lines = path.read_text().splitlines()
    check(lines and lines[0] == ">" + target and len(lines) > 1, "FASTA target mismatch:", path)
    return "".join(lines[1:])


def reference(pair):
    d = pair.source
    raw = fasta(d / "raw_reference.fasta", pair.target)
    seq = fasta(d / "sample_reference.fasta", pair.target)
    check(len(raw) == len(seq) and not set(raw) - set("ACGTN"), "Reference length/alphabet mismatch:", d)
    last = region = 0
    for line in (d / "effective_regions.bed").read_text().splitlines():
        chrom, lo, hi = line.split("\t")
        lo, hi = int(lo), int(hi)
        check(chrom == pair.target and last <= lo < hi <= len(raw), "Invalid BED interval:", d, line)
        region |= span(lo, hi)
        last = hi
    ref = Reference(seq, region)
    check(not (region & ~sum(Reference(raw, 0).masks)), "Ambiguous raw base in effective BED", d)
    lineage = list(rows(d / "lineage_sites.tsv"))
    check([int(r["pos"]) - 1 for r in lineage] == list(ref.lineage), "Lineage positions mismatch:", d)
    for r, i in zip(lineage, ref.lineage):
        check((r["sample"], r["target"], r["raw_ref"], r["sample_ref"], r["lineage_direction"]) ==
              (pair.sample, pair.target, raw[i], seq[i], "C>T" if seq[i] == "C" else "G>A"),
              "Lineage REF/ALT mismatch:", d, i + 1)
    summary = load(d / "summary.json")
    check((summary["sample"], summary["target"], summary["effective_bases"], summary["lineage_sites"]) ==
          (pair.sample, pair.target, ref.size, len(lineage)), "Sample or effective region mismatch:", d)
    check(summary["substitutions"] == sum(a != b for a, b in zip(raw, seq)), "Incorrect sample reference:", d)
    return raw, ref, summary


def validate_sites(pair, raw, ref):
    count = 0
    for count, row in enumerate(rows(pair.source / "site_statistics.tsv.gz"), 1):
        i = count - 1
        check(i < ref.length and (row["sample"], row["target"], int(row["pos"]), row["raw_ref"],
              row["sample_ref"], int(row["effective"])) ==
              (pair.sample, pair.target, count, raw[i], ref.seq[i], ref.region >> i & 1),
              "Site table disagrees with FASTA or BED:", pair.source, count)
        check(raw[i] == ref.seq[i] or (row["reason"] == "replaced" and ref.region >> i & 1),
              "Unexpected reference substitution", pair.source, count)
    check(count == ref.length, "Incomplete coordinate table", pair.source)


def inspect(cfg, full=False):
    pairs, libraries, known, provenance = [], set(), set(), []
    for path in cfg["runs"]:
        root = Path(path)
        manifest = load(root / "run_manifest.json")
        check(manifest.get("status") == "complete" and manifest.get("scratch_state") == "cleaned",
              "Incomplete ccs-barcode-reads run:", path)
        source = manifest["config"]
        library, target = name(source["library"]), name(source["reference"]["target"])
        check(library not in libraries, "Duplicate library ID", library)
        libraries.add(library)
        q = source["filters"]["min_base_quality"]
        check(type(q) is int and 0 <= q <= 93, "Invalid upstream min_base_quality")
        ledger = records(root, manifest)
        check_files(root, ledger, LIB_FILES, full)
        found = set()
        for info in rows(root / "qc/recovery.tsv"):
            sample = name(info["sample"])
            check(info["target"] == target and (sample, target) not in known, "Repeated or wrong sample/target", sample, target)
            known.add((sample, target))
            found.add(sample)
            pair = Pair(root, library, sample, target, q, source["layout"]["umi_length"],
                        source["layout"]["cell_length"])
            check_files(root, ledger, [pair.subdir / p for p in PAIR_FILES], full)
            raw, ref, summary = reference(pair)
            for key in ("matched_reads", "exact_reads", "rescued_reads", "whitelist", "umis", "matched_cells"):
                check(int(info[key]) == summary[key], "QC counts disagree:", pair.source, key)
            with pysam.AlignmentFile(pair.source / "matched.bam", "rb", require_index=True) as bam:
                check(bam.references == (target,) and bam.lengths == (len(raw),) and
                      bam.mapped == summary["matched_reads"] and not bam.unmapped, "BAM header/count mismatch", pair.source)
            pairs.append(pair)
        listed = {p.parts[1] for p in ledger if len(p.parts) == 4 and p.parts[0] == "samples"
                  and p.parts[2:] == (target, "summary.json")}
        check(found and found == listed, "Incomplete samples in recovery.tsv:", root)
        provenance.append({"library": library, "signature": manifest["signature"],
                           "manifest_sha256": digest(root / "run_manifest.json")})
    code = {str(p.relative_to(ROOT)): digest(p) for p in sorted((ROOT / "scripts").glob("*.py"))}
    for p in sorted((ROOT / "assets").glob("report.*")):
        code[str(p.relative_to(ROOT))] = digest(p)
    return pairs, dict(config=cfg, sources=provenance, code=code,
                       annotations_sha256=digest(cfg["annotations"]) if cfg["annotations"] else None,
                       versions={"python": sys.version, "pysam": pysam.__version__})


def whitelist(pair, summary):
    seen, ids, totals = {}, set(), Counter()
    for row in rows(pair.source / "cell_stats.tsv.gz"):
        key, barcode = row["cell_key"], row["cell_barcode"]
        check((row["sample"], row["target"]) == (pair.sample, pair.target) and
              key == pair.sample + "_" + barcode and key not in seen and row["cell_id"] not in ids and
              len(barcode) == pair.cell_length and not set(barcode) - set("ACGT"), "Invalid whitelist:", key)
        ids.add(row["cell_id"])
        for k in ("n_reads", "n_umis", "exact_reads", "rescued_reads", "max_umi_size"):
            totals[k] += int(row[k])
        totals["matched"] += int(row["n_reads"]) > 0
        seen[key] = row
    check((len(seen), totals["matched"], totals["n_reads"], totals["n_umis"], totals["exact_reads"],
           totals["rescued_reads"]) == tuple(summary[k] for k in (
               "whitelist", "matched_cells", "matched_reads", "umis", "exact_reads", "rescued_reads")),
          "Whitelist counts disagree:", pair.source)
    return seen
