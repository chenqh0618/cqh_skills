"""Validate upstream deliveries and independent, pass-only coordinate projections."""

import json
import re
from dataclasses import dataclass
from pathlib import Path

from common import (
    BASES,
    CONSENSUS,
    CUTS,
    METHODS,
    PAIRED,
    TARGETS,
    check,
    fasta,
    load,
    rows,
    sha,
)


@dataclass
class Source:
    sample: str
    target: str
    consensus: Path
    sample_reference: Path | None = None
    raw_reference: Path | None = None
    stats: Path | None = None
    aligned: Path | None = None
    effective_regions: Path | None = None
    status: str = "unspecified"
    passed: int | None = None
    whitelist: int | None = None
    effective_bases: int | None = None


def valid_label(v):
    return isinstance(v, str) and v.strip() == v and v and not re.search(r"[\x00-\x1f]", v)


def labels(values, name):
    check(
        isinstance(values, list)
        and values
        and all(valid_label(v) for v in values)
        and len(set(values)) == len(values),
        name,
        "Expected a nonempty list of distinct labels",
    )
    return values


def configuration(path, override=None):
    path = Path(path).resolve(strict=True)
    cfg = json.loads(load(path))
    known = {
        "consensus_dir",
        "inputs",
        "annotations",
        "output_dir",
        "samples",
        "consensus_method",
        "celltypes",
        "celltype_groups",
        "celltype_column",
        "barcodes",
        "thresholds",
        "method",
        "workers",
        "iqtree",
        "seed",
        "run_label",
    }
    check(isinstance(cfg, dict), "Expected a JSON object")
    check(
        not cfg.keys() - known,
        "Unknown settings (for legacy NJ/MP use the archived skill)",
        cfg.keys() - known,
    )
    check(("consensus_dir" in cfg) != ("inputs" in cfg), "Supply either consensus_dir or inputs")
    for key in ("annotations", "output_dir", "consensus_dir" if "consensus_dir" in cfg else "inputs"):
        check(valid_label(cfg.get(key)), "Missing path", key)
        cfg[key] = str((path.parent / cfg[key]).resolve())
    if "consensus_dir" in cfg:
        check(
            not Path(cfg["output_dir"]).is_relative_to(cfg["consensus_dir"]),
            "Output inside upstream delivery",
        )
    if override:
        cfg["method"] = override
    cfg.setdefault("method", "polytomy")
    check(cfg["method"] in (*METHODS, "both"), "Unknown method")
    if "consensus_method" in cfg:
        check(cfg["consensus_method"] in CONSENSUS, "Unknown consensus_method")
    cfg.setdefault("workers", 2)
    cfg.setdefault("seed", 22701222)
    for k in ("workers", "seed"):
        check(type(cfg[k]) is int and 0 < cfg[k] <= 2147483647, k, "Expected a positive integer")
    cfg.setdefault("run_label", "CCS 单倍型树")
    cfg.setdefault("iqtree", "iqtree3")
    for key in ("iqtree", "run_label", "celltype_column"):
        if key in cfg:
            check(valid_label(cfg[key]), key, "Invalid value")
    if "/" in cfg["iqtree"]:
        cfg["iqtree"] = str((path.parent / cfg["iqtree"]).resolve())
    for field in ("samples", "celltypes", "barcodes"):
        if field in cfg:
            labels(cfg[field], field)
    check(set(cfg.get("barcodes", [])) <= set((*TARGETS, PAIRED)), "Use HMF9, HMF10 or HMF9_HMF10")
    cuts = cfg.setdefault("thresholds", [1, 2])
    check(
        isinstance(cuts, list)
        and cuts
        and all(type(x) is int and x in CUTS for x in cuts)
        and len(set(cuts)) == len(cuts),
        "thresholds must be [1], [2] or [1,2]",
    )
    if "celltype_groups" in cfg:
        groups = cfg["celltype_groups"]
        check(
            "celltypes" not in cfg and isinstance(groups, dict) and groups,
            "Use celltypes or celltype_groups",
        )
        labels(list(groups), "celltype_groups")
        for group in groups.values():
            labels(group, "celltype_groups")
    return cfg


def discover(cfg):
    """Normalize the two interfaces. Check only files consumed by this workflow."""
    hashes = {}
    out = Path(cfg["output_dir"])
    sources = {}

    def record(path, expected=None):
        check(
            path.is_file() and not path.resolve().is_relative_to(out),
            path,
            "Missing input or output overlap",
        )
        checksum = sha(path)
        if expected is not None:
            check(checksum == expected, path, "Upstream SHA256 mismatch")
        hashes[str(path)] = checksum
        return path

    record(Path(cfg["annotations"]))
    selected = set(cfg.get("samples", []))
    wanted = set(cfg.get("barcodes", TARGETS))

    def include(s, t):
        return (not selected or s in selected) and (t in wanted or (PAIRED in wanted and t in TARGETS))

    def add(src):
        k = src.sample, src.target
        check(
            k not in sources and valid_label(src.sample) and src.target in TARGETS,
            k,
            "Duplicate or invalid sample/target",
        )
        check(src.sample_reference or src.raw_reference, k, "No reference")
        check(".molecule." not in src.consensus.name, k, "Molecule FASTA has variable coordinates")
        sources[k] = src

    if "consensus_dir" in cfg:
        root = Path(cfg["consensus_dir"])
        manifest = json.loads(load(record(root / "run_manifest.json")))
        validation = json.loads(load(record(root / "validation.json")))
        check(
            manifest["status"] == "complete" and validation["status"] == "passed",
            root,
            "Upstream run incomplete",
        )
        methods = labels(validation["methods"], "upstream methods")
        method = cfg.setdefault("consensus_method", methods[0] if len(methods) == 1 else "fast")
        check(method in methods and method in CONSENSUS, method, "Unavailable consensus method", methods)
        expected = {item["path"]: item["sha256"] for item in manifest["files"]}
        check(len(expected) == len(manifest["files"]), root, "Duplicate manifest paths")

        def verified(path):
            rel = path.relative_to(root).as_posix()
            check(
                rel in expected and path.resolve().is_relative_to(root),
                path,
                "Missing manifest record or invalid path",
            )
            return record(path, expected[rel])

        if "validation.json" in expected:
            check(
                hashes[str(root / "validation.json")] == expected["validation.json"],
                root,
                "Validation SHA256 mismatch",
            )
        summary = verified(root / "qc/sample_target_summary.tsv")
        for row in rows(summary, "sample target method reference_status passed whitelist effective_bases"):
            s, t = row["sample"], row["target"]
            if row["method"] != method or not include(s, t):
                continue
            check(
                s not in (".", "..") and Path(s).name == s and t in TARGETS,
                s,
                t,
                "Invalid upstream sample or target",
            )
            base = root / "samples" / s / t
            data = base / method
            ref = base / "sample_reference.fasta"
            add(
                Source(
                    s,
                    t,
                    verified(data / "cell_consensus.fasta.gz"),
                    verified(ref) if ref.exists() else None,
                    verified(base / "raw_reference.fasta"),
                    verified(data / "cell_stats.tsv.gz"),
                    verified(data / "cell_consensus.aligned.tsv.gz") if method == "previous" else None,
                    verified(base / "effective_regions.bed"),
                    row["reference_status"],
                    int(row["passed"]),
                    int(row["whitelist"]),
                    int(row["effective_bases"]),
                )
            )
    else:
        path = record(Path(cfg["inputs"]))
        cfg.setdefault("consensus_method", "standalone")
        for row in rows(path, "sample target consensus"):
            s, t = row["sample"], row["target"]
            check(t in TARGETS, "Unsupported target", t)
            if not include(s, t):
                continue

            def file(key, row=row):
                value = row.get(key, "")
                return record((path.parent / value).resolve()) if value else None

            src = Source(
                s,
                t,
                **{
                    k: file(k)
                    for k in (
                        "consensus",
                        "sample_reference",
                        "raw_reference",
                        "stats",
                        "aligned",
                        "effective_regions",
                    )
                },
            )
            check(src.consensus, s, t, "Missing consensus")
            if not src.sample_reference:
                check(
                    src.raw_reference and row.get("all_pass") == "1",
                    s,
                    t,
                    "Reference estimation requires raw_reference and all_pass=1 (all passing cells before annotation)",
                )
                src.status = "missing"
            add(src)
    samples = {s for s, t in sources}
    check(sources and selected <= samples, "No usable sample/target for", sorted(selected - samples))
    cfg.setdefault("samples", sorted(samples))
    return sources, hashes


def cell_key(row, sample):
    key = row.get("cell_key")
    barcodes = {re.sub(r"-\d+$", "", row[k]).upper() for k in ("cell_barcode", "barcode") if row.get(k)}
    if barcodes:
        expected = sample + "_" + next(iter(barcodes))
        check(
            len(barcodes) == 1 and (not key or key == expected),
            sample,
            key,
            barcodes,
            "Conflicting identifiers",
        )
        key = expected
    check(
        valid_label(key) and key != "REF" and not re.search(r"\s", key),
        sample,
        key,
        "Invalid or missing cell identifier",
    )
    return key


def annotations(cfg):
    anno = {s: {} for s in cfg["samples"]}
    other = 0
    for r in rows(cfg["annotations"], "sample"):
        s = r["sample"]
        if s not in anno:
            other += 1
            continue
        k = cell_key(r, s)
        column = cfg.setdefault("celltype_column", "celltype_id" if "celltype_id" in r else "celltype")
        label = r.get(column)
        check(k not in anno[s] and valid_label(label), s, k, column, "Duplicate key or missing cell type")
        anno[s][k] = (label, r.get("cell_id") or k)
    available = {t for sample in anno.values() for t, _ in sample.values()}
    check(available, "No annotations in selected samples")
    types = cfg.get("celltypes", sorted(available))
    groups = cfg.get("celltype_groups", {types[0] if len(types) == 1 else "pooled": types})
    missing = {x for vs in groups.values() for x in vs} - available
    check(not missing, "Cell types absent in selected samples", sorted(missing))
    return anno, groups, other


def read_reference(path, target):
    if not path:
        return None
    seqs = fasta(path)
    check(
        target in seqs or (len(seqs) == 1 and "REF" in seqs),
        path,
        target,
        "Reference ID must match target or REF",
    )
    seq = seqs[target] if target in seqs else seqs["REF"]
    check(not seq.strip(BASES), path, "Reference must consist of A/C/G/T")
    return seq


def load_sequences(src, method, observed_methods=None):
    s, t = src.sample, src.target
    raw = read_reference(src.raw_reference, t)
    ref = read_reference(src.sample_reference, t)
    length = len(ref or raw)
    check(not raw or len(raw) == length, s, t, "Reference coordinate mismatch")
    active = bytearray(length) if src.effective_regions else bytearray([1]) * length
    if src.effective_regions:
        for line in load(src.effective_regions).splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            name, start, end, *_ = line.split()
            a, b = int(start), int(end)
            check(name == t and 0 <= a < b <= length, s, t, "Bad effective BED interval", line)
            active[a:b] = bytes([1]) * (b - a)
        check(
            src.effective_bases is None or sum(active) == src.effective_bases,
            s,
            t,
            "Effective BED mismatch",
        )
    seqs = fasta(src.consensus)
    check(src.passed is None or len(seqs) == src.passed, s, t, "Pass count mismatch")
    whitelist = set()

    def identity(row):
        check(row.get("sample", s) == s and row.get("target", t) == t, s, t, "Inconsistent sample/target")
        if observed_methods is not None and row.get("method"):
            observed_methods.add(row["method"])
            check(len(observed_methods) == 1, s, t, "Mixed consensus methods", sorted(observed_methods))
        if method != "standalone":
            check(row.get("method", method) == method, s, t, "Mismatched consensus method")
        return cell_key(row, s)

    if src.stats:
        passing = set()
        for row in rows(src.stats, "status"):
            k = identity(row)
            check(k not in whitelist and row["status"], s, t, k, "Duplicate stats or missing status")
            whitelist.add(k)
            if row["status"] == "pass":
                passing.add(k)
        check(passing == seqs.keys(), s, t, "Pass keys differ from FASTA", len(passing ^ seqs.keys()))
        check(src.whitelist is None or len(whitelist) == src.whitelist, s, t, "Whitelist count mismatch")
    else:
        whitelist.update(seqs)

    if src.aligned:
        aligned = set()
        for row in rows(src.aligned, "status aligned_sequence"):
            k = identity(row)
            check(
                k not in aligned and ((row["status"] == "pass") == (k in seqs)),
                s,
                t,
                k,
                "Invalid aligned status",
            )
            check(not src.stats or k in whitelist, s, t, k, "Aligned ID absent from stats")
            aligned.add(k)
            if k in seqs:
                seq = row["aligned_sequence"].upper()
                check(seq.replace("-", "N") == seqs[k], s, t, k, "Gap projection mismatch")
                seqs[k] = seq
        check(seqs.keys() <= aligned, s, t, "Incomplete aligned projections")
    gaps = [(m.start(), m.end()) for m in re.finditer(b"\x00+", active)]
    for key, seq in seqs.items():
        check(key != "REF" and len(seq) == length, s, t, key, "Invalid cell coordinate projection")
        check(
            all(not seq[a:b].strip("N") for a, b in gaps),
            s,
            t,
            key,
            "Observed base outside effective regions",
        )
    return raw, ref, seqs, whitelist, active
