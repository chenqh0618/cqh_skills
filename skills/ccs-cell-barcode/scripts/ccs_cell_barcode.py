#!/usr/bin/env python3
"""Run the portable CCS -> matched HMF reads -> cell consensus workflow."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.util
import itertools
import json
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import sys

from analysis_interval import project, resolve_interval
from barcode_core import (build_consensus, extract_identity,
                          fastq_records, load_whitelist, merge_ranges, read_fasta,
                          select_sample, vote)


from parallel_fish import run_fish
from run_storage import (DEFAULT_ROOT, check_root, check_space, clean_scratch, open_run,
                         output_lock, space_required, start_scratch, work_path, write_json as dump_json)


ROOT = Path(__file__).resolve().parents[1]
STAGES = ("prepare", "align_bam", "extract", "match", "consensus", "report")
DEFAULTS = {
    "layout": {"tail_adapter": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
               "cell_length": 16, "umi_length": 12, "cell_orientation": "reverse_complement"},
    "filters": {"min_mapq": 20, "min_read_length": None, "max_read_length": None,
                "min_aligned_bases": None, "sample_search_bases": 100,
                "sample_min_score": 50, "adapter_min_score": 5, "min_base_quality": 20},
    "consensus": {"lineage_weight": 10, "lineage_min_frac": 0.3, "other_min_frac": 0.7,
                  "strong_umi_min_reads": 4, "weak_min_umis": 3, "min_covered_frac": 0.5},
}
HIT_FIELDS = ["Ref", "RefStart", "RefEnd", "Query", "QueryStart", "QueryEnd",
              "Strand", "MapQual", "RawScore", "Acc", "ClipAcc", "QueryCov"]


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def file_record(path, full_hash=False):
    path = Path(path).resolve()
    stat = path.stat()
    item = {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    if full_hash:
        item["sha256"] = digest(path)
    return item


def load_config(path):
    path = Path(path).resolve()
    if path.suffix.lower() in (".yaml", ".yml"):
        import yaml
        cfg = yaml.safe_load(path.read_text())
    else:
        cfg = json.loads(path.read_text())
    if not isinstance(cfg, dict):
        raise ValueError("Configuration must be an object")
    allowed = {"inputs", "reference", "whitelist", "sample_tags", "output_dir", "threads", "tools", "scratch_root", "work_dir", "execution", "sample_reference", "analysis_interval", *DEFAULTS}
    if set(cfg) - allowed:
        raise ValueError(f"Unknown configuration keys: {sorted(set(cfg) - allowed)}")
    if "sample_reference" in cfg and type(cfg["sample_reference"]) is not bool:
        raise ValueError("sample_reference must be true or false")
    for name, defaults in DEFAULTS.items():
        section = cfg.get(name, {})
        if set(section) - set(defaults):
            raise ValueError(f"Unknown {name} keys: {sorted(set(section) - set(defaults))}")
        cfg[name] = {**defaults, **section}
    def resolve(value):
        p = Path(value).expanduser()
        return str((p if p.is_absolute() else path.parent / p).resolve())
    if not cfg.get("inputs") or not isinstance(cfg["inputs"], list):
        raise ValueError("inputs must be a nonempty list")
    ids = set()
    import re
    for item in cfg["inputs"]:
        if set(item) - {"id", "path", "sample"}:
            raise ValueError("Each input accepts only id, path and sample")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", item.get("id", "")) or item["id"] in ids:
            raise ValueError("Input IDs must be unique and contain letters, digits, dot, dash or underscore")
        ids.add(item["id"])
        item["path"] = resolve(item["path"])
        if not item["path"].lower().endswith((".bam", ".fq", ".fastq", ".fq.gz", ".fastq.gz")):
            raise ValueError("CCS input must be BAM or FASTQ[.gz]")
        item["sample"] = item.get("sample") or None
    ref = cfg.get("reference", {})
    if not isinstance(ref, dict) or set(ref) - {"builtin", "fasta", "target"}:
        raise ValueError("reference accepts builtin, or fasta with optional target")
    if bool(ref.get("builtin")) == bool(ref.get("fasta")):
        raise ValueError("Specify exactly one of reference.builtin or reference.fasta")
    if ref.get("builtin"):
        name = str(ref["builtin"]).lower()
        bundle = ROOT / "assets/references"
        manifest = json.loads((bundle / "manifest.json").read_text())
        if name not in manifest["references"]:
            raise ValueError(f"Unknown built-in reference {name!r}; choose hmf9 or hmf10")
        entry = manifest["references"][name]
        if ref.get("target") not in (None, entry["target"]):
            raise ValueError(f"Built-in {name} has target {entry['target']}")
        fasta = bundle / entry["file"]
        if digest(fasta) != entry["file_sha256"]:
            raise ValueError(f"Built-in reference checksum mismatch: {fasta}")
        records = read_fasta(fasta)
        sequence = records.get(entry["target"], "")
        if (len(records) != 1 or len(sequence) != entry["length_bp"]
                or hashlib.sha256(sequence.encode("ascii")).hexdigest() != entry["sequence_sha256"]):
            raise ValueError(f"Built-in reference sequence/identifier mismatch: {fasta}")
        # Resolve to the existing external-FASTA interface, also reusable as a config.
        cfg["reference"] = {"fasta": str(fasta.resolve()), "target": entry["target"]}
    else:
        cfg["reference"]["fasta"] = resolve(ref["fasta"])
    cfg["whitelist"] = resolve(cfg["whitelist"])
    cfg["sample_tags"] = resolve(cfg["sample_tags"]) if cfg.get("sample_tags") else None
    cfg["output_dir"] = resolve(cfg["output_dir"])
    threads = cfg.setdefault("threads", 4)
    if type(threads) is not int or threads < 1:
        raise ValueError("threads must be a positive integer")
    cfg["scratch_root"] = resolve(cfg.get("scratch_root", DEFAULT_ROOT))
    work = str(work_path(cfg))
    if "work_dir" in cfg and cfg["work_dir"] != work:
        raise ValueError("Set scratch_root; work_dir is derived from output_dir")
    cfg["work_dir"] = work
    workers = min(threads, 8)
    defaults = {"evidence_workers": workers, "chunk_records": 20000, "expected_primary_reads": None,
                "ssd_reserve_bytes": 1024 ** 3, "estimated_scratch_bytes": None}
    execution = cfg.get("execution", {})
    if not isinstance(execution, dict) or set(execution) - set(defaults):
        raise ValueError("Unknown execution settings")
    cfg["execution"] = {**defaults, **execution}
    for name, value in cfg["execution"].items():
        if name in ("expected_primary_reads", "estimated_scratch_bytes") and value is None:
            continue
        minimum = 1 if name in ("evidence_workers", "chunk_records") else 0
        if type(value) is not int or value < minimum:
            raise ValueError(f"Invalid execution parameter: {name}")
    if cfg["execution"]["evidence_workers"] > threads:
        raise ValueError("evidence_workers exceeds the library thread budget")
    for key in ("cell_length", "umi_length"):
        if not isinstance(cfg["layout"][key], int) or cfg["layout"][key] < 1:
            raise ValueError(f"{key} must be a positive integer")
    layout = cfg["layout"]
    layout["tail_adapter"] = layout["tail_adapter"].upper()
    if not layout["tail_adapter"] or set(layout["tail_adapter"]) - set("ACGT"):
        raise ValueError("tail_adapter must be a nonempty ACGT sequence")
    if layout["cell_orientation"] not in ("reverse_complement", "forward"):
        raise ValueError("cell_orientation must be reverse_complement or forward")
    filters = cfg["filters"]
    for key, value in filters.items():
        nullable = key in {"min_read_length", "max_read_length", "min_aligned_bases"}
        if value is None and nullable:
            continue
        if not isinstance(value, (int, float)) or value < 0:
            raise ValueError(f"Invalid filter {key}: {value}")
    if not isinstance(filters["sample_search_bases"], int) or filters["sample_search_bases"] < 1:
        raise ValueError("sample_search_bases must be a positive integer")
    if (filters["min_read_length"] is not None and filters["max_read_length"] is not None
            and filters["min_read_length"] > filters["max_read_length"]):
        raise ValueError("min_read_length exceeds max_read_length")
    for key in ("lineage_min_frac", "other_min_frac", "min_covered_frac"):
        if not 0 < cfg["consensus"][key] <= 1:
            raise ValueError(f"{key} must be in (0, 1]")
    if cfg["consensus"]["lineage_weight"] <= 0:
        raise ValueError("lineage_weight must be positive")
    for key in ("strong_umi_min_reads", "weak_min_umis"):
        if not isinstance(cfg["consensus"][key], int) or cfg["consensus"][key] < 1:
            raise ValueError(f"{key} must be a positive integer")
    return cfg


def inspect_inputs(cfg, require_tools=True):
    paths = [i["path"] for i in cfg["inputs"]] + [cfg["reference"]["fasta"], cfg["whitelist"]]
    if cfg["sample_tags"]:
        paths.append(cfg["sample_tags"])
    for path in paths:
        if not Path(path).is_file():
            raise ValueError(f"Input file does not exist: {path}")
        if any(Path(path).is_relative_to(Path(cfg[key])) for key in ("output_dir", "work_dir")):
            raise ValueError("Place inputs outside output_dir to keep them read-only")
    references = read_fasta(cfg["reference"]["fasta"])
    target = cfg["reference"].get("target")
    if not target and len(references) == 1:
        target = next(iter(references))
    if target not in references:
        raise ValueError("Specify reference.target present in the FASTA (required for multiple records)")
    cfg["reference"]["target"] = target
    cfg["analysis_interval"] = resolve_interval(cfg.get("analysis_interval"), target, references[target])
    tags = read_fasta(cfg["sample_tags"]) if cfg["sample_tags"] else {}
    if len(set(tags.values())) != len(tags):
        raise ValueError("Two sample names have identical sample-tag sequences")
    if any(i["sample"] is None for i in cfg["inputs"]) and not tags:
        raise ValueError("Pooled input requires sample_tags; split inputs require sample")
    samples = set(tags) | {i["sample"] for i in cfg["inputs"] if i["sample"]}
    whitelist = load_whitelist(cfg["whitelist"], cfg["layout"]["cell_length"], samples)
    missing = samples - {row["sample"] for row in whitelist.values()}
    if missing:
        raise ValueError(f"Samples absent from whitelist: {sorted(missing)}")
    tools = {}
    configured_tools = cfg.get("tools", {})
    if set(configured_tools) - {"pbmm2", "seqkit"}:
        raise ValueError("tools accepts only pbmm2 and seqkit")
    for name in ("pbmm2", "seqkit"):
        executable = configured_tools.get(name, name)
        found = shutil.which(executable)
        if not found and require_tools:
            raise ValueError(f"Required executable not found: {executable}")
        tools[name] = found or executable
    if require_tools and importlib.util.find_spec("pysam") is None:
        raise ValueError("This Python interpreter needs pysam; use the supplied environment")
    cfg["tools"] = tools
    return references[target], whitelist, tags


def signature(cfg):
    small = [cfg["reference"]["fasta"], cfg["whitelist"]]
    if cfg["sample_tags"]:
        small.append(cfg["sample_tags"])
    sources = [file_record(ROOT / "scripts" / f, True)
               for f in ("analysis_interval.py", "barcode_core.py", "ccs_cell_barcode.py", "evidence_parallel.py", "parallel_fish.py", "run_storage.py")]
    if cfg.get("sample_reference"):
        sources.extend(file_record(ROOT/"scripts"/f,True) for f in ("sample_reference.py","sample_recall.py"))
    data = {"config": cfg, "inputs": [file_record(i["path"]) for i in cfg["inputs"]],
            "reference_and_whitelist": [file_record(p, True) for p in small], "code": sources}
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest(), data


def run_command(command, log, stderr=None):
    print("Running:", " ".join(map(str, command)), flush=True)
    with open(log, "w") as stdout:
        if stderr is None:
            subprocess.run(command, stdout=stdout, stderr=subprocess.STDOUT, check=True)
        else:
            with open(stderr, "w") as err:
                subprocess.run(command, stdout=stdout, stderr=err, check=True)


def versions(cfg):
    import pysam
    result = {"python": sys.version, "pysam": pysam.__version__}
    for name, executable in cfg["tools"].items():
        args = [executable, "version"] if name == "seqkit" else [executable, "--version"]
        result[name] = subprocess.check_output(args, stderr=subprocess.STDOUT, text=True).strip()
    return result


def writer(handle, fields):
    out = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    out.writeheader()
    return out


def prepare(cfg):
    reference, whitelist, tags = inspect_inputs(cfg)
    out = Path(cfg["output_dir"])
    out.mkdir(parents=True, exist_ok=True)
    Path(cfg["work_dir"]).mkdir(parents=True, exist_ok=True)
    for name in ("logs", "state"):
        (out / name).mkdir(exist_ok=True)
    sig, provenance = signature(cfg)
    provenance_path = out / "state/provenance.json"
    if provenance_path.exists():
        old = json.loads(provenance_path.read_text())
        if old["signature"] != sig:
            raise ValueError("Input/config/code changed. Use a new output_dir; previous results are preserved")
    (Path(cfg["work_dir"]) / "reference.fa").write_text(f">{cfg['reference']['target']}\n{reference}\n")
    with open(Path(cfg["work_dir"]) / "whitelist.tsv", "w") as handle:
        w = writer(handle, ["sample", "cell_barcode", "cell_id", "cell_key"])
        w.writerows(sorted(whitelist.values(), key=lambda r: r["cell_key"]))
    dump_json(out / "config.resolved.json", cfg)
    dump_json(provenance_path, {"signature": sig, "created_at": utc_now(),
                              "versions": versions(cfg), **provenance})
    return ["work/reference.fa", "work/whitelist.tsv", "config.resolved.json", "state/provenance.json"]


def align_bam(cfg):
    import pysam
    out, work = Path(cfg["output_dir"]), Path(cfg["work_dir"])
    files = []
    # New alignments invalidate offsets in any interrupted extraction.
    if (work / "chunks").exists():
        shutil.rmtree(work / "chunks")
    threads = cfg["threads"]
    for item in cfg["inputs"]:
        bam = work / (item["id"] + ".aligned.bam")
        prefix = [cfg["tools"]["pbmm2"], "align", str(work / "reference.fa"), item["path"]]
        flags = ["--preset", "CCS", "--unmapped"]
        log = out / "logs" / (item["id"] + ".pbmm2.log")
        if threads == 1:
            # Sorting runs after mapping so the two jobs never compete for the single CPU.
            unsorted = work / (item["id"] + ".unsorted.bam")
            run_command([*prefix, str(unsorted), *flags, "-j", "1"], log)
            pysam.sort("-T", str(work / "sort-tmp"), "-o", str(bam), str(unsorted))
            pysam.index(str(bam))
            unsorted.unlink()
        else:
            sort_threads = max(1, threads // 4)
            run_command([*prefix, str(bam), *flags, "--sort", "-j", str(threads - sort_threads),
                         "-J", str(sort_threads)], log)
        pysam.quickcheck(str(bam))
        files.extend(["work/" + bam.name, "work/" + bam.name + ".bai"])
    return files


def extract(cfg):
    from evidence_parallel import extract as parallel_extract
    reference = read_fasta(cfg["reference"]["fasta"])[cfg["reference"]["target"]]
    return parallel_extract(cfg, reference, signature(cfg)[0])


def import_hits(db, path, kind):
    with open(path) as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if header != HIT_FIELDS:
            raise ValueError(f"Unexpected seqkit fish output; inspect {path}")
        for i, row in enumerate(csv.DictReader(handle, fieldnames=header, delimiter="\t")):
            if None in row or None in row.values():
                raise ValueError(f"Malformed seqkit fish row in {path}: {row}")
            db.execute("INSERT INTO hits VALUES (?,?,?)", (kind, row["Ref"], json.dumps(row)))
            if i % 10000 == 0:
                db.commit()
    db.commit()


def match(cfg):
    out = Path(cfg["output_dir"])
    _, whitelist, _ = inspect_inputs(cfg)
    alignment_counts = json.loads((out / "state/alignment_counts.json").read_text())
    hitdb_path = Path(cfg["work_dir"]) / "hits.sqlite"
    hitdb_path.unlink(missing_ok=True)
    hits = sqlite3.connect(hitdb_path)
    hits.execute("CREATE TABLE hits (kind TEXT, read_key TEXT, payload TEXT)")
    n_retained = alignment_counts.get("retained", 0)
    for kind, fastq in (("tail", "normalized"), ("sample", "heads")):
        path = Path(cfg["work_dir"]) / f"{kind}_hits.tsv"
        # An empty sample-head FASTQ occurs for all-split inputs.
        needed = n_retained > 0 and (kind == "tail" or any(i["sample"] is None for i in cfg["inputs"]))
        if needed and next(fastq_records(Path(cfg["work_dir"]) / f"{fastq}.fastq.gz"), None) is not None:
            query = ["-F", cfg["layout"]["tail_adapter"]] if kind == "tail" else ["-f", cfg["sample_tags"]]
            score = cfg["filters"]["adapter_min_score"] if kind == "tail" else 0
            run_fish(cfg, [cfg["tools"]["seqkit"], "fish", "-a", "-q", str(score), *query],
                     Path(cfg["work_dir"]) / f"{fastq}.fastq.gz", out / f"logs/{kind}_fish.stdout.log", path)
        else:
            path.write_text("\t".join(HIT_FIELDS) + "\n")
        import_hits(hits, path, kind)
    hits.execute("CREATE INDEX lookup ON hits(kind,read_key)")
    hits.commit()
    source = sqlite3.connect((Path(cfg["work_dir"]) / "aligned.sqlite").as_uri() + "?mode=ro", uri=True)
    source.row_factory = sqlite3.Row
    dest_path = Path(cfg["work_dir"]) / "matched.sqlite"
    dest_path.unlink(missing_ok=True)
    dest = sqlite3.connect(dest_path)
    dest.execute("CREATE TABLE evidence (read_key TEXT PRIMARY KEY, cell_key TEXT, umi TEXT, coverage TEXT, variants TEXT)")
    mapping_fields = ["read_key", "input_id", "read_id", "sample", "cell_id", "cell_key", "cell_barcode",
                      "cell_barcode_raw", "umi", "target", "ref_start", "ref_end", "mapq"]
    counts = Counter()
    with gzip.open(out / "matched_reads.fastq.gz", "wt") as fq, \
            gzip.open(out / "read_cell_map.tsv.gz", "wt") as mapping, \
            gzip.open(out / "matching_audit.tsv.gz", "wt") as audit:
        mw = writer(mapping, mapping_fields)
        aw = writer(audit, ["read_key", "sample", "reason"])
        for key, seq, qual in fastq_records(Path(cfg["work_dir"]) / "normalized.fastq.gz"):
            record = dict(source.execute("SELECT * FROM reads WHERE read_key=?", (key,)).fetchone())
            sample, reason = record["sample"], "assigned"
            if sample is None:
                sample_hits = [json.loads(row[0]) for row in hits.execute(
                    "SELECT payload FROM hits WHERE kind='sample' AND read_key=?", (key,))]
                sample, reason = select_sample(sample_hits, cfg["filters"]["sample_min_score"])
            identity = None
            if sample is not None:
                tail_hits = [json.loads(row[0]) for row in hits.execute(
                    "SELECT payload FROM hits WHERE kind='tail' AND read_key=?", (key,))]
                identity, reason = extract_identity(seq, tail_hits, cfg["layout"], whitelist, sample,
                                                    cfg["filters"]["adapter_min_score"])
            aw.writerow({"read_key": key, "sample": sample or "", "reason": reason})
            counts[reason] += 1
            if identity is None:
                continue
            start, end = record["qstart"], record["qend"]
            fq.write(f"@{key}\n{seq[start:end]}\n+\n{qual[start:end]}\n")
            row = {k: record[k] for k in ("read_key", "input_id", "read_id", "ref_start", "ref_end", "mapq")}
            row.update(identity)
            row["target"] = cfg["reference"]["target"]
            mw.writerow(row)
            dest.execute("INSERT INTO evidence VALUES (?,?,?,?,?)",
                         (key, identity["cell_key"], identity["umi"], record["coverage"], record["variants"]))
            if counts["matched"] % 10000 == 0:
                dest.commit()
    dest.execute("CREATE INDEX by_cell_umi ON evidence(cell_key,umi,read_key)")
    dest.commit()
    for db in (source, hits, dest):
        db.close()
    dump_json(out / "state/matching_counts.json", dict(counts))
    return ["matched_reads.fastq.gz", "read_cell_map.tsv.gz", "matching_audit.tsv.gz",
            "work/matched.sqlite", "work/tail_hits.tsv", "work/sample_hits.tsv", "state/matching_counts.json"]


DETAIL_FIELDS = ["cell_key", "umi", "pos", "ref", "alt", "type", "n_cover", "n_support",
                 "strong_support", "weighted_fraction", "passes_vote", "passes_confidence", "accepted", "conflict"]


def detail_row(cell_key, umi, detail, conflict=False):
    pos, ref, alt, kind = detail["variant"]
    return {"cell_key": cell_key, "umi": umi, "pos": pos, "ref": ref, "alt": alt, "type": kind,
            **{k: v for k, v in detail.items() if k != "variant"}, "conflict": conflict}


def consensus(cfg):
    out = Path(cfg["output_dir"])
    reference, whitelist, _ = inspect_inputs(cfg)
    params = cfg["consensus"]
    first, last = cfg["analysis_interval"]
    analysis_length = last - first + 1
    db = sqlite3.connect((Path(cfg["work_dir"]) / "matched.sqlite").as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    counts = Counter()
    stats_fields = ["cell_key", "cell_id", "sample", "cell_barcode", "n_reads", "n_umis", "n_singletons",
                    "covered_bases", "covered_fraction", "n_accepted_variants", "n_conflicting_variants", "status"]
    with gzip.open(out / "read_evidence.tsv.gz", "wt", compresslevel=1) as evidence, \
            gzip.open(out / "umi_stats.tsv.gz", "wt") as us, \
            gzip.open(out / "umi_variants.tsv.gz", "wt") as uv, \
            gzip.open(out / "cell_variants.tsv.gz", "wt") as cv, \
            gzip.open(out / "cell_consensus.aligned.tsv.gz", "wt") as ca, \
            gzip.open(out / "cell_consensus.fasta.gz", "wt") as fa, \
            open(out / "cell_stats.tsv", "w") as cs:
        evidence.write("read_key\tcell_key\tumi\tcoverage_0based\tvariants\n")
        usw = writer(us, ["cell_key", "umi", "n_reads", "is_singleton", "coverage_0based", "n_accepted_variants"])
        uvw, cvw = writer(uv, DETAIL_FIELDS), writer(cv, DETAIL_FIELDS)
        caw = writer(ca, ["cell_key", "cell_id", "sample", "target", "status", "aligned_sequence"])
        csw = writer(cs, stats_fields)
        for cell in sorted(whitelist.values(), key=lambda c: c["cell_key"]):
            key = cell["cell_key"]
            umis, total_reads = [], 0
            cursor = db.execute("SELECT * FROM evidence WHERE cell_key=? ORDER BY umi,read_key", (key,))
            for umi, group in itertools.groupby(cursor, key=lambda row: row["umi"]):
                reads = []
                for r in group:
                    coverage_json, variants_json = project(r["coverage"], r["variants"], first, last)
                    evidence.write("\t".join((r["read_key"], key, umi, coverage_json, variants_json)) + "\n")
                    reads.append({"coverage": json.loads(coverage_json), "variants": json.loads(variants_json)})
                n_reads = len(reads)
                total_reads += n_reads
                accepted, details = vote(reads, params)
                coverage = merge_ranges([interval for r in reads for interval in r["coverage"]])
                umis.append({"variants": accepted, "coverage": coverage, "n_reads": n_reads})
                usw.writerow({"cell_key": key, "umi": umi, "n_reads": n_reads, "is_singleton": n_reads == 1,
                              "coverage_0based": json.dumps(coverage), "n_accepted_variants": len(accepted)})
                uvw.writerows(detail_row(key, umi, d) for d in details)
            accepted, details = vote(umis, params, cell_level=True)
            coverage = merge_ranges([interval for u in umis for interval in u["coverage"]])
            covered = sum(end - start for start, end in coverage)
            aligned, molecule, conflicts, _ = build_consensus(reference, coverage, accepted)
            if not total_reads:
                status = "no_matched_reads"
            elif not covered:
                status = "no_coverage"
            elif conflicts:
                status = "ambiguous"
            elif covered / analysis_length < params["min_covered_frac"]:
                status = "low_coverage"
            else:
                status = "pass"
            conflicting = {accepted[i] for i in conflicts}
            cvw.writerows(detail_row(key, "", d, d["variant"] in conflicting) for d in details)
            counts[status] += 1
            csw.writerow({**cell, "n_reads": total_reads, "n_umis": len(umis),
                          "n_singletons": sum(u["n_reads"] == 1 for u in umis),
                          "covered_bases": covered, "covered_fraction": covered / analysis_length,
                          "n_accepted_variants": len(accepted), "n_conflicting_variants": len(conflicts), "status": status})
            if total_reads:
                caw.writerow({"cell_key": key, "cell_id": cell["cell_id"], "sample": cell["sample"],
                              "target": cfg["reference"]["target"], "status": status, "aligned_sequence": aligned})
            if status == "pass":
                fa.write(f">{key} cell_id={cell['cell_id']} target={cfg['reference']['target']} reads={total_reads} umis={len(umis)}\n{molecule}\n")
    db.close()
    dump_json(out / "state/cell_counts.json", dict(counts))
    return ["read_evidence.tsv.gz", "umi_stats.tsv.gz", "umi_variants.tsv.gz", "cell_variants.tsv.gz", "cell_consensus.aligned.tsv.gz",
            "cell_consensus.fasta.gz", "cell_stats.tsv", "state/cell_counts.json"]


def report(cfg):
    out = Path(cfg["output_dir"])
    groups = {name: json.loads((out / f"state/{name}_counts.json").read_text())
              for name in ("alignment", "matching", "cell")}
    align_counts, match_counts = groups["alignment"], groups["matching"]
    if sum(match_counts.values()) != align_counts.get("retained", 0):
        raise ValueError("QC mismatch: retained alignments != matching outcomes")
    total_cell_reads = 0
    statuses = Counter()
    with (out / "cell_stats.tsv").open() as handle, gzip.open(out / "cell_consensus.fasta.gz", "rt") as fasta:
        for row in csv.DictReader(handle, delimiter="\t"):
            total_cell_reads += int(row["n_reads"])
            statuses[row["status"]] += 1
            if row["status"] == "pass":
                header = fasta.readline().split()
                if not header or header[0] != ">" + row["cell_key"] or not fasta.readline().strip():
                    raise ValueError("Cell FASTA and passing cell identifiers disagree")
        if fasta.readline() or statuses != groups["cell"]:
            raise ValueError("Cell FASTA or cell status totals disagree")
    if total_cell_reads != match_counts.get("matched", 0):
        raise ValueError("QC mismatch: matched reads != summed cell read counts")
    mapping_count = 0
    with gzip.open(out / "read_cell_map.tsv.gz", "rt") as handle:
        mappings = csv.DictReader(handle, delimiter="\t")
        fq_iter = fastq_records(out / "matched_reads.fastq.gz")
        for row, record in itertools.zip_longest(mappings, fq_iter):
            if row is None or record is None or row["read_key"] != record[0]:
                raise ValueError("FASTQ and read-cell mapping disagree")
            mapping_count += 1
    if mapping_count != total_cell_reads:
        raise ValueError("QC mismatch: read mapping count != cell read count")
    with open(out / "qc_summary.tsv", "w") as handle:
        w = writer(handle, ["stage", "metric", "count"])
        for stage, counts in groups.items():
            w.writerows({"stage": stage, "metric": key, "count": value} for key, value in sorted(counts.items()))
    provenance = json.loads((out / "state/provenance.json").read_text())
    files = [file_record(p) for p in sorted(out.iterdir()) if p.is_file() and p.name != "run_manifest.json"]
    dump_json(out / "run_manifest.json", {**provenance, "completed_at": utc_now(), "status": "complete",
                                         "qc": groups, "outputs": files,
                                         "input_hash_policy": "CCS: path/size/mtime; small references/config/code: SHA256"})
    # This checkpoint remains verifiable after the entire SSD directory is gone.
    return [Path(f["path"]).name for f in files] + [
        "run_manifest.json", "state/provenance.json", "state/alignment_counts.json",
        "state/matching_counts.json", "state/cell_counts.json",
    ] + [str(p.relative_to(out)) for p in sorted((out / "logs").glob("*.log"))]


def artifact_path(cfg, value):
    if value.startswith("work/"):
        return Path(cfg["work_dir"]) / value[5:]
    return Path(cfg["output_dir"]) / value


def completed(out, stage):
    path = out / f"state/{stage}.done.json"
    if not path.exists():
        return False
    state = json.loads(path.read_text())
    for item in state["files"]:
        p = Path(item["path"])
        if not p.is_file() or file_record(p) != item:
            return False
    return True


def execute_stage(cfg, stage):
    out = Path(cfg["output_dir"])
    if (out / "state/provenance.json").exists():
        saved = json.loads((out / "state/provenance.json").read_text())
        if saved["signature"] != signature(cfg)[0] or saved["versions"] != versions(cfg):
            raise ValueError("Input/config/code/software changed; use a new output_dir")
    elif stage != "prepare":
        raise ValueError("Run prepare before downstream stages")
    # A rerun invalidates all downstream completion markers, including native resume.
    for later in STAGES[STAGES.index(stage):]:
        (out / f"state/{later}.done.json").unlink(missing_ok=True)
    (out / "run_manifest.json").unlink(missing_ok=True)
    print(f"[{utc_now()}] {stage}", flush=True)
    files = globals()[stage](cfg)
    dump_json(out / f"state/{stage}.done.json",
              {"completed_at": utc_now(), "files": [file_record(artifact_path(cfg, f)) for f in files]})


def finish_sample_reference(cfg):
    if not cfg.get("sample_reference"):
        return
    from sample_reference import prepare, write_index
    from sample_recall import recall
    source=Path(cfg["output_dir"])
    dest=source/"sample_reference"
    db=Path(cfg["work_dir"])/"matched.sqlite"
    marker=dest/"calls"/"reference.done.json"
    if db.exists():
        member_hash=digest(db)
    elif marker.exists():
        member_hash=json.loads(marker.read_text())["stamp"]["db"]
    else:
        raise ValueError("Sample calibration requires the matched evidence database")
    job=dict(library=source.name, target=cfg["reference"]["target"], source_run=source,
             matched_database=db,database_sha256=member_hash,reference_fasta=Path(cfg["reference"]["fasta"]),
             output_dir=dest/"calls",reference_dir=dest/"references")
    prepare(job)
    recall(job)
    write_index([job])


def run_library(cfg, resume):
    out = Path(cfg["output_dir"])
    with output_lock(out):
        run = open_run(cfg, signature(cfg)[0], versions(cfg), resume)
        if resume and completed(out, "report"):
            finish_sample_reference(cfg)
            clean_scratch(cfg, run)
            progress = out / "state/progress.json"
            if not progress.exists() or json.loads(progress.read_text()).get("stage") != "complete":
                dump_json(progress, {"stage": "complete", "updated_at": utc_now()})
            print("Reusing completed stage: report", flush=True)
            return
        check_root(cfg)
        # Resuming a partial run needs only the outstanding estimated capacity.
        work = work_path(cfg)
        used = sum(p.stat().st_size for p in work.rglob("*") if p.is_file()) if work.exists() else 0
        check_space(cfg, max(0, space_required(cfg) - used))
        start_scratch(cfg, run)
        for stage in STAGES:
            if resume and completed(out, stage):
                continue
            check_space(cfg)
            dump_json(out / "state/progress.json", {"stage": stage, "updated_at": utc_now()})
            execute_stage(cfg, stage)
        finish_sample_reference(cfg)
        clean_scratch(cfg, run)
        dump_json(out / "state/progress.json", {"stage": "complete", "updated_at": utc_now()})
        print(f"Complete: {out / 'run_manifest.json'}", flush=True)


def interrupt(signum, frame):
    raise KeyboardInterrupt(f"Received signal {signum}")


def main():
    if sys.version_info < (3, 11):
        sys.exit("Python 3.11+ is required (per-sample reference recall uses hashlib.file_digest)")
    signal.signal(signal.SIGTERM, interrupt)
    ap = argparse.ArgumentParser(description=__doc__)
    inputs = ap.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--config", help="Single library configuration")
    inputs.add_argument("--batch", help="JSON batch of independent library configurations")
    inputs.add_argument("--sample-reference", help="Second-pass batch of matched evidence for per-sample references")
    ap.add_argument("--dry-run", action="store_true", help="Show validation and resource plan without writing")
    ap.add_argument("--resume", action="store_true", help="Resume identical inputs/config/code and software")
    args = ap.parse_args()
    if args.sample_reference:
        from sample_reference import main as adapted_main
        if args.dry_run:
            from sample_reference import config_job, baseline, read_json
            config = Path(args.sample_reference)
            for entry in read_json(config)["libraries"]:
                job = config_job(config,entry)
                baseline(job)
                print(job["library"],job["analysis_interval"],job["source_run"],job["output_dir"])
            return
        return adapted_main(["--config",args.sample_reference])
    if args.batch:
        from library_batch import run_batch
        run_batch(args.batch, args.resume, args.dry_run)
        return
    cfg = load_config(args.config)
    reference, whitelist, tags = inspect_inputs(cfg, require_tools=not args.dry_run)
    if args.dry_run:
        check_root(cfg)
        print(json.dumps({"target": cfg["reference"]["target"], "reference_length": len(reference),
                          "whitelist_cells": len(whitelist), "sample_tag_lengths": {s: len(t) for s, t in tags.items()},
                          "stages": (*STAGES, "sample_reference") if cfg.get("sample_reference") else STAGES, "effective_config": cfg, "estimated_scratch_bytes": space_required(cfg)},
                         ensure_ascii=False, indent=2))
        return
    run_library(cfg, args.resume)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
