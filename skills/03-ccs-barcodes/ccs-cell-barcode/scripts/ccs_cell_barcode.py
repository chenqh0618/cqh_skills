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
from pathlib import Path
import shutil
import signal
import re
from functools import lru_cache
import sqlite3
import subprocess
import sys

from analysis_interval import resolve_interval
from barcode_core import fastq_records, load_whitelist, read_fasta, safe_name
from consensus_io import PRODUCTS, run_calls
import cluster_io
import cluster_vote
import site_flags
from lineage import DEFAULTS as LINEAGE_DEFAULTS, resolve_lineage
from haplotype import DEFAULTS as CONSENSUS_DEFAULTS, validate as validate_consensus
from cell_matching import MATCH_FIELDS, CellMatcher, check_edit_distance, valid_annotations
from sample_assignment import DEFAULTS as ASSIGNMENT_DEFAULTS, SampleMatcher, resolve_assignment
from sample_reference import ALGORITHM as REFERENCE_ALGORITHM, VoteCensus, reference_config, vote_binding
from parallel_fish import run_fish
from run_storage import (DEFAULT_ROOT, check_root, check_space, clean_scratch, open_run,
                         output_lock, space_required, start_scratch, work_path, write_json as dump_json)


ROOT = Path(__file__).resolve().parents[1]
STAGES = ("prepare", "align_bam", "extract", "match", "consensus", "report")
DEFAULTS = {
    "sample_assignment": ASSIGNMENT_DEFAULTS,
    "layout": {"tail_adapter": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
               "cell_length": 16, "umi_length": 12, "cell_orientation": "reverse_complement"},
    "filters": {"min_mapq": 20, "min_read_length": None, "max_read_length": None,
                "min_aligned_bases": None, "sample_search_bases": 100,
                "adapter_min_score": 5, "min_base_quality": 20},
    "consensus": cluster_vote.DEFAULTS,
    "site_flags": site_flags.DEFAULTS,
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
    method = cfg.setdefault("consensus_method", "cluster_vote")
    if method not in ("cluster_vote", "legacy_haplotype"):
        raise ValueError("consensus_method must be cluster_vote or legacy_haplotype")
    edits = cfg.setdefault("cell_rescue_max_edits", 1)
    if type(edits) is not int or edits not in (0, 1):
        raise ValueError("cell_rescue_max_edits must be 0 or 1")
    sections = DEFAULTS.copy()
    if method == "cluster_vote":
        if cfg.get("sample_reference") or "sample_reference_config" in cfg:
            raise ValueError("cluster_vote requires the original reference; remove sample_reference and sample_reference_config")
        cfg.setdefault("sample_reference", False)
        cfg.setdefault("review_positions", "auto")
    else:
        if "review_positions" in cfg:
            raise ValueError("Legacy mode uses lineage.exclude_positions")
        sections.pop("site_flags")
        sections.update(consensus=CONSENSUS_DEFAULTS, lineage=LINEAGE_DEFAULTS)
    allowed = {"inputs", "reference", "whitelist", "sample_tags", "output_dir", "threads", "tools", "scratch_root", "work_dir", "execution", "sample_reference", "sample_reference_config", "analysis_interval",
               "cell_rescue_max_edits", "consensus_method", "review_positions", *sections}
    if set(cfg) - allowed:
        raise ValueError(f"Unknown configuration keys: {sorted(set(cfg) - allowed)}")
    if "sample_reference" in cfg and type(cfg["sample_reference"]) is not bool:
        raise ValueError("sample_reference must be true or false")
    if cfg.get("sample_reference") or "sample_reference_config" in cfg:
        cfg["sample_reference_config"] = reference_config(cfg.get("sample_reference_config", {}))
    for name, defaults in sections.items():
        section = cfg.get(name, {})
        if not isinstance(section, dict):
            raise ValueError(f"{name} must be an object")
        if set(section) - set(defaults):
            raise ValueError(f"Unknown {name} keys: {sorted(set(section) - set(defaults))}")
        cfg[name] = {**defaults, **section}
    def resolve(value):
        p = Path(value).expanduser()
        return str((p if p.is_absolute() else path.parent / p).resolve())
    if not cfg.get("inputs") or not isinstance(cfg["inputs"], list):
        raise ValueError("inputs must be a nonempty list")
    ids = set()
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
    if path.is_relative_to(cfg["output_dir"]):
        raise ValueError("Keep the configuration outside output_dir")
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
    layout = cfg["layout"]
    for key, minimum in (("cell_length", 2), ("umi_length", 1)):
        if type(layout[key]) is not int or layout[key] < minimum:
            raise ValueError(f"{key} must be an integer >= {minimum}")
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
    if type(filters["min_base_quality"]) is not int or not 1 <= filters["min_base_quality"] <= 93:
        raise ValueError("min_base_quality must be an integer from 1 to 93")
    if method == "cluster_vote":
        cluster_vote.validate(cfg["consensus"])
        site_flags.validate(cfg["site_flags"])
    else:
        validate_consensus(cfg["consensus"])
    return cfg


@lru_cache(maxsize=64)
def count_fastq(path, size, mtime):
    return sum(1 for _ in fastq_records(path))


def fastq_counts(cfg):
    result = {}
    for item in cfg["inputs"]:
        path = Path(item["path"])
        if path.suffix.lower() != ".bam":
            stat = path.stat()
            result[item["id"]] = count_fastq(path, stat.st_size, stat.st_mtime_ns)
    return result


def inspect_inputs(cfg, require_tools=True):
    paths = [i["path"] for i in cfg["inputs"]] + [cfg["reference"]["fasta"], cfg["whitelist"]]
    if cfg["sample_tags"]:
        paths.append(cfg["sample_tags"])
    for path in paths:
        if not Path(path).is_file():
            raise ValueError(f"Input file does not exist: {path}")
        if any(Path(path).is_relative_to(Path(cfg[key])) for key in ("output_dir", "work_dir")):
            raise ValueError("Place inputs outside output_dir to keep them read-only")
    fastq_counts(cfg)
    references = read_fasta(cfg["reference"]["fasta"])
    target = cfg["reference"].get("target")
    if not target and len(references) == 1:
        target = next(iter(references))
    if target not in references:
        raise ValueError("Specify reference.target present in the FASTA (required for multiple records)")
    cfg["reference"]["target"] = safe_name(target, "target")
    cfg["analysis_interval"] = resolve_interval(cfg.get("analysis_interval"), target, references[target])
    if cfg["consensus_method"] == "cluster_vote":
        review = resolve_lineage({"exclude_positions": cfg["review_positions"]},
                                 references[target], target, cfg["analysis_interval"])
        cfg["review_positions"] = review["exclude_positions"]
    else:
        cfg["lineage"] = resolve_lineage(cfg["lineage"], references[target], target, cfg["analysis_interval"])
    tags = read_fasta(cfg["sample_tags"]) if cfg["sample_tags"] else {}
    if len(set(tags.values())) != len(tags):
        raise ValueError("Two sample names have identical sample-tag sequences")
    resolve_assignment(cfg, references[target], tags)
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


def matching_algorithms(cfg):
    """Algorithms shared by single-library and batch preflight and provenance."""
    assignment = {item["id"]: "provided" if item["sample"] is not None else "two_step"
                  for item in cfg["inputs"]}
    matching = "exact_then_one_edit" if cfg["cell_rescue_max_edits"] else "exact_only"
    if cfg["consensus_method"] == "cluster_vote":
        return {"sample_assignment": assignment, "cell_matching": matching,
                "umi_consensus": "all_clusters_equal_base_votes_v1",
                "cell_consensus": "largest_by_consensus_count_dual_fraction_v1",
                "site_flags": "post_call_cell_frequencies_v1"}
    algorithms = {"sample_assignment": assignment, "cell_matching": matching,
                  "umi_consensus": "acgt_guarded_whole_pattern", "cell_consensus": "joint_umi_rna_likelihood",
                  "lineage": "acgt_site_and_joint_witness_v2",
                  "recurrence": "separated_umi_joint_positives_q30"}
    if cfg.get("sample_reference"):
        algorithms["sample_reference"] = REFERENCE_ALGORITHM
    return algorithms


def signature(cfg):
    small = [cfg["reference"]["fasta"], cfg["whitelist"]]
    if cfg["sample_tags"]:
        small.append(cfg["sample_tags"])
    sources = [file_record(p, True) for p in
               [*sorted((ROOT / "scripts").glob("*.py")), ROOT / "workflow/Snakefile",
                ROOT / "assets/references/manifest.json"]]
    data = {"config": cfg, "algorithms": matching_algorithms(cfg), "inputs": [file_record(i["path"]) for i in cfg["inputs"]],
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
        with log.open(errors="replace") as output:
            if any(re.search(r"\bskipping (a )?chunk\b|\b(?:ERROR|FATAL):", line, re.I)
                   for line in output):
                raise ValueError(f"Alignment reported lost data or an error: {log}")
        pysam.quickcheck(str(bam))
        files.extend(["work/" + bam.name, "work/" + bam.name + ".bai"])
    dump_json(out / "state/fastq_counts.json", fastq_counts(cfg))
    return [*files, "state/fastq_counts.json"]


def extract(cfg):
    from evidence_parallel import extract as parallel_extract
    reference = read_fasta(cfg["reference"]["fasta"])[cfg["reference"]["target"]]
    return parallel_extract(cfg, reference, signature(cfg)[0])


def index_tails(db, path, min_score):
    """Keep only distinct, eligible forward tail spans, indexed by read."""
    db.execute("CREATE TABLE tails (read_key TEXT, start INTEGER, stop INTEGER, "
               "PRIMARY KEY(read_key, start, stop)) WITHOUT ROWID")
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != HIT_FIELDS:
            raise ValueError(f"Unexpected seqkit fish output; inspect {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed seqkit fish row in {path}: {row}")
            if row["Strand"] == "+" and float(row["MapQual"]) >= min_score:
                db.execute("INSERT INTO tails VALUES (?,?,?) ON CONFLICT DO NOTHING",
                           (row["Ref"], int(row["RefStart"]), int(row["RefEnd"])))
    db.commit()


def match_cell(db, matcher, key, seq, sample):
    spans = db.execute("SELECT start, stop FROM tails WHERE read_key=? LIMIT 2", (key,)).fetchall()
    if not spans:
        return None, "no_tail_adapter"
    if len(spans) > 1:
        return None, "multiple_tail_adapters"
    start, stop = spans[0]
    if not 0 <= start < stop <= len(seq):
        raise ValueError(f"Invalid tail coordinates for {key}")
    identity, reason = matcher.match(seq, start, sample)
    if identity:
        identity["tail_start_0based"] = start
    return identity, reason


def window_quality(seq, qual, identity, call, adapter):
    """Audit the actual identity windows, including equivalent rescue lengths."""
    stop = identity["tail_start_0based"]
    umi = identity["umi"]
    barcode_min = []
    umi_min = []
    for length in map(int, identity["cell_match_lengths"].split(",")):
        end = stop - length
        left = end - len(umi)
        if left < 0 or seq[left:end] != umi or len(seq) != len(qual):
            raise ValueError("Inconsistent matched UMI or per-base quality")
        umi_min.append(ord(min(qual[left:end])) - 33)
        barcode_min.append(ord(min(qual[end:stop])) - 33)
    tag_min = ""
    if call.tag:
        start = call.tag_start
        if start is None or seq[start:start + len(call.tag)] != call.tag:
            raise ValueError("Sample tag and oriented sequence disagree")
        tag_min = ord(min(qual[start:start + len(call.tag)])) - 33
    prefix = adapter[:10]
    return dict(tag_min_q=tag_min, umi_min_q=min(umi_min), cell_min_q=min(barcode_min),
                tail_prefix_exact=int(seq.startswith(prefix, stop)))


def match(cfg):
    out, work = Path(cfg["output_dir"]), Path(cfg["work_dir"])
    _, whitelist, tags = inspect_inputs(cfg)
    sample_matcher = SampleMatcher(cfg, tags)
    alignment_counts = json.loads((out / "state/alignment_counts.json").read_text())
    tails = work / "tail_hits.tsv"
    score = cfg["filters"]["adapter_min_score"]
    if alignment_counts.get("retained", 0):
        run_fish(cfg, [cfg["tools"]["seqkit"], "fish", "-a", "-q", str(score), "-F", cfg["layout"]["tail_adapter"]],
                 work / "normalized.fastq.gz", out / "logs/tail_fish.stdout.log", tails)
    else:
        tails.write_text("\t".join(HIT_FIELDS) + "\n")
    hitdb_path = work / "tail_hits.sqlite"
    hitdb_path.unlink(missing_ok=True)
    hits = sqlite3.connect(hitdb_path)
    index_tails(hits, tails, score)
    cell_matcher = CellMatcher(cfg["layout"], whitelist, cfg["cell_rescue_max_edits"])
    source = sqlite3.connect((work / "aligned.sqlite").as_uri() + "?mode=ro", uri=True)
    source.row_factory = sqlite3.Row
    dest_path = work / "matched.sqlite"
    dest_path.unlink(missing_ok=True)
    dest = sqlite3.connect(dest_path)
    dest.execute("CREATE TABLE evidence (read_key TEXT PRIMARY KEY, cell_key TEXT, umi TEXT, "
                 "coverage TEXT, variants TEXT, qualities BLOB NOT NULL, grade INTEGER NOT NULL CHECK(grade IN (1,2)), "
                 "tag_length INTEGER NOT NULL CHECK(tag_length=0 OR tag_length BETWEEN 4 AND 11))")
    mapping_fields = ["read_key", "input_id", "read_id", "sample", "cell_id", "cell_key", "cell_barcode",
                      "cell_barcode_raw", "umi", "target", "ref_start", "ref_end", "mapq", *MATCH_FIELDS,
                      "sample_method", "tag_length", "tail_start_0based", "tag_min_q", "umi_min_q",
                      "cell_min_q", "tail_prefix_exact", "cell_edit_distance"]
    counts, assignments, matched = Counter(), Counter(), Counter()
    cell_summary = Counter()
    with gzip.open(out / "matched_reads.fastq.gz", "wt", compresslevel=3) as fq, \
            gzip.open(out / "read_cell_map.tsv.gz", "wt", compresslevel=3) as mapping, \
            gzip.open(out / "sample_assignment.tsv.gz", "wt", compresslevel=3) as assignment, \
            gzip.open(out / "matching_audit.tsv.gz", "wt", compresslevel=3) as audit:
        mw = writer(mapping, mapping_fields)
        aw = csv.writer(audit, delimiter="\t", lineterminator="\n")
        aw.writerow(["read_key", "sample", "reason", *MATCH_FIELDS])
        sw = csv.writer(assignment, delimiter="\t", lineterminator="\n")
        sw.writerow(["read_key", "sample", "method", "reason", "tag_length", "observed_tag",
                     "tag_start_0based", "primer_start_0based", "cell_result"])
        # The merge writes both streams in input/chunk order. Check the identity
        # before joining them, and avoid a random SQLite lookup per read.
        records = source.execute("SELECT * FROM reads ORDER BY rowid")
        sequences = fastq_records(work / "normalized.fastq.gz")
        for record, read in itertools.zip_longest(records, sequences):
            if record is None or read is None or record["read_key"] != read[0]:
                raise ValueError("Normalized FASTQ and alignment evidence disagree")
            key, seq, qual = read
            call = sample_matcher.assign(seq, record["sample"])
            sample, reason = call.sample, call.reason
            identity = None
            if sample is not None:
                identity, reason = match_cell(hits, cell_matcher, key, seq, sample)
            annotation = tuple(identity[k] for k in MATCH_FIELDS) if identity else ("", "", "")
            aw.writerow((key, sample or "", reason, *annotation))
            cell_summary[sample or "", call.method, len(call.tag) or 0, reason, *annotation] += 1
            group = (sample or "", call.method, call.reason, len(call.tag) or "")
            assignments[group] += 1
            sw.writerow((key, *group, call.tag, call.tag_start, call.primer_start,
                         reason if sample is not None else ""))
            counts[reason] += 1
            if identity is None:
                continue
            matched[group] += 1
            start, end = record["qstart"], record["qend"]
            fq.write(f"@{key}\n{seq[start:end]}\n+\n{qual[start:end]}\n")
            row = {k: record[k] for k in ("read_key", "input_id", "read_id", "ref_start", "ref_end", "mapq")}
            row.update(identity)
            row["target"] = cfg["reference"]["target"]
            row.update(sample_method=call.method, tag_length=len(call.tag) or "")
            row.update(window_quality(seq, qual, identity, call, cfg["layout"]["tail_adapter"]))
            row["cell_edit_distance"] = check_edit_distance(row, cfg["layout"], cfg["cell_rescue_max_edits"])
            mw.writerow(row)
            dest.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?)",
                         (key, identity["cell_key"], identity["umi"], record["coverage"], record["variants"],
                          record["qualities"], identity["cell_match_grade"], len(call.tag)))
            if counts["matched"] % 10000 == 0:
                dest.commit()
    dest.execute("CREATE INDEX by_cell_umi ON evidence(cell_key,umi,read_key)")
    dest.commit()
    for db in (source, hits, dest):
        db.close()
    with (out / "sample_assignment_summary.tsv").open("w") as summary:
        sw = csv.writer(summary, delimiter="\t", lineterminator="\n")
        sw.writerow(["sample", "method", "reason", "tag_length", "reads", "matched_reads"])
        for group, total in sorted(assignments.items()):
            sw.writerow((*group, total, matched[group]))
    with (out / "cell_matching_summary.tsv").open("w") as summary:
        sw = csv.writer(summary, delimiter="\t", lineterminator="\n")
        sw.writerow(["sample", "sample_method", "tag_length", "reason", *MATCH_FIELDS, "reads"])
        for (sample, method, length, *outcome), total in sorted(cell_summary.items()):
            sw.writerow((sample, method, length or "", *outcome, total))
    dump_json(out / "state/matching_counts.json", dict(counts))
    return ["matched_reads.fastq.gz", "read_cell_map.tsv.gz", "matching_audit.tsv.gz",
            "sample_assignment.tsv.gz", "sample_assignment_summary.tsv", "cell_matching_summary.tsv", "work/matched.sqlite",
            "state/matching_counts.json", "work/tail_hits.tsv"]


def consensus(cfg):
    out = Path(cfg["output_dir"])
    reference, whitelist, _ = inspect_inputs(cfg)
    if cfg["consensus_method"] == "cluster_vote":
        counts, metrics = cluster_io.run_cluster_calls(
            out, Path(cfg["work_dir"]) / "matched.sqlite",
            sorted(whitelist.values(), key=lambda c: c["cell_key"]),
            reference, cfg["reference"]["target"], cfg["analysis_interval"], cfg["consensus"],
            cfg["site_flags"], cfg["review_positions"], cfg["filters"]["min_base_quality"])
        dump_json(out / "state/cell_counts.json", dict(counts))
        dump_json(out / "state/consensus_counts.json", dict(metrics))
        return [*cluster_io.PRODUCTS, "state/cell_counts.json", "state/consensus_counts.json"]
    votes = VoteCensus() if cfg.get("sample_reference") else None
    counts, metrics = run_calls(
        out, Path(cfg["work_dir"]) / "matched.sqlite",
        sorted(whitelist.values(), key=lambda c: c["cell_key"]),
        reference, cfg["reference"]["target"], cfg["analysis_interval"], cfg["consensus"],
        observe_cell=votes.observe if votes is not None else None,
        min_bq=cfg["filters"]["min_base_quality"], lineage=cfg["lineage"])
    dump_json(out / "state/cell_counts.json", dict(counts))
    dump_json(out / "state/consensus_counts.json", dict(metrics))
    files = [*PRODUCTS, "state/cell_counts.json", "state/consensus_counts.json"]
    if votes is not None:
        binding = vote_binding(signature(cfg)[0], digest(Path(cfg["work_dir"]) / "matched.sqlite"),
                               cfg, digest(out / "cell_stats.tsv"))
        dump_json(out / "state/reference_votes.json", {**votes.snapshot(len(reference)), "binding": binding})
        files.append("state/reference_votes.json")
    return files


def audited_matches(handle, outcomes):
    """Retained read order is shared by the audit, filtered map and FASTQ."""
    reader = csv.reader(handle, delimiter="\t")
    if next(reader, []) != ["read_key", "sample", "reason", *MATCH_FIELDS]:
        raise ValueError("Unexpected matching audit header")
    for key, sample, reason, grade, kind, lengths in reader:
        outcomes[sample, reason, grade, kind, lengths] += 1
        if reason == "matched":
            yield key, sample, grade, kind, lengths


def verify_cell_summary(cfg, outcomes, match_counts, sample_counts):
    """Check the two independent groupings before releasing scratch."""
    expected, reasons, methods = Counter(), Counter(), Counter()
    grades, types = Counter({"1": 0, "2": 0}), Counter()
    allowed = valid_annotations(cfg)
    with (Path(cfg["output_dir"]) / "cell_matching_summary.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample, reason, n = row["sample"], row["reason"], int(row["reads"])
            grade, kind, lengths = (row[k] for k in MATCH_FIELDS)
            if n <= 0:
                raise ValueError("Invalid cell matching summary count")
            if reason == "matched":
                if not sample or (grade, kind, lengths) not in allowed:
                    raise ValueError("Invalid cell match grade, edit type or length")
                grades[grade] += n
                types[kind] += n
            elif grade or kind or lengths:
                raise ValueError("Unmatched read cannot have a cell match grade")
            reasons[reason] += n
            methods[sample, row["sample_method"], row["tag_length"], reason == "matched"] += n
            expected[sample, reason, grade, kind, lengths] += n
    if outcomes != expected or reasons != Counter(match_counts) or methods != sample_counts:
        raise ValueError("QC mismatch: cell matching summary disagrees with audit or assignments")
    return {"cell_match_grade": dict(grades), "cell_match_type": dict(types)}


def report(cfg):
    out = Path(cfg["output_dir"])
    groups = {name: json.loads((out / f"state/{name}_counts.json").read_text())
              for name in ("alignment", "matching", "cell", "consensus")}
    align_counts, match_counts = groups["alignment"], groups["matching"]
    if sum(match_counts.values()) != align_counts.get("retained", 0):
        raise ValueError("QC mismatch: retained alignments != matching outcomes")
    methods, assigned_matches, sample_counts = Counter(), Counter(), Counter()
    with (out / "sample_assignment_summary.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            reads, matched = int(row["reads"]), int(row["matched_reads"])
            if not 0 <= matched <= reads or (matched and not row["sample"]):
                raise ValueError("QC mismatch: invalid sample assignment totals")
            methods[row["method"]] += reads
            group = (row["sample"], row["method"], row["tag_length"])
            sample_counts[(*group, True)] += matched
            sample_counts[(*group, False)] += reads - matched
            if matched:
                assigned_matches[row["sample"]] += matched
    if sum(methods.values()) != align_counts.get("retained", 0):
        raise ValueError("QC mismatch: retained alignments != sample assignments")
    groups["sample_assignment"] = dict(methods)
    reference_length = len(read_fasta(cfg["reference"]["fasta"])[cfg["reference"]["target"]])
    clustered = cfg["consensus_method"] == "cluster_vote"
    if clustered:
        cluster_io.verify_summary(out, cfg, groups, reference_length)
    total_cell_reads = total_umis = joint_umis = 0
    statuses = Counter()
    with (out / "cell_stats.tsv").open() as handle, gzip.open(out / "cell_consensus.fasta.gz", "rt") as fasta:
        for row in csv.DictReader(handle, delimiter="\t"):
            total_cell_reads += int(row["n_reads"])
            total_umis += int(row["n_umis"])
            if not clustered:
                joint_umis += int(row["n_complete"])
            statuses[row["status"]] += 1
            if row["status"] == "pass":
                header = fasta.readline().split()
                seq = fasta.readline().strip()
                if (not header or header[0] != ">" + row["cell_key"]
                        or len(seq) != reference_length or set(seq) - set("ACGTN")
                        or len(seq) - seq.count("N") != int(row["resolved_bases"])):
                    raise ValueError("Cell FASTA and passing cell identifiers disagree")
        if fasta.readline() or statuses != groups["cell"]:
            raise ValueError("Cell FASTA or cell status totals disagree")
    if total_cell_reads != match_counts.get("matched", 0):
        raise ValueError("QC mismatch: matched reads != summed cell read counts")
    mapped_samples, outcomes, windows, sources = Counter(), Counter(), Counter(), Counter()
    with gzip.open(out / "read_cell_map.tsv.gz", "rt") as handle, \
            gzip.open(out / "matching_audit.tsv.gz", "rt") as audit:
        mappings = csv.DictReader(handle, delimiter="\t")
        fq_iter = fastq_records(out / "matched_reads.fastq.gz")
        audited = audited_matches(audit, outcomes)
        for row, record, call in itertools.zip_longest(mappings, fq_iter, audited):
            if row is None or record is None or row["read_key"] != record[0]:
                raise ValueError("FASTQ and read-cell mapping disagree")
            if call != (row["read_key"], row["sample"], *(row[k] for k in MATCH_FIELDS)):
                raise ValueError("Cell match annotation differs between mapping and audit")
            if (row["sample_method"] == "provided" and row["tag_length"] != ""
                    or row["sample_method"] == "exact" and row["tag_length"] != "11"
                    or row["sample_method"] == "primer_suffix" and not 4 <= int(row["tag_length"]) <= 10
                    or row["sample_method"] not in ("provided", "exact", "primer_suffix")
                    or any(not 0 <= int(row[k]) <= 93 for k in ("umi_min_q", "cell_min_q"))):
                raise ValueError("QC mismatch: invalid mapped sample method, tag length or window quality")
            if int(row["cell_edit_distance"]) != int(row["cell_match_grade"]) - 1:
                raise ValueError("QC mismatch: invalid cell edit distance")
            mapped_samples[row["sample"]] += 1
            sources[row["sample"], row["sample_method"], row["tag_length"]] += 1
            if row["cell_match_grade"] == "1" and row["sample_method"] in ("exact", "provided"):
                windows["full_or_provided_grade1"] += 1
                if row["tail_prefix_exact"] == "1":
                    windows["exact_tail_prefix"] += 1
                    if min(int(row["umi_min_q"]), int(row["cell_min_q"])) >= 20:
                        windows["exact_tail_prefix_umi_cell_q20"] += 1
    if mapped_samples != assigned_matches:
        raise ValueError("QC mismatch: per-sample matches != read mapping")
    expected_sources = Counter({(s, method, length): n for (s, method, length, matched), n in
                                 sample_counts.items() if matched})
    if sources != expected_sources:
        raise ValueError("QC mismatch: mapped sample tag strata disagree with assignment totals")
    if sum(mapped_samples.values()) != total_cell_reads:
        raise ValueError("QC mismatch: read mapping count != cell read count")
    groups.update(verify_cell_summary(cfg, outcomes, match_counts, sample_counts))
    groups["identity_windows"] = dict(windows)
    metrics = Counter(groups["consensus"])
    if (metrics["reads"] != total_cell_reads or metrics["umis"] != total_umis
            or (not clustered and (metrics["joint_umis"] != joint_umis or joint_umis > total_umis))
            or any(metrics[f"grade{g}_reads"] != n for g, n in groups["cell_match_grade"].items())):
        raise ValueError("QC mismatch: haplotype evidence, grades or UMI totals disagree")
    with open(out / "qc_summary.tsv", "w") as handle:
        w = writer(handle, ["stage", "metric", "count"])
        for stage, counts in groups.items():
            w.writerows({"stage": stage, "metric": key, "count": value} for key, value in sorted(counts.items()))
    provenance = json.loads((out / "state/provenance.json").read_text())
    files = [file_record(p) for p in sorted(out.iterdir()) if p.is_file() and p.name != "run_manifest.json"]
    votes_hash = None
    if cfg.get("sample_reference"):
        if not completed(out, "consensus"):
            raise ValueError("Changed consensus or reference votes before report")
        votes_hash = digest(out / "state/reference_votes.json")
    dump_json(out / "state/primary_manifest.json", {**provenance, "primary_completed_at": utc_now(),
                                         "status": "primary_complete", "votes_sha256": votes_hash,
                                         "qc": groups, "outputs": files,
                                         "input_hash_policy": "CCS: path/size/mtime; small references/config/code: SHA256"})
    # This checkpoint remains verifiable after the entire SSD directory is gone.
    return [Path(f["path"]).name for f in files] + [
        "state/primary_manifest.json", "state/provenance.json", "state/alignment_counts.json",
        "state/fastq_counts.json",
        "state/matching_counts.json", "state/cell_counts.json", "state/consensus_counts.json",
    ] + (["state/reference_votes.json"] if cfg.get("sample_reference") else []) + [
        str(p.relative_to(out)) for p in sorted((out / "logs").glob("*.log"))]


def artifact_path(cfg, value):
    if value.startswith("work/"):
        return Path(cfg["work_dir"]) / value[5:]
    return Path(cfg["output_dir"]) / value


def completed(out, stage):
    path = out / f"state/{stage}.done.json"
    if not path.exists():
        return False
    state = json.loads(path.read_text())
    if not state.get("files"):
        return False
    for item in state["files"]:
        p = Path(item["path"])
        if not p.is_file() or file_record(p, "sha256" in item) != item:
            return False
    return True


def reusable_report(out, sample_reference):
    # A missing calibrated product after scratch cleanup needs the matched
    # database rebuilt by the usual stage loop, not a database-free recall.
    return completed(out, "report") and (not sample_reference or completed(out, "sample_reference"))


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
    for name in ("state/sample_reference.done.json", "state/delivery.done.json", "run_manifest.json"):
        (out / name).unlink(missing_ok=True)
    print(f"[{utc_now()}] {stage}", flush=True)
    files = globals()[stage](cfg)
    dump_json(out / f"state/{stage}.done.json",
              {"completed_at": utc_now(), "files": [file_record(artifact_path(cfg, f),
                    f.endswith(".json") or stage == "report") for f in files]})


def finish_sample_reference(cfg):
    if not cfg.get("sample_reference"):
        return
    from sample_reference import prepare, write_index
    from sample_recall import recall
    source=Path(cfg["output_dir"])
    dest=source/"sample_reference"
    db=Path(cfg["work_dir"])/"matched.sqlite"
    if not db.is_file():
        raise ValueError("Sample calibration requires the matched evidence database")
    member_hash = digest(db)
    job=dict(_native=True, library=source.name, target=cfg["reference"]["target"], source_run=source,
             matched_database=db,database_sha256=member_hash,reference_fasta=Path(cfg["reference"]["fasta"]),
             sample_reference_config=cfg["sample_reference_config"],
             output_dir=dest/"calls",reference_dir=dest/"references")
    prepare(job, vote_path=source/"state/reference_votes.json")
    recall(job)
    write_index([job])
    dump_json(source / "state/sample_reference.done.json",
              {"completed_at": utc_now(), "files": [file_record(p, True) for p in sorted(dest.rglob("*"))
                                                    if p.is_file() and "previous" not in p.relative_to(dest).parts]})


def publish_manifest(cfg):
    out = Path(cfg["output_dir"])
    if completed(out, "delivery"):
        return
    record = json.loads((out / "state/primary_manifest.json").read_text())
    cleanup = json.loads((out / "state/cleanup.done.json").read_text())
    if cleanup != {"signature": record["signature"], "scratch_state": "cleaned"}:
        raise ValueError("Scratch cleanup has not completed")
    if cfg.get("sample_reference"):
        receipt = json.loads((out / "state/sample_reference.done.json").read_text())
        record["sample_reference_outputs"] = receipt["files"]
        record["sample_reference_qc"] = json.loads(
            (out / "sample_reference/calls/recall.done.json").read_text())["consensus"]
    record.update(status="complete", completed_at=utc_now(), scratch_state="cleaned")
    dump_json(out / "run_manifest.json", record)
    dump_json(out / "state/delivery.done.json",
              {"files": [file_record(out / "run_manifest.json", True)]})


def run_library(cfg, resume):
    out = Path(cfg["output_dir"])
    with output_lock(out):
        run = open_run(cfg, signature(cfg)[0], versions(cfg), resume)
        if resume and reusable_report(out, cfg.get("sample_reference")):
            clean_scratch(cfg, run)
            publish_manifest(cfg)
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
        (out / "run_manifest.json").unlink(missing_ok=True)
        (out / "state/delivery.done.json").unlink(missing_ok=True)
        for stage in STAGES:
            if resume and completed(out, stage):
                continue
            check_space(cfg)
            dump_json(out / "state/progress.json", {"stage": stage, "updated_at": utc_now()})
            execute_stage(cfg, stage)
        finish_sample_reference(cfg)
        clean_scratch(cfg, run)
        publish_manifest(cfg)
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
        return adapted_main(["--config", args.sample_reference] + (["--dry-run"] if args.dry_run else []))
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
                          "algorithms": matching_algorithms(cfg),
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
