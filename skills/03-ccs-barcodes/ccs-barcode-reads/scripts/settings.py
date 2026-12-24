"""Configuration and immutable identities for one recode target per library."""
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

from analysis_interval import resolve_interval
from barcode_core import load_whitelist, read_fasta, safe_name
from sample_assignment import DEFAULTS as ASSIGNMENT_DEFAULTS, resolve_assignment
from hmf import design_summary, fi_tags, profile
from run_storage import DEFAULT_ROOT, file_record, work_path


ROOT = Path(__file__).resolve().parents[1]
DEFAULTS = {
    "sample_assignment": ASSIGNMENT_DEFAULTS,
    "layout": {"tail_adapter": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
               "cell_length": 16, "umi_length": 12, "cell_orientation": "reverse_complement"},
    "filters": {"min_mapq": 20, "min_read_length": None, "max_read_length": None,
                "min_aligned_bases": None, "sample_search_bases": 100,
                "adapter_min_score": 5, "min_base_quality": 20},
    "reference_estimation": {"trim_top_fraction": 0.1, "min_coverage": 0.5, "alt_frequency": 0.8,
                             "min_callable_umis": 100, "min_alt_cells": 3},
}


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def load_config(path):
    path = Path(path).resolve()
    cfg = json.loads(path.read_text(), object_pairs_hook=unique_keys)
    if not isinstance(cfg, dict):
        raise ValueError("Configuration must be an object")
    for key in ("reference", "whitelist", "output_dir"):
        if not cfg.get(key):
            raise ValueError(f"Missing required configuration key: {key}")
    cfg["library"] = safe_name(cfg.get("library", path.stem), "library")
    edits = cfg.setdefault("cell_rescue_max_edits", 1)
    if type(edits) is not int or edits not in (0, 1):
        raise ValueError("cell_rescue_max_edits must be 0 or 1")
    allowed = {"library", "inputs", "reference", "whitelist", "sample_tags", "output_dir", "threads", "tools",
               "scratch_root", "work_dir", "execution", "analysis_interval", "exclude_intervals",
               "cell_rescue_max_edits", *DEFAULTS}
    if set(cfg) - allowed:
        raise ValueError(f"Unknown configuration keys: {sorted(set(cfg) - allowed)}")
    sections = DEFAULTS.copy()
    ref = cfg["reference"]
    if not isinstance(ref, dict) or set(ref) - {"builtin", "fasta", "target"}:
        raise ValueError("reference accepts builtin, or fasta with optional target")
    if bool(ref.get("builtin")) == bool(ref.get("fasta")):
        raise ValueError("Specify exactly one of reference.builtin or reference.fasta")
    if ref.get("builtin"):
        preset = profile(ref["builtin"])
        if ref.get("target") not in (None, preset["target"]):
            raise ValueError(f"Built-in {ref['builtin']} has target {preset['target']}")
        cfg["reference"] = {"fasta": preset["fasta"], "target": preset["target"]}
        sections["layout"] = preset["layout"]
        sections["sample_assignment"] = dict(ASSIGNMENT_DEFAULTS, tag_length=preset["tag_length"],
                                             primer=preset["sample_primer"])
        cfg.setdefault("analysis_interval", preset["cdna_analysis_interval"])
    for name, defaults in sections.items():
        section = cfg.get(name, {})
        if not isinstance(section, dict):
            raise ValueError(f"{name} must be an object")
        if set(section) - set(defaults):
            raise ValueError(f"Unknown {name} keys: {sorted(set(section) - set(defaults))}")
        cfg[name] = {**defaults, **section}
    def resolve(value):
        if not isinstance(value, str) or not value:
            raise ValueError("Expected a nonempty path")
        p = Path(value).expanduser()
        return str((p if p.is_absolute() else path.parent / p).resolve())
    if not cfg.get("inputs") or not isinstance(cfg["inputs"], list):
        raise ValueError("inputs must be a nonempty list")
    ids, identities = set(), set()
    for item in cfg["inputs"]:
        if not isinstance(item, dict) or not {"path", "id"} <= item.keys() or set(item) - {"id", "path", "sample"}:
            raise ValueError("Each input accepts only id, path and sample")
        if safe_name(item["id"], "input") in ids:
            raise ValueError("Input IDs must be unique and contain letters, digits, dot, dash or underscore")
        ids.add(item["id"])
        item["path"] = resolve(item["path"])
        if not item["path"].lower().endswith(".bam"):
            raise ValueError("CCS input must be BAM")
        stat = Path(item["path"]).stat()
        identity = stat.st_dev, stat.st_ino
        if identity in identities:
            raise ValueError("Repeated input BAM")
        identities.add(identity)
        item.setdefault("sample", None)
        if item["sample"] is not None:
            safe_name(item["sample"], "sample")
    if not ref.get("builtin"):
        cfg["reference"]["fasta"] = resolve(ref["fasta"])
    cfg["whitelist"] = resolve(cfg["whitelist"])
    if not isinstance(cfg.get("sample_tags"), dict):
        cfg["sample_tags"] = resolve(cfg["sample_tags"]) if cfg.get("sample_tags") else None
    if not isinstance(cfg["output_dir"], str):
        raise ValueError("output_dir must be a path")
    output = Path(cfg["output_dir"]).expanduser()
    if (path.parent / output).is_symlink():
        raise ValueError("output_dir cannot be a symlink")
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
    if path.is_relative_to(work):
        raise ValueError("Keep the configuration outside the scratch work directory")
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
    if not isinstance(layout["tail_adapter"], str):
        raise ValueError("tail_adapter must be a string")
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
        if key == "adapter_min_score" and type(value) is float and math.isfinite(value) and value >= 0:
            continue
        if type(value) is not int or value < 0:
            raise ValueError(f"Invalid filter {key}: {value}")
    if not isinstance(filters["sample_search_bases"], int) or filters["sample_search_bases"] < 1:
        raise ValueError("sample_search_bases must be a positive integer")
    if (filters["min_read_length"] is not None and filters["max_read_length"] is not None
            and filters["min_read_length"] > filters["max_read_length"]):
        raise ValueError("min_read_length exceeds max_read_length")
    if type(filters["min_base_quality"]) is not int or not 1 <= filters["min_base_quality"] <= 93:
        raise ValueError("min_base_quality must be an integer from 1 to 93")
    if filters["min_mapq"] > 255:
        raise ValueError("min_mapq exceeds the BAM MAPQ range")
    est = cfg["reference_estimation"]
    for field in ("min_callable_umis", "min_alt_cells"):
        if type(est[field]) is not int or est[field] < 1:
            raise ValueError(f"{field} must be a positive integer")
    for field in ("trim_top_fraction", "min_coverage", "alt_frequency"):
        if type(est[field]) not in (int, float) or not math.isfinite(est[field]) or not 0 <= est[field] <= 1:
            raise ValueError(f"Invalid fraction: {field}")
    if est["trim_top_fraction"] >= 1 or est["min_coverage"] == 0 or est["alt_frequency"] < 0.5:
        raise ValueError("Require trim_top_fraction < 1, min_coverage > 0 and alt_frequency >= 0.5")
    return cfg


def inspect_inputs(cfg, require_tools=True):
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("BAM processing requires Python with pysam") from exc
    paths = [i["path"] for i in cfg["inputs"]] + [cfg["reference"]["fasta"], cfg["whitelist"]]
    if isinstance(cfg["sample_tags"], str):
        paths.append(cfg["sample_tags"])
    for path in paths:
        if not Path(path).is_file():
            raise ValueError(f"Input file does not exist: {path}")
        if any(Path(path).is_relative_to(Path(cfg[key])) for key in ("output_dir", "work_dir")):
            raise ValueError("Place inputs outside output_dir to keep them read-only")
    for item in cfg["inputs"]:
        with pysam.AlignmentFile(item["path"], "rb", check_sq=False) as bam:
            if not bam.is_bam:
                raise ValueError(f"Expected BAM input: {item['path']}")
            for group in bam.header.to_dict().get("RG", []):
                if "READTYPE=SUBREAD" in group.get("DS", "").upper():
                    raise ValueError("Raw subreads cannot be used in place of CCS")
            first = next(bam, None)
            if first is None or not first.is_unmapped or first.is_secondary or first.is_supplementary:
                raise ValueError(f"Expected nonempty unmapped primary CCS input: {item['path']}")
    references = read_fasta(cfg["reference"]["fasta"])
    target = cfg["reference"].get("target")
    if not target and len(references) == 1:
        target = next(iter(references))
    if target not in references:
        raise ValueError("Specify reference.target present in the FASTA (required for multiple records)")
    cfg["reference"]["target"] = safe_name(target, "target")
    cfg["analysis_interval"] = resolve_interval(cfg.get("analysis_interval"), target, references[target])
    excluded = cfg.setdefault("exclude_intervals", [])
    if not isinstance(excluded, list):
        raise ValueError("exclude_intervals must contain [first,last] pairs")
    for interval in excluded:
        if not isinstance(interval, list):
            raise ValueError("exclude_intervals must contain [first,last] pairs")
        resolve_interval(interval, target, references[target])
    if isinstance(cfg["sample_tags"], dict):
        tags = fi_tags(cfg["sample_tags"], cfg["reference"])
    else:
        tags = read_fasta(cfg["sample_tags"]) if cfg["sample_tags"] else {}
    for name in tags:
        safe_name(name, "sample")
    if tags and all(i["sample"] is not None for i in cfg["inputs"]):
        raise ValueError("Omit sample_tags for fully preassigned libraries")
    if len(set(tags.values())) != len(tags):
        raise ValueError("Two sample names have identical sample-tag sequences")
    resolve_assignment(cfg, references[target], tags)
    samples = set(tags) | {i["sample"] for i in cfg["inputs"] if i["sample"]}
    whitelist = load_whitelist(cfg["whitelist"], cfg["layout"]["cell_length"], samples)
    missing = samples - {row["sample"] for row in whitelist.values()}
    if missing:
        raise ValueError(f"Samples absent from whitelist: {sorted(missing)}")
    extra = {row["sample"] for row in whitelist.values()} - samples
    if extra:
        raise ValueError(f"Whitelist samples absent from this library: {sorted(extra)}")
    tools = {}
    configured_tools = cfg.get("tools", {})
    if not isinstance(configured_tools, dict) or set(configured_tools) - {"pbmm2", "seqkit"}:
        raise ValueError("tools accepts only pbmm2 and seqkit")
    for name in ("pbmm2", "seqkit"):
        executable = configured_tools.get(name, name)
        if not isinstance(executable, str) or not executable:
            raise ValueError(f"Expected a tool name or path for {name}")
        if "/" in executable:
            executable = str(Path(executable).expanduser())
            if not Path(executable).is_absolute():
                raise ValueError(f"Use an absolute tool path or a command name: {executable}")
        found = shutil.which(executable)
        if not found and require_tools:
            raise ValueError(f"Required executable not found: {executable}")
        tools[name] = found or executable
    cfg["tools"] = tools
    return references[target], whitelist, tags


def matching_algorithms(cfg):
    """Algorithms shared by single-library and batch preflight and provenance."""
    assignment = {item["id"]: "provided" if item["sample"] is not None else "two_step"
                  for item in cfg["inputs"]}
    matching = "exact_then_one_edit" if cfg["cell_rescue_max_edits"] else "exact_only"
    return {"sample_assignment": assignment, "cell_matching": matching, "hmf_cdna": design_summary(cfg),
            "sample_reference": "depth_trimmed_reads_v1", "umi_audit": "strict_majority_per_site_v1"}


def signature(cfg):
    small = [cfg["reference"]["fasta"], cfg["whitelist"]]
    if isinstance(cfg["sample_tags"], str):
        small.append(cfg["sample_tags"])
    sources = [file_record(p, True) for p in
               [*sorted((ROOT / "scripts").glob("*.py")),
                ROOT / "assets/references/manifest.json"]]
    data = {"config": cfg, "algorithms": matching_algorithms(cfg), "inputs": [file_record(i["path"]) for i in cfg["inputs"]],
            "reference_and_whitelist": [file_record(p, True) for p in small], "code": sources}
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest(), data


def versions(cfg):
    import pysam
    result = {"python": sys.version, "pysam": pysam.__version__}
    for name, executable in cfg["tools"].items():
        args = [executable, "version"] if name == "seqkit" else [executable, "--version"]
        result[name] = subprocess.check_output(args, stderr=subprocess.STDOUT, text=True).strip()
    return result
