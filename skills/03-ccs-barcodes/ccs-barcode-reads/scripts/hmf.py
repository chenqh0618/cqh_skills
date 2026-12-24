"""HMF cDNA structures and raw reference sequences bundled with this skill."""
import hashlib
import json
from pathlib import Path

from barcode_core import read_fasta, reverse_complement, safe_name
from run_storage import digest


BUNDLE = Path(__file__).resolve().parents[1] / "assets/references"


def catalog():
    return json.loads((BUNDLE / "manifest.json").read_text())


def bundled_entry(target, sequence):
    """A name by itself cannot identify the primer or cDNA coordinates of an external FASTA."""
    entry = catalog()["references"].get(target.lower(), {})
    if entry.get("sequence_sha256") == hashlib.sha256(sequence.encode()).hexdigest():
        return entry
    return {}


def profile(name, include_sequence=False):
    """Return the verified expected structure in reference orientation, before any overrides."""
    data = catalog()
    key = str(name).lower()
    if key not in data["references"]:
        raise ValueError(f"Unknown built-in reference {name!r}; choose hmf9 or hmf10")
    entry = data["references"][key]
    target = entry["target"]
    path = BUNDLE / entry["file"]
    if digest(path) != entry["file_sha256"]:
        raise ValueError(f"Built-in reference checksum mismatch: {path}")
    records = read_fasta(path)
    sequence = records.get(target, "")
    if (len(records) != 1 or len(sequence) != entry["length_bp"] or
            hashlib.sha256(sequence.encode()).hexdigest() != entry["sequence_sha256"]):
        raise ValueError(f"Built-in reference sequence/identifier mismatch: {path}")
    start, end = entry["sample_primer_interval"]
    first, last = entry["cdna_analysis_interval"]
    primer = entry["sample_primer"]
    if (not 1 <= start <= end < first <= last <= len(sequence) or first != end + 1 or
            sequence[start-1:end] != primer or sequence.count(primer) != 1):
        raise ValueError(f"{target}: inconsistent primer or cDNA interval")
    structure = data["hmf_cdna"]
    tags = structure["tags_5to3"]
    if (set(tags) != {f"Fi{i}" for i in range(1, 7)} or len(set(tags.values())) != len(tags) or
            any(len(t) != structure["tag_length"] or set(t) - set("ACGT") for t in tags.values())):
        raise ValueError("Invalid HMF Fi tag panel")
    info = dict(builtin=key, target=target, fasta=str(path.resolve()), length_bp=len(sequence),
                sequence_sha256=entry["sequence_sha256"], **structure,
                sample_primer=primer, sample_primer_interval=[start, end], cdna_analysis_interval=[first, last],
                full_primers_5to3={fi: tag + primer for fi, tag in tags.items()},
                tail_adapter_reverse_complement=reverse_complement(structure["layout"]["tail_adapter"]))
    if include_sequence:
        info["raw_reference_5to3"] = sequence
    return info


def fi_tags(mapping, ref):
    """The panel is shared. Explicit library-specific sample identities are always required."""
    info = profile(ref["target"])
    if not mapping or ref["fasta"] != info["fasta"]:
        raise ValueError("Fi assignments require an HMF built-in reference and a nonempty Fi-to-sample map")
    tags = {}
    for fi, sample in mapping.items():
        safe_name(sample, "sample")
        if fi not in info["tags_5to3"] or sample in tags:
            raise ValueError(f"Unknown Fi ID or repeated sample in sample_tags: {fi} / {sample}")
        tags[sample] = info["tags_5to3"][fi]
    return tags


def design_summary(cfg):
    """Keep expected annotations separate from effective user-configurable matching settings."""
    ref = cfg["reference"]
    if Path(ref["fasta"]).parent != BUNDLE or ref["target"].lower() not in catalog()["references"]:
        return None
    info = profile(ref["target"])
    if ref["fasta"] != info["fasta"]:
        return None
    fields = {"layout." + k: (v, cfg["layout"][k]) for k, v in info["layout"].items()}
    fields.update({"sample_assignment.primer": (info["sample_primer"], cfg["sample_assignment"]["primer"]),
                   "sample_assignment.tag_length": (info["tag_length"], cfg["sample_assignment"]["tag_length"]),
                   "analysis_interval": (info["cdna_analysis_interval"], cfg["analysis_interval"]),
                   "exclude_intervals": ([], cfg["exclude_intervals"])})
    source = "Fi" if isinstance(cfg["sample_tags"], dict) else "fasta" if cfg["sample_tags"] else "provided"
    return dict(builtin=info["builtin"], sequence_sha256=info["sequence_sha256"], order_5to3=info["order_5to3"],
                sample_tag_source=source,
                sample_primer_interval=info["sample_primer_interval"],
                overrides=[field for field, (expected, actual) in fields.items() if expected != actual])
