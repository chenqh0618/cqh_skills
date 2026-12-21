"""Annotate fixed-coordinate consensus differences AFTER calling. No reference rewriting."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

from cluster_vote import Ballots
from molecular import DNA, ratio

DEFAULTS = {"min_cells": 100, "background_fraction": 0.9, "other_max_fraction": 0.1,
            "min_other_samples": 3}


def validate(settings):
    if settings.keys() != DEFAULTS.keys():
        raise ValueError("Unknown or incomplete site_flags settings")
    for name, value in settings.items():
        if name in ("min_cells", "min_other_samples"):
            valid = type(value) is int and value > 0
        else:
            valid = type(value) in (int, float) and 0 <= value < 1 and math.isfinite(value)
            if name == "background_fraction":
                valid = valid and value >= 0.5
        if not valid:
            raise ValueError(f"Invalid site_flags.{name}: {value!r}")
    if settings["other_max_fraction"] >= settings["background_fraction"]:
        raise ValueError("other_max_fraction must be smaller than background_fraction")


def label(counts, ref, settings):
    n = sum(counts)
    maximum = max(counts)
    top = DNA[counts.index(maximum)] if maximum and counts.count(maximum) == 1 else ""
    a, b = ratio(settings["background_fraction"])
    if n < settings["min_cells"] or ref not in DNA:
        status = "insufficient"
    elif not top or maximum * b <= n * a:
        status = "mixed"
    elif top == ref:
        status = "reference"
    else:
        status = "background_alt"
    return top, maximum / n if n else "", status


class SiteCounts:
    """One vote per cell in each reported tier. Never an input to clustering."""
    def __init__(self):
        self.all = Ballots()
        self.supported = Ballots()

    def observe(self, result):
        if result.status == "pass":
            self.all.add(result.top.bases)
        if result.supported_pass:
            self.supported.add(result.supported)

    def rows(self, sample, target, ref, settings, review):
        for i in range(ref.start, ref.stop):
            for tier, calls in (("dual", self.all), ("supported", self.supported)):
                counts = [d.at(i) for d in calls.depths]
                top, freq, status = label(counts, ref.seq[i], settings)
                yield dict(sample=sample, target=target, tier=tier, pos=i+1, ref=ref.seq[i],
                           cells=calls.n, called=sum(counts), unknown=calls.n-sum(counts),
                           **dict(zip(DNA, counts)), top_base=top, top_fraction=freq,
                           local_flag=status, review=int(i+1 in review))


def compare(records, settings):
    """Assess enrichment of each local high-frequency ALT in other measurable samples."""
    a, b = ratio(settings["other_max_fraction"])
    for r in records:
        fields = dict(other_evaluable=0, other_same_background=0,
                      other_max_frequency="", other_alt_cells="", cohort_flag=r["local_flag"])
        peers = [s for s in records if s["sample"] != r["sample"] and s["local_flag"] != "insufficient"]
        fields["other_evaluable"] = len(peers)
        if r["local_flag"] == "background_alt":
            alt = r["top_base"]
            shared = sum(s["local_flag"] == "background_alt" and s["top_base"] == alt for s in peers)
            fields["other_same_background"] = shared
            fields["other_alt_cells"] = sum(int(s[alt]) for s in peers) if peers else ""
            fields["other_max_frequency"] = max((int(s[alt])/int(s["called"]) for s in peers), default="")
            if shared:
                flag = "shared_background"
            elif len(peers) < settings["min_other_samples"]:
                flag = "insufficient_comparators"
            elif all(int(s[alt]) * b <= int(s["called"]) * a for s in peers):
                flag = "sample_enriched"
            else:
                flag = "variable_background"
            fields["cohort_flag"] = flag
        yield {**r, **fields}


def merge_runs(runs, output):
    """Join per-library tables, requiring compatible calls and distinct sample/target keys."""
    if not runs:
        raise ValueError("At least one library is required")
    by_site = defaultdict(list)
    shared, targets = None, {}
    seen = set()
    for path in runs:
        manifest = json.loads((path / "run_manifest.json").read_text())
        cfg = manifest["config"]
        if manifest["status"] != "complete" or cfg.get("consensus_method") != "cluster_vote" or cfg.get("sample_reference"):
            raise ValueError(f"Expected completed cluster_vote run: {path}")
        key = (cfg["site_flags"], cfg["consensus"], cfg["filters"], cfg["cell_rescue_max_edits"])
        if shared is not None and shared != key:
            raise ValueError(f"Incompatible calling settings: {path}")
        shared = key
        target = cfg["reference"]["target"]
        refkey = manifest["reference_and_whitelist"][0]["sha256"], cfg["analysis_interval"]
        if targets.setdefault(target, refkey) != refkey:
            raise ValueError(f"Conflicting reference or interval for {target}")
        table = path / "sample_sites.tsv.gz"
        check = json.loads((path / "state/report.done.json").read_text())
        entry, = (f for f in check["files"] if Path(f["path"]).name == table.name)
        with table.open("rb") as h:
            if hashlib.file_digest(h, "sha256").hexdigest() != entry["sha256"]:
                raise ValueError(f"Changed sample site table: {table}")
        with gzip.open(table, "rt") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                site = (row["target"], int(row["pos"]), row["tier"])
                if target != row["target"] or (site, row["sample"]) in seen:
                    raise ValueError("Duplicate sample-site or mismatched target in cohort input")
                seen.add((site, row["sample"]))
                by_site[site].append(row)
    output = Path(output)
    if not by_site or not output.name.endswith(".tsv.gz"):
        raise ValueError("Require nonempty tables and a .tsv.gz cohort output")
    writer = None
    output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output, "xt", compresslevel=4, newline="") as f:
        for site in sorted(by_site):
            for row in compare(sorted(by_site[site], key=lambda r: r["sample"]), shared[0]):
                if writer is None:
                    writer = csv.DictWriter(f, list(row), delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    merge_runs(args.runs, args.output)
