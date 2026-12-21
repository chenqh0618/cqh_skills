#!/usr/bin/env python3
"""Export measured, within-sample characters. No imputation, rooting or tree fit."""
import argparse
import csv
import gzip
import json
from itertools import zip_longest
from pathlib import Path

from barcode_core import safe_name
from molecular import Depth
from sample_reference import dump, read_json, require, rows, sha

FILES = ("cell_stats.tsv", "lineage_cells.tsv.gz", "lineage_loci.tsv.gz",
         "recurrent_cells.tsv.gz", "recurrent_loci.tsv.gz")


def verified_input(folder):
    """Bind a matrix to one completed caller, including its exact lineage parameters."""
    recall = folder / "recall.done.json"
    if recall.is_file():
        stage = read_json(recall)
        marker = folder / "reference.done.json"
        require(stage["stamp"]["reference"] == sha(marker), "Stale recall receipt")
        cfg = read_json(marker)["stamp"]
        hashes = stage["files"]
        mode = "sample"
        source = cfg["source_signature"]
        min_bq = cfg["min_base_quality"]
        code = cfg.get("code", {})
    else:
        marker = folder / "run_manifest.json"
        manifest = read_json(marker)
        require(manifest["status"] == "complete" and manifest.get("scratch_state") == "cleaned",
                "Expected a completed primary run or calibrated calls directory")
        cfg = manifest["config"]
        hashes = {Path(r["path"]).name: r.get("sha256")
                  for r in read_json(folder / "state/report.done.json")["files"]}
        mode = "original"
        source = manifest["signature"]
        min_bq = cfg["filters"]["min_base_quality"]
        code = {Path(item["path"]).name: item["sha256"] for item in manifest.get("code", [])}
    for f in FILES:
        require(f in hashes and sha(folder / f) == hashes[f], f"Missing or altered input: {folder / f}")
    core = ("molecular.py", "haplotype.py", "recurrence.py", "lineage.py")
    return dict(mode=mode, source_signature=source, consensus=cfg["consensus"],
                algorithms={k:code[k] for k in core if k in code},
                calibration=cfg.get("sample_reference_config") if mode == "sample" else None,
                lineage=cfg["lineage"], interval=cfg["analysis_interval"], min_bq=min_bq,
                receipt_sha256=sha(recall if recall.is_file() else marker),
                files={name: hashes[name] for name in FILES})


def non_neighbor_pair(witnesses):
    """Stress test for positives, using repeated exact joint witnesses only."""
    words = [u for u, key, n in witnesses if n >= 2 and key]
    return any(len(a) == len(b) and a[1:] != b[:-1] and a[:-1] != b[1:] and
               sum(x != y for x, y in zip(a,b)) >= 2
               for j,a in enumerate(words) for b in words[j+1:])


def _read_sample(folder, metadata, sample, threshold, channel, require_pair):
    meta = metadata.copy()
    cells = {}
    targets = set()
    matched = set()
    for r in rows(folder / "cell_stats.tsv"):
        if r["sample"] != sample:
            continue
        key = r["cell_key"]
        require(key not in cells and key == sample + "_" + r["cell_barcode"],
                f"Duplicate or inconsistent cell key: {key}")
        cells[key] = r["cell_id"]
        targets.add(safe_name(r["target"], "target"))
        if int(r["n_reads"]):
            matched.add(key)
    require(cells and len(targets) == 1, f"Missing sample or ambiguous target in {folder}")
    meta["target"] = target = targets.pop()
    opportunities, markers = {}, []
    eligible = 0
    prefix = "lineage" if channel == "core" else "recurrent"
    for r in rows(folder / f"{prefix}_loci.tsv.gz"):
        if r["sample"] != sample:
            continue
        i = int(r["pos"]) - 1
        require(i not in opportunities and i >= 0 and r["target"] == target, "Duplicate or invalid locus")
        nr, na, missing = [int(r[k]) for k in ("n_ref", "n_alt", "n_missing")]
        require(min(nr, na, missing) >= 0 and nr + na + missing == int(r["n_matched"]) == len(matched),
                "Locus totals disagree with matched cells")
        opportunities[i] = (nr, na)
        if r["site_class"] == "eligible":
            require(r["original_ref"] == r["current_ref"] and r["original_ref"] in ("C", "G"),
                    "Cannot interpret a changed or non-directional reference as 0")
            eligible |= 1 << i
        else:
            require(nr + na == 0, "An excluded site was assigned a state")
        if min(nr, na) >= threshold:
            base = r["original_ref"]
            label = f"{target}:{base}{i+1}{'T' if base == 'C' else 'A'}"
            markers.append((i, label, nr, na))
    start, stop = meta["interval"]
    require(set(opportunities) == set(range(start - 1, stop)), "Incomplete lineage locus table")
    markers.sort()
    values = {}
    refs, alts, dropped_ref, dropped_alt = (Depth() for _ in range(4))
    evidence = []
    core = rows(folder / "lineage_cells.tsv.gz")
    recurring = rows(folder / "recurrent_cells.tsv.gz")
    for primary, repeated in zip_longest(core, recurring):
        require(primary and repeated and all(primary[k] == repeated[k] for k in
                ("cell_key", "sample", "target")), "Misaligned primary and recurrent cell tables")
        r = primary if channel == "core" else repeated
        if r["sample"] != sample:
            continue
        key, states = r["cell_key"], r["states"]
        require(r["target"] == target and key in matched and key not in values,
                f"Invalid or repeated lineage cell: {key}")
        require(len(states) >= stop and not set(states) - set("01?"), f"Invalid states for {key}")
        zero = int(states[::-1].translate(str.maketrans("01?", "100")), 2)
        one = int(states[::-1].translate(str.maketrans("01?", "010")), 2)
        require(not (zero | one) & ~eligible and zero.bit_count() == int(r["n_ref"])
                and one.bit_count() == int(r["n_alt"]), f"Invalid character counts: {key}")
        refs.add(zero)
        alts.add(one)
        veto = sum(1 << (i-1) for i in json.loads(repeated["withheld_ref_positions"]))
        if channel == "core":
            require(not veto & ~zero, "Cannot withhold an uncalled REF")
        else:
            veto = 0
        disputed = 0
        if one:
            require(int(r["joint_umis"]) >= meta["consensus"]["min_cell_umis"],
                    "Unsupported positive character without sufficient joint witnesses")
            pairs = non_neighbor_pair(json.loads(primary["trusted_witnesses"])) if channel == "core" else True
            if require_pair and not pairs:
                disputed = one
            evidence.append((key, target, primary["status"], primary["panel_status"],
                             r["joint_umis"], int(pairs), int(not disputed)))
        dropped_ref.add(veto)
        dropped_alt.add(disputed)
        values[key] = "".join("?" if (veto | disputed) & (1 << i) else states[i]
                              for i, *_ in markers)
    require(values.keys() == matched, "Missing or surplus matched cells")
    require(all((refs.at(i), alts.at(i)) == counts for i, counts in opportunities.items()),
            "Lineage character matrix disagrees with locus counts")
    final = []
    indices = []
    for j,(i,label,nr,na) in enumerate(markers):
        nr -= dropped_ref.at(i)
        na -= dropped_alt.at(i)
        if min(nr,na) >= threshold:
            final.append((i,label,nr,na))
            indices.append(j)
    if len(indices) != len(markers):
        values = {k:"".join(v[i] for i in indices) for k,v in values.items()}
    meta["withheld_ref"] = sum(dropped_ref.at(i) for i in opportunities)
    meta["withheld_alt"] = sum(dropped_alt.at(i) for i in opportunities)
    return meta, cells, values, final, evidence


def export(folders, sample, out, min_state_cells=1, channel="core", require_pair=False):
    sources = [(folder, verified_input(folder)) for folder in folders]
    return _write_export(sources, sample, out, min_state_cells, channel, require_pair)


def _write_export(verified, sample, out, min_state_cells=1, channel="core", require_pair=False):
    safe_name(sample, "sample")
    require(channel in ("core","recurrent"), "Unknown lineage channel")
    require(not require_pair or channel == "core", "The replicated-pair sensitivity applies to core only")
    csv.field_size_limit(max(csv.field_size_limit(), 16 * 1024 * 1024))
    require(type(min_state_cells) is int and min_state_cells >= 1, "min_state_cells must be positive")
    require(bool(verified), "At least one caller output is required")
    require(not out.exists(), "Use a new matrix output directory")
    for folder, _ in verified:
        require(not out.resolve().is_relative_to(folder.resolve()), "Keep matrix outputs outside source runs")
    sources = {}
    ids = {}
    matrices = {}
    evidence = []
    columns = []
    policy = None
    matched = set()
    for folder, metadata in verified:
        meta, cells, values, markers, support = _read_sample(
            folder, metadata, sample, min_state_cells, channel, require_pair)
        evidence.extend(support)
        target = meta["target"]
        require(target not in sources, f"Duplicate target within sample: {target}")
        params = dict(mode=meta["mode"], consensus=meta["consensus"], min_bq=meta["min_bq"],
                      calibration=meta["calibration"], algorithms=meta["algorithms"],
                      **{k:v for k,v in meta["lineage"].items() if k != "exclude_positions"})
        require(policy is None or params == policy, "Incompatible reference mode or evidence thresholds")
        policy = params
        for key, cell_id in cells.items():
            require(ids.setdefault(key, cell_id) == cell_id, f"Inconsistent cell_id: {key}")
        sources[target] = meta
        matched.update(values)
        matrices[target] = (values, "?" * len(markers))
        columns.extend(markers)
    out.mkdir(parents=True, exist_ok=False)
    shared = sum(min(nr,na) >= 2 for _, _, nr, na in columns)
    n = 0
    with gzip.open(out/"matrix.tsv.gz", "wt", newline="") as f, \
            gzip.open(out/"coverage.tsv.gz", "wt", newline="") as g:
        matrix = csv.writer(f, delimiter="\t", lineterminator="\n")
        coverage = csv.writer(g, delimiter="\t", lineterminator="\n")
        matrix.writerow(["cell_key", *[m[1] for m in columns]])
        coverage.writerow(["cell_key", "cell_id", "matched_targets", "n_ref", "n_alt", "n_missing", "included"])
        for key, cell_id in sorted(ids.items()):
            states = "".join(values.get(key, missing) for values, missing in matrices.values())
            include = bool(states.strip("?"))
            coverage.writerow([key, cell_id, ",".join(t for t,(v,_) in matrices.items() if key in v),
                               states.count("0"), states.count("1"), states.count("?"), int(include)])
            if include:
                matrix.writerow([key, *states])
                n += 1
    with (out/"sites.tsv").open("w", newline="") as f:
        tsv = csv.writer(f, delimiter="\t", lineterminator="\n")
        tsv.writerow(["character", "n_ref", "n_alt", "n_missing_in_matrix", "two_per_state"])
        for _, label, nr, na in columns:
            tsv.writerow([label, nr, na, n - nr - na, int(min(nr,na) >= 2)])
    with gzip.open(out/"positive_support.tsv.gz", "wt", newline="") as f:
        tsv = csv.writer(f, delimiter="\t", lineterminator="\n")
        tsv.writerow(["cell_key","target","status","panel_status","joint_umis",
                      "replicated_non_neighbor_pair","passes_pair_filter"])
        tsv.writerows(evidence)
    info = ("no_selected_sites" if not columns else
            "terminal_only" if not shared else "shared_characters")
    result = dict(status="complete", sample=sample, channel=channel,
                  require_replicated_alt_pair=require_pair,
                  min_state_cells=min_state_cells, inputs=sources,
                  script_sha256=sha(Path(__file__)), information=info, whitelist=len(ids),
                  matched=len(matched), matrix_cells=n, selected_sites=len(columns),
                  two_per_state=shared, files={p.name:sha(p) for p in out.iterdir()})
    dump(out/"matrix_manifest.json", result)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", required=True, type=Path, action="append",
                    help="One verified calls directory per target. Repeat for additional targets.")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--output-dir", required=True, type=Path)
    ap.add_argument("--min-state-cells", type=int, default=1)
    ap.add_argument("--channel", choices=("core","recurrent"), default="core",
                    help="core: conservative states. recurrent: exploratory witnessed ALT presence only.")
    ap.add_argument("--require-replicated-alt-pair", action="store_true",
                    help="Core sensitivity: mask positives lacking two non-neighbor replicated witnesses")
    args = ap.parse_args()
    try:
        result = export(args.calls, args.sample, args.output_dir, args.min_state_cells,
                        args.channel, args.require_replicated_alt_pair)
    except (ValueError, OSError, KeyError) as e:
        ap.error(str(e))
    print(json.dumps({k: v for k, v in result.items() if k not in ("inputs", "files")}))
