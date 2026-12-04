#!/usr/bin/env python3
"""Build within-sample HMF barcode trees from reference-coordinate cell evidence."""
import argparse
import hashlib
import json
import math
import platform
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from lineage_matrix import input_files, prepare, read_reference

HERE = Path(__file__).resolve().parent
DEFAULTS = {"methods": ["nj", "ml"], "n_bootstrap": 100, "iqtree_bootstrap": 1000,
            "iqtree_model": "GTR2+FO+I+R10", "threads": 1, "seed": 1, "min_cells_per_site": 2,
            "max_mut_frac": 0.8}
ARCHIVE = {"min_covered_frac": 0.5, "min_coverage_frac": 0.5, "min_coverage_length": 0}


def config(path):
    raw = json.loads(path.read_text())
    required = {"format", "sample", "target", "reference", "input_dir", "output_dir"}
    if not isinstance(raw, dict) or not required.issubset(raw):
        raise ValueError(f"Configuration requires {sorted(required)}")
    if raw["format"] not in ("archive-v3", "ccs-cell-barcode"):
        raise ValueError("format must be archive-v3 or ccs-cell-barcode")
    cfg = {**DEFAULTS, **(ARCHIVE if raw["format"] == "archive-v3" else {})}
    unknown = set(raw) - required - cfg.keys() - {"cells"}
    if unknown:
        raise ValueError(f"Unsupported configuration keys: {sorted(unknown)}")
    cfg.update(raw)
    for key in ("target", "sample", "iqtree_model"):
        if not isinstance(cfg[key], str) or not cfg[key].strip():
            raise ValueError(f"{key} must be a nonempty string")
    for key in ("input_dir", "reference", "output_dir", "cells"):
        if key == "cells" and cfg.get(key) is None:
            continue
        if not isinstance(cfg[key], str) or not cfg[key].strip():
            raise ValueError(f"{key} must be a path")
        cfg[key] = str((path.parent / Path(cfg[key]).expanduser()).resolve())
    methods = cfg["methods"]
    if not isinstance(methods, list) or not methods or any(m not in ("nj", "ml", "mp") for m in methods):
        raise ValueError("methods must contain one or more of nj, ml, mp")
    if len(methods) != len(set(methods)):
        raise ValueError("Duplicate tree method")
    for key, minimum in (("threads", 1), ("seed", 1), ("n_bootstrap", 0),
                         ("iqtree_bootstrap", 1000), ("min_cells_per_site", 1), ("min_coverage_length", 0)):
        if key in cfg and (type(cfg[key]) is not int or not minimum <= cfg[key] <= 2147483647):
            raise ValueError(f"{key} must be an integer >= {minimum}, in the signed 32-bit range")
    for key in ("max_mut_frac", "min_covered_frac", "min_coverage_frac"):
        if key in cfg and (type(cfg[key]) not in (int, float) or not math.isfinite(cfg[key])
                           or not 0 <= cfg[key] <= 1):
            raise ValueError(f"{key} must be a fraction in [0,1]")
    return cfg


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def checkpoint(out, record):
    path = out / ".run.json.tmp"
    path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    path.replace(out / "run.json")


def check_upstream(cfg, record):
    manifest = Path(cfg["input_dir"]) / "run_manifest.json"
    if cfg["format"] != "ccs-cell-barcode" or not manifest.is_file():
        return
    source = json.loads(manifest.read_text())
    if source.get("status") != "complete":
        raise ValueError(f"Upstream run is not complete: {manifest}")
    ref = source["config"]["reference"]
    if ref["target"] != cfg["target"]:
        raise ValueError("Target differs from upstream run manifest")
    upstream_hash = next((item["sha256"] for item in source.get("reference_and_whitelist", [])
                          if item["path"] == ref["fasta"] and item.get("sha256")), None)
    basis = "target and variant coordinates"
    if upstream_hash:
        basis = "FASTA sha256"
        if upstream_hash != record["inputs"]["reference"]["sha256"]:
            original = Path(ref["fasta"])
            if not original.is_file() or sha256(original) != upstream_hash:
                raise ValueError("Supply the upstream reference FASTA; its original path is unavailable or changed")
            if read_reference(original, ref["target"]) != read_reference(Path(cfg["reference"]), ref["target"]):
                raise ValueError("Target sequence differs from the upstream run")
            basis = "identical target sequence in verified upstream FASTA"
    record["upstream"] = {"manifest": str(manifest), "sha256": sha256(manifest), "reference_check": basis}


def run_command(argv, log, work, result):
    result["commands"].append(list(map(str, argv)))
    log.write("$ " + shlex.join(map(str, argv)) + "\n")
    log.flush()
    run = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, cwd=work)
    if run.returncode:
        raise ValueError(f"{Path(argv[0]).name} exited with code {run.returncode}; see method.log")


def infer(method, cfg, out, result):
    work = out / ("work_" + method)
    work.mkdir()
    result.update(directory=work.name, commands=[])
    rscript = shutil.which("Rscript")
    if not rscript:
        raise ValueError("Rscript unavailable on PATH")
    result["Rscript"] = rscript
    alignment = out / "alignment.fasta"
    with (work / "method.log").open("w") as log:
        if method == "ml":
            iqtree = next((path for name in ("iqtree3", "iqtree2", "iqtree")
                           if (path := shutil.which(name))), None)
            if not iqtree:
                raise ValueError("IQ-TREE unavailable on PATH")
            run_command([iqtree, "--version"], log, work, result)
            run_command([iqtree, "-s", alignment, "-st", "BIN", "-m", cfg["iqtree_model"],
                         "-bb", str(cfg["iqtree_bootstrap"]), "-o", "REF", "-nt", str(cfg["threads"]),
                         "-seed", str(cfg["seed"]), "--prefix", "tree_ml"], log, work, result)
        run_command([rscript, "--vanilla", HERE / "build_tree.R", method, alignment, ".",
                     str(cfg["n_bootstrap"]), str(cfg["seed"])], log, work, result)
    pdf = work / f"tree_{method}.pdf"
    with pdf.open("rb") as f:
        if f.read(5) != b"%PDF-":
            raise ValueError(f"Invalid {pdf.name}")
    lines = (work / "method.log").read_text(errors="replace").splitlines()
    result["versions"] = list(dict.fromkeys(line.strip() for line in lines if line.startswith(
        ("IQ-TREE version ", "R version ", "ape ", "phangorn "))))
    result["warnings"] = list(dict.fromkeys(line.strip() for line in lines if "WARNING:" in line.upper()))
    work.rename(out / method)
    result.update(status="complete", directory=method)


def run(path, prepare_only):
    cfg = config(path)
    files = input_files(cfg)
    for f in files.values():
        if not f.is_file():
            raise ValueError(f"Missing input file: {f}")
    out = Path(cfg["output_dir"])
    if out.is_relative_to(Path(cfg["input_dir"])):
        raise ValueError("Select an output directory outside the read-only input directory")
    # Exclusive creation prevents retries or concurrent processes from mixing results.
    out.mkdir(parents=True, exist_ok=False)
    record = {"status": "running", "config": cfg, "prepare_only": prepare_only,
              "python": platform.python_version(), "methods": {}}
    checkpoint(out, record)
    try:
        record["inputs"] = {k: {"path": str(f), "sha256": sha256(f)} for k, f in files.items()}
        record["scripts_sha256"] = {p: sha256(HERE / p) for p in
                                   ("run_phylogeny.py", "lineage_matrix.py", "build_tree.R")}
        check_upstream(cfg, record)
        data = prepare(cfg, files, out)
        record.update(data)
        cells, sites = data["cells"], data["sites"]
        reason = None
        if not cells["selected"]:
            reason = "No eligible cells matched"
        elif not sites["tree_matrix"]:
            reason = "No sites retained"
        elif cells["matrix_rows"] < 3:
            reason = "Fewer than three cells with callable sites"
        elif not sites["polymorphic"]:
            reason = "No observed variation among cells"
        if prepare_only:
            record["status"] = "prepared"
            if reason:
                record["tree_skip_reason"] = reason
        elif reason:
            record["status"] = "skipped"
            record["methods"] = {m: {"status": "skipped", "reason": reason} for m in cfg["methods"]}
        else:
            for method in cfg["methods"]:
                item = {"status": "running"}
                record["methods"][method] = item
                checkpoint(out, record)
                try:
                    infer(method, cfg, out, item)
                except (OSError, ValueError) as exc:
                    item.update(status="failed", error=str(exc))
                checkpoint(out, record)
            record["status"] = ("complete" if all(m["status"] == "complete" for m in record["methods"].values())
                                else "failed")
    except KeyboardInterrupt:
        record.update(status="interrupted")
        for item in record["methods"].values():
            if item["status"] == "running":
                item["status"] = "interrupted"
        raise
    except Exception as exc:
        record.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    finally:
        checkpoint(out, record)
    print(f"{record['status']}: {out / 'run.json'}")
    if record["status"] == "failed":
        for msg in [record.get("error")] + [v.get("error") for v in record["methods"].values()]:
            if msg:
                print(msg, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True, help="JSON run configuration")
    parser.add_argument("--prepare-only", action="store_true", help="Write matrices and alignment only")
    args = parser.parse_args()
    try:
        sys.exit(run(args.config.resolve(), args.prepare_only))
    except (OSError, ValueError) as error:
        sys.exit(str(error))
