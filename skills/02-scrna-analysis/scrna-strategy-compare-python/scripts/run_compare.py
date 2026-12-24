#!/usr/bin/env python3
"""Compare Python scRNA integration and Scanpy Leiden strategies on one frozen H5AD query."""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from pathlib import Path
from time import perf_counter

import anndata as ad
import pandas as pd

from scanpy_fit import plan, read_fit, run_fit
from scanpy_input import (
    digest,
    id_hash,
    prepare,
    read_json,
    require,
    resolve,
    save_json,
    versions,
)
from scanpy_panels import definitions


def preflight(cfg, panels):
    a, _, meta = prepare(cfg)
    eligible = int((~a.var.excluded).sum())
    packages = versions()
    checks = []
    for s, params, name, recs in plan(cfg):
        messages = []
        method, n, d = s["method"], params["hvg"], params["dims"]
        pkg = {"harmony": "harmonypy", "bbknn": "bbknn", "scanorama": "scanorama", "scvi": "scvi-tools"}.get(
            method
        )
        if pkg and packages[pkg] is None:
            messages.append("missing package " + pkg)
        batch = cfg["input"]["batch_key"]
        if method != "none" and (not batch or a.obs[batch].nunique() < 2):
            messages.append("batch correction needs at least two batches")
        if n > eligible:
            messages.append(f"HVG request exceeds {eligible} non-excluded genes before variance filtering")
        if method != "scvi":
            fit = cfg["grid"]["pca_fit"]
            if fit >= min(n, a.n_obs) or d > fit:
                messages.append("incompatible pca_fit, dims_use, n_cells or HVG")
            if method in ("harmony", "scanorama") and not d <= cfg["grid"]["integration_dims"] <= fit:
                messages.append("incompatible integration_dims")
        if method == "bbknn" and not cfg["embedding"]["umap"]:
            messages.append("BBKNN requires UMAP for display")
        if any(type(r["params"]["k"]) is int and r["params"]["k"] + 1 >= a.n_obs for r in recs):
            messages.append("graph k+1 must be below n_cells")
        checks.append({"space": name, "branches": [r["id"] for r in recs], "warnings": messages})
    return {
        "input": meta,
        "versions": packages,
        "strategies": checks,
        "genes": len(panels["genes"]),
        "modules": len(panels["modules"]),
        "resolutions": cfg["grid"]["resolutions"],
        "counts_layer": cfg["input"]["counts_layer"],
        "seed": cfg["seed"],
    }


def branches(fit, out):
    rows = []
    for rec in fit["records"]:
        for part in rec.get("partitions", [{}]):
            rows.append(
                {
                    "branch": rec["id"],
                    **rec["params"],
                    "status": rec["status"],
                    "reason": rec.get("reason", ""),
                    "space": rec["space"],
                    "graph": rec.get("graph"),
                    "reduction": fit["spaces"].get(rec["space"], {}).get("reduction"),
                    **part,
                }
            )
    pd.DataFrame(rows).to_csv(out / "branches.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("config", type=Path, help="JSON; input paths are relative to this file")
    parser.add_argument("--out", type=Path, help="New result directory; never overwritten")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Inspect input and plan, no fitting or output files")
    mode.add_argument(
        "--fit-only", action="store_true", help="Keep native numerical outputs; do not score or render"
    )
    mode.add_argument(
        "--reuse-fit", type=Path, help="Verify and reuse a previous fit/ directory, without training"
    )
    args = parser.parse_args()
    if args.check:
        cfg = resolve(args.config)
        print(json.dumps(preflight(cfg, definitions(cfg)), ensure_ascii=False, indent=2))
        return 0
    if not args.out or args.out.exists():
        parser.error("supply --out with a new directory")
    start = perf_counter()
    cfg = resolve(args.config)
    panels = definitions(cfg)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    status = {
        "status": "running",
        "config": str(args.config.resolve()),
        "config_sha256": digest(args.config),
        "software": versions(),
        "python": sys.executable,
        "command": sys.argv,
        "scripts": {
            p.name: digest(p)
            for p in sorted(Path(__file__).parent.glob("*.py"))
            if not p.name.startswith("test_")
        },
    }
    save_json(out / "requested.json", read_json(args.config))
    save_json(out / "resolved.json", cfg)
    save_json(out / "run.json", status)
    try:
        if args.reuse_fit:
            base = args.reuse_fit.resolve()
            fit = read_fit(base, cfg)
            a = ad.read_h5ad(base / "rna.h5ad")
            require(
                id_hash(a.obs_names) == fit["input"]["cell_order_sha256"]
                and id_hash(a.var_names) == fit["input"]["gene_order_sha256"],
                "reused RNA order mismatch",
            )
        else:
            base = out / "fit"
            a, fit = run_fit(cfg, base)
        branches(fit, out)
        n_ok = sum(r["status"] == "completed" for r in fit["records"])
        status.update(
            fit=str(base),
            reused=bool(args.reuse_fit),
            completed=n_ok,
            planned=len(fit["records"]),
            issues=fit["issues"],
            input=fit["input"],
            fit_sha256=digest(base / "fit.json"),
        )
        require(n_ok, "all branches failed; inspect branches.tsv and fit/fit.json")
        if not args.fit_only:
            from scanpy_report import deliver

            status["viewer"] = deliver(a, cfg, panels, fit, base, out)
        status["status"] = (
            "partial" if fit["issues"] or (out / "reference_failure.log").exists() else "completed"
        )
        if args.fit_only:
            status["scope"] = "fit_only"
    except Exception as exc:
        status.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        (out / "failure.log").write_text(traceback.format_exc())
        raise
    finally:
        status["seconds"] = round(perf_counter() - start, 3)
        save_json(out / "run.json", status)
    print(
        json.dumps(
            {k: status.get(k) for k in ("status", "completed", "planned", "seconds", "viewer")},
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0 if status["status"] == "completed" else 2


if __name__ == "__main__":
    sys.exit(main())
