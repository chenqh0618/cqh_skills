"""Shared plan, immutable fitted artifacts and independent numerical backends."""

from collections import defaultdict
from pathlib import Path
import traceback, sys
import numpy as np
import pandas as pd
from inputs import digest, obs_keys, prepare, read_json, require, save_json, versions, marker_set


def signature(cfg):
    """Panel-only changes may reuse a fit, but not a different query, graph or backend."""
    packages = versions()
    used = {
        "python",
        "anndata",
        "scanpy",
        "numpy",
        "scipy",
        "scikit-learn",
        "h5py",
        "pandas",
        "numba",
        "umap-learn",
        "pynndescent",
        "igraph",
    }
    for s in cfg["strategies"]:
        if s["backend"] != "scanpy":
            continue
        used.update(
            {
                "harmony": ["harmonypy"],
                "scanorama": ["scanorama", "annoy"],
                "scvi": ["scvi-tools", "torch", "lightning"],
                "bbknn": ["bbknn", "annoy"],
            }.get(s["method"], [])
        )
    if cfg["hvg"]["flavor"] == "seurat_v3":
        used.add("scikit-misc")
    parts = {k: cfg[k] for k in ("hvg", "hvg_exclusions", "normalization", "strategies", "grid", "seed")}
    parts["iterations"] = cfg["clustering"]["n_iterations"]
    parts["input"] = {k: v for k, v in cfg["input"].items() if k not in ("celltypes", "tissue")}
    parts["obs_keys"] = sorted(obs_keys(cfg))
    paths = [Path(__file__), Path(__file__).with_name("inputs.py")]
    active = {s["backend"] for s in cfg["strategies"]}
    if cfg["input"]["seurat_rds"]:
        active.add("seurat")
    paths.extend(Path(__file__).parent / "backends" / (name + ".py") for name in active)
    parts["reserved"] = sorted(
        marker_set(cfg["evaluation"]["markers"]) | marker_set(cfg["evaluation"]["confirmation"])
    )
    if "seurat" in active:
        from backends.seurat import version_info

        parts["seurat"] = cfg["seurat"]
        parts["R"] = version_info(cfg)
        paths.append(Path(__file__).parent / "backends" / "seurat.R")
    if "scanpy" not in active:
        used = {"python", "anndata", "numpy", "scipy", "scikit-learn", "h5py", "pandas"}
    return {
        "params": parts,
        "software": {k: packages[k] for k in sorted(used)},
        "scripts": {p.name: digest(p) for p in paths},
        "input_sha256": {
            k: digest(cfg["input"][k]) for k in ("h5ad", "seurat_rds", "cells_file") if cfg["input"][k]
        },
    }


def read_fit(folder, cfg=None):
    folder = Path(folder)
    result = read_json(folder / "fit.json")
    if cfg is not None:
        require(
            result["signature"] == signature(cfg),
            "fit signature mismatch: input, code, settings or backend changed",
        )
    for name, expected in result["checksums"].items():
        require(digest(folder / name) == expected, f"fit artifact checksum mismatch: {name}")
    return result


def plan(cfg):
    grid = cfg["grid"]
    for n in grid["hvg"]:
        for s in cfg["strategies"]:
            for dims in s.get("dims_use", grid["dims_use"]):
                method, norm = s["method"], s["normalization"]
                space = f"{s['name']}_h{n}_d{dims}"
                base = {
                    "strategy": s["name"],
                    "backend": s["backend"],
                    "batch_key": s.get("batch_key") or "none",
                    "normalization": norm,
                    "integration": method,
                    "hvg": n,
                    "dims": dims,
                }
                ks = (
                    s.get("k", grid["k"])
                    if method != "bbknn"
                    else [str(s["params"]["neighbors_within_batch"]) + "/batch"]
                )
                records = [
                    {
                        "id": f"{space}_k{str(k).replace('/batch', 'b')}",
                        "space": space,
                        "params": dict(base, k=k),
                    }
                    for k in ks
                ]
                yield s, base, space, records


def run_fit(cfg, folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=False)
    sig = signature(cfg)
    a, mapping, audit = prepare(cfg)
    save_json(folder / "input.json", audit)
    mapping.to_csv(folder / "features.tsv.gz", sep="\t", index=False)
    a.obs.to_csv(folder / "cells.tsv.gz", sep="\t", index_label="cell_id")
    inp = cfg["input"]
    design = list(
        dict.fromkeys(k for k in [inp["unit_key"], *audit["batch_fields"], *inp["condition_keys"]] if k)
    )
    if design:
        a.obs.groupby(design, observed=True, dropna=False).size().rename("cells").to_csv(
            folder / "design.tsv", sep="\t"
        )
    a.write_h5ad(folder / "rna.h5ad")
    spaces, records, problems = {}, [], []

    def issue(key, stage, error):
        msg = f"{type(error).__name__}: {error}"
        print(f"{key} {stage}: {msg}", file=sys.stderr, flush=True)
        problems.append({"id": key, "stage": stage, "reason": msg})
        with (folder / "issues.log").open("a", encoding="utf-8") as log:
            log.write(f"{key} [{stage}]\n")
            traceback.print_exception(error, file=log)
        return f"{stage}: {msg}"

    groups = defaultdict(list)
    for job in plan(cfg):
        groups[job[0]["backend"]].append(job)
    for backend, jobs in groups.items():
        from backends import scanpy, seurat

        runner = seurat if backend == "seurat" else scanpy
        try:
            runner.fit_backend(a, cfg, folder, jobs, spaces, records, issue, audit)
        except (ValueError, OSError, ImportError, RuntimeError) as exc:
            reason = issue(backend, "backend", exc)
            done = {r["id"] for r in records}
            for _, _, _, planned in jobs:
                records.extend(dict(r, status="failed", reason=reason) for r in planned if r["id"] not in done)
    order = {r["id"]: i for i, r in enumerate(r for job in plan(cfg) for r in job[3])}
    records.sort(key=lambda r: order[r["id"]])
    require(
        len(order) == len(records) == len({r["id"] for r in records}), "planned branch IDs do not match results"
    )
    for spec in spaces.values():
        spec["hvg_sha256"] = digest(folder / spec["hvg_file"])
    audit["notes"] = list(dict.fromkeys(audit["notes"]))
    save_json(folder / "input.json", audit)
    files = {p.relative_to(folder).as_posix(): digest(p) for p in sorted(folder.rglob("*")) if p.is_file()}
    result = {
        "signature": sig,
        "input": audit,
        "spaces": spaces,
        "records": records,
        "issues": problems,
        "checksums": files,
    }
    save_json(folder / "fit.json", result)
    return a, result


def read_frame(path, ids, numeric=False):
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index("cell_id")
    if numeric:
        frame = frame.astype(np.float64)
    require(
        frame.index.is_unique and len(frame) == len(ids) and frame.index.isin(ids).all(),
        f"{path}: cell set mismatch",
    )
    return frame.loc[ids]
