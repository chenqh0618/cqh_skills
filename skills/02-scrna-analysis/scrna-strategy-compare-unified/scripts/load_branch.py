#!/usr/bin/env python3
"""Materialize a single verified branch from a run_compare fit/, without fitting any model."""

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from fit import read_fit, read_frame
from inputs import id_hash, require, read_json, digest


def load_branch(folder, name, layouts=None):
    folder = Path(folder)
    fit = read_fit(folder)
    rec = next((r for r in fit["records"] if r["id"] == name), None)
    require(rec and rec["status"] == "completed", f"unknown or failed branch {name}")
    spec = fit["spaces"][rec["space"]]
    p = spec["params"]
    a = ad.read_h5ad(folder / "rna.h5ad")
    require(
        id_hash(a.obs_names) == fit["input"]["cell_order_sha256"]
        and id_hash(a.var_names) == fit["input"]["gene_order_sha256"],
        "RNA order mismatch",
    )
    genes = pd.read_csv(folder / spec["hvg_file"], sep="\t", dtype=str, keep_default_na=False)["gene"]
    a.var["highly_variable"] = a.var_names.isin(genes)
    require(
        a.var.highly_variable.sum() == p["hvg"] and not (a.var.excluded & a.var.highly_variable).any(),
        "invalid selected genes",
    )
    rep_key = "X_pca" if spec["graph_only"] else spec["reduction"]
    x = np.load(folder / spec["coordinates"], mmap_mode="r", allow_pickle=False)
    a.obsm[rep_key] = np.asarray(x[:, : spec["dimensions"]]).copy()
    if layouts:
        root = Path(layouts)
        bundle = read_json(root / "layouts/layouts.json")
        require(bundle["fit_sha256"] == digest(folder / "fit.json"), "display and fit do not match")
        for view, path in bundle["views"][rec["space"]].items():
            require(bundle["checksums"][path] == digest(root / path), "layout checksum mismatch")
            xy = read_frame(root / path, a.obs_names, numeric=True)[["x", "y"]].to_numpy()
            require(np.isfinite(xy).all(), "nonfinite layout")
            a.obsm["X_" + view.lower()] = xy
        a.uns["display_json"] = json.dumps(dict(embedding=bundle["embedding"], seed=bundle["seed"]))
    a.obsp["connectivities"] = sparse.load_npz(folder / rec["graph"])
    graph = rec["graph_params"]
    n = graph["neighbors_within_batch"] * graph["n_batches"] if spec["graph_only"] else graph["n_neighbors"]
    a.uns["neighbors"] = {
        "connectivities_key": "connectivities",
        "params": {
            "use_rep": rep_key,
            "n_neighbors": n,
            "metric": graph["metric"],
            "method": graph.get("method", "umap"),
        },
    }
    if rec.get("distances"):
        a.obsp["distances"] = sparse.load_npz(folder / rec["distances"])
        a.uns["neighbors"]["distances_key"] = "distances"
    labels = read_frame(folder / rec["labels"], a.obs_names)
    for part in rec["partitions"]:
        col = part["column"]
        require(col not in a.obs, f"label column already present: {col}")
        a.obs[col] = pd.Categorical(labels[col])
        a.uns[col] = {
            "params": {
                "resolution": part["resolution"],
                "random_state": fit["signature"]["params"]["seed"],
                "n_iterations": fit["signature"]["params"]["iterations"],
            }
        }
    a.uns["comparison_json"] = json.dumps(
        {"space": spec, "branch": rec, "config": fit["signature"]["params"]}, ensure_ascii=False
    )
    return a


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("fit", type=Path)
    cli.add_argument("--branch", required=True)
    cli.add_argument("--layouts", type=Path, help="Optional verified render/full run directory")
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    if args.out.exists() or args.out.suffix != ".h5ad":
        cli.error("--out must be a new .h5ad path")
    obj = load_branch(args.fit, args.branch, args.layouts)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    obj.write_h5ad(args.out)
    print(obj)
