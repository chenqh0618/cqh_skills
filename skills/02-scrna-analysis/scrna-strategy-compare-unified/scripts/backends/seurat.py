"""Seurat adapter. Only Seurat runs or explicit native replays start R."""

from collections import defaultdict
from pathlib import Path
import json
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

from inputs import digest, id_hash, require, read_json, save_json

HERE = Path(__file__).resolve().parent


def command(binary):
    binary = binary or os.environ.get("SCRNA_RSCRIPT")
    launcher = os.environ.get("SCRNA_R_LAUNCHER")
    if not binary and launcher:
        return ["bash", str(Path(launcher).resolve()), "-f", str(HERE / "seurat.R"), "--args"]
    return [binary or "Rscript", str(HERE / "seurat.R")]


def call(binary, mode, *args, log=None):
    argv = command(binary) + [mode, *map(str, args)]
    result = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if log is not None:
        with Path(log).open("a", encoding="utf-8") as stream:
            stream.write(result.stdout)
    if result.returncode:
        raise ValueError(f"Seurat {mode} failed ({result.returncode}): {result.stdout[-1200:]}")
    return result.stdout


def read_rds(cfg):
    from inputs import obs_keys, selected_ids, validate_ids

    inp = cfg["input"]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        request = root / "export.json"
        save_json(
            request,
            dict(
                path=inp["seurat_rds"],
                assay=inp["assay"],
                obs=list(dict.fromkeys([*obs_keys(cfg), *inp["obs_filter"]])),
                var=list(dict.fromkeys(v for v in (inp["symbol_key"], inp["chromosome_key"]) if v)),
            ),
        )
        call(cfg["seurat"]["rscript"], "export", request)

        def frame(name):
            return pd.read_csv(root / name, sep="\t", index_col=0, dtype=str, keep_default_na=False)

        obs, var = frame("obs.tsv"), frame("var.tsv")
        validate_ids(var.index, "Seurat RNA features")
        ids = selected_ids(obs, inp)
        x = read_sparse(root / "rna", (len(obs), len(var)))
        x = x[obs.index.get_indexer(ids)].tocsr()
        require(
            len(ids) >= 3
            and np.isfinite(x.data).all()
            and (x.data >= 0).all()
            and (np.floor(x.data) == x.data).all()
            and np.all(x.sum(axis=1).A1 > 0),
            "invalid Seurat RNA counts, sizes or empty libraries",
        )
        x.eliminate_zeros()
        return x, obs.loc[ids].copy(), var, len(obs)


def read_sparse(stem, shape):
    # R dgCMatrix stores the transpose (genes × cells) in compressed column format.
    values, indices, ptr = [
        np.fromfile(str(stem) + suffix, typ) for suffix, typ in ((".x", "<f8"), (".i", "<i4"), (".p", "<i4"))
    ]
    mat = sparse.csr_matrix((values, indices, ptr), shape=shape)
    mat.check_format(full_check=True)
    return mat


def replay_batch(inp, selected, out):
    """One R startup per executable. Verify cell IDs, saved graph and original partition."""
    jobs = defaultdict(list)
    paths = {}
    inputs = {}
    for i, (key, (_, p)) in enumerate(inp.parts.items()):
        if key not in selected or not p.get("native_seurat"):
            continue
        spec = p["native_seurat"]
        require(not p.get("repeats") and not p.get("native_scanpy"), "ambiguous native replay")
        require(
            spec.get("backend") == "leidenbase" and spec.get("algorithm") == 4,
            "other Seurat algorithms require explicit repeat labels",
        )
        path = (inp.base / spec["graph"]).resolve()
        if path not in inputs:
            inputs[path] = digest(path)
        require(inputs[path] == spec.get("graph_sha256", inputs[path]), "Seurat graph checksum mismatch")
        if spec.get("cell_order_sha256"):
            require(spec["cell_order_sha256"] == id_hash(inp.ids), "Seurat graph cell order mismatch")
        seeds = [int(p["seed"]), *map(int, spec["seeds"])]
        require(len(seeds) == len(set(seeds)) and len(seeds) > 1 and min(seeds) > 0, "invalid Seurat seeds")
        dest = out / "native_partitions" / f"partition_{i}.tsv.gz"
        dest.parent.mkdir(exist_ok=True)
        paths[key] = dest
        binary = spec.get("rscript") or ""
        if "/" in binary:
            binary = str((inp.base / binary).resolve())
        jobs[binary].append(
            dict(
                graph=str(path),
                destination=str(dest.resolve()),
                seeds=seeds,
                resolution=p["resolution"],
                iterations=spec["iterations"],
            )
        )
    for binary, items in jobs.items():
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            request = Path(tmp) / "jobs.json"
            save_json(request, items)
            call(binary, "replay", request, log=out / "seurat_replay.log")

    def load(p, c):
        data = pd.read_csv(paths[p["id"]], sep="\t", dtype=str, keep_default_na=False, index_col="cell_id")
        require(
            data.index.is_unique and len(data) == len(c) and inp.ids.isin(data.index).all(),
            "Seurat replay has different IDs",
        )
        data = data.loc[inp.ids]
        require(
            data.ne("").all().all()
            and list(data.columns) == list(map(str, [p["seed"], *p["native_seurat"]["seeds"]])),
            "incomplete Seurat repeats",
        )
        require(adjusted_rand_score(c, data[str(p["seed"])]) == 1, "Seurat original-seed replay mismatch")
        return {s: data[s].to_numpy() for s in data}

    return load


def version_info(cfg):
    try:
        binary = cfg["seurat"]["rscript"]
        versions = json.loads(call(binary, "versions").strip().splitlines()[-1])
        versions["command"] = command(binary)
        return versions
    except (OSError, ValueError) as e:
        return {"error": str(e)}


def fit_backend(a, cfg, folder, jobs, spaces, records, issue, audit):
    from fit import read_frame

    opt = cfg["seurat"]
    counts = a.layers["counts"].tocsr()
    require(counts.nnz < 2**31, "Seurat dgCMatrix would overflow its pointer range")
    by = opt["normalization_key"]
    if by is None:
        by = cfg["input"]["batch_key"]
    plan = [dict(strategy=s, params=p, id=space, records=recs) for s, p, space, recs in jobs]
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        w = Path(tmp)
        for suffix, arr in [
            ("x", counts.data),
            ("i", counts.indices),
            ("p", counts.indptr),
            ("eligible", ~a.var.excluded),
        ]:
            np.asarray(arr, dtype="<f8" if suffix == "x" else "<i4").tofile(w / f"rna.{suffix}")
        a.obs.to_csv(w / "cells.tsv", index_label="cell_id", sep="\t")
        save_json(
            w / "fit.json",
            dict(
                out=str(folder.resolve()),
                jobs=plan,
                seurat=opt,
                seed=cfg["seed"],
                iterations=cfg["clustering"]["n_iterations"],
                grid=cfg["grid"],
                ncells=a.n_obs,
                ngenes=a.n_vars,
                nnz=counts.nnz,
                target=cfg["normalization"]["target_sum"],
                norm_key=by,
            ),
        )
        call(opt["rscript"], "fit", w / "fit.json", log=folder / "seurat.log")
        result = read_json(w / "results.json")
        require(
            (w / "cell_ids.txt").read_text().splitlines() == a.obs_names.tolist(), "Seurat cell order changed"
        )
        for s, p, space, recs in jobs:
            entry = result[space]
            if "failed" in entry:
                reason = issue(space, "seurat_space", ValueError(entry["failed"]))
                records.extend(dict(rec, status="failed", reason=reason) for rec in recs)
                continue
            stem = f"seurat_{p['normalization']}_h{p['hvg']}"
            feature_file = stem + "_hvg.tsv"
            model = pd.read_csv(folder / (stem + "_features.tsv"), sep="\t")
            ix = model["gene_index"].to_numpy(dtype=int) - 1
            require(
                len(ix) == p["hvg"]
                and len(set(ix)) == len(ix)
                and ix.min() >= 0
                and ix.max() < a.n_vars
                and not a.var.excluded.to_numpy()[ix].any(),
                "Seurat used unexpected genes",
            )
            model.insert(0, "gene", a.var_names[ix])
            model.to_csv(folder / feature_file, sep="\t", index=False)
            coords = np.fromfile(w / f"{space}.dbl", "<f8").reshape(a.n_obs, p["dims"])
            require(
                np.isfinite(coords).all() and np.ptp(coords, axis=0).max() > 0, "invalid Seurat representation"
            )
            np.save(folder / f"{space}.npy", coords, allow_pickle=False)
            if s["method"] != "none" and entry["unchanged"]:
                audit["notes"].append(f"{space} 与未校正 PCA 完全相同。")
            for rec, meta in zip(recs, entry["graphs"], strict=True):
                key = rec["id"]
                if "failed" in meta:
                    reason = issue(key, "seurat_graph", ValueError(meta["failed"]))
                    records.append(dict(rec, status="failed", reason=reason))
                    continue
                graph = read_sparse(w / key, (a.n_obs, a.n_obs))
                require(
                    graph.nnz > 0 and np.isfinite(graph.data).all() and (graph.data >= 0).all(),
                    "invalid Seurat graph",
                )
                sparse.save_npz(folder / (key + "_graph.npz"), graph)
                table = read_frame(folder / (key + "_clusters.tsv.gz"), a.obs_names)
                parts = []
                for i, res in enumerate(cfg["grid"]["resolutions"]):
                    col = f"leiden_{i}"
                    if col not in table:
                        issue(key, f"resolution={res}", ValueError(meta["errors"][col]))
                        continue
                    require(table[col].ne("").all(), "empty cluster label")
                    parts.append(
                        dict(id=f"{key}_r{i}", resolution=res, column=col, n_clusters=int(table[col].nunique()))
                    )
                require(parts, "Seurat did not return any partition")
                records.append(
                    dict(
                        rec,
                        status="completed",
                        graph=key + "_graph.npz",
                        native_graph=key + "_graph.rds",
                        graph_nnz=graph.nnz,
                        partitions=parts,
                        labels=key + "_clusters.tsv.gz",
                        graph_params=dict(
                            n_neighbors=rec["params"]["k"],
                            method="Seurat_SNN",
                            nn_method=opt["nn_method"],
                            metric="euclidean",
                            prune_snn=opt["prune_snn"],
                        ),
                    )
                )
                spaces[space] = dict(
                    id=space,
                    params=p,
                    coordinates=space + ".npy",
                    graph_only=False,
                    dimensions=p["dims"],
                    views={},
                    hvg_file=feature_file,
                    reduction="X_seurat_" + s["method"],
                    effective=dict(**s["params"], normalization_key=by, unchanged_vs_input=entry["unchanged"]),
                )
