"""Compute shared PCA, corrected representations, native graphs, partitions and layouts."""

from __future__ import annotations

import inspect
import random
import sys
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scanpy_input import (
    choose_hvg,
    digest,
    hvg_ranks,
    obs_keys,
    prepare,
    read_json,
    require,
    save_json,
    versions,
)

# Expected numerical, data and optional-backend failures are isolated per branch.
# Unexpected programming errors and system-level failures abort the run visibly.
BRANCH_ERRORS = (
    ArithmeticError,
    ImportError,
    IndexError,
    KeyError,
    OSError,
    RuntimeError,
    TypeError,
    ValueError,
    np.linalg.LinAlgError,
)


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
    parts = {
        k: cfg[k] for k in ("hvg", "hvg_exclusions", "normalization", "strategies", "grid", "seed", "embedding")
    }
    parts["iterations"] = cfg["clustering"]["n_iterations"]
    parts["input"] = {k: v for k, v in cfg["input"].items() if k not in ("celltypes", "tissue")}
    parts["obs_keys"] = sorted(obs_keys(cfg))
    paths = [Path(__file__), Path(__file__).with_name("scanpy_input.py")]
    return {
        "params": parts,
        "software": {k: packages[k] for k in sorted(used)},
        "scripts": {p.name: digest(p) for p in paths},
        "input_sha256": {k: digest(cfg["input"][k]) for k in ("h5ad", "cells_file") if cfg["input"][k]},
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


def pearson_matrix(counts, ix, theta, max_dense_gib):
    """Analytic residuals with full-library offsets. Materialize the HVG slice only."""
    n = counts.shape[0]
    size = n * len(ix) * 4 / 2**30
    require(size <= max_dense_gib, f"Pearson residual array needs {size:.3f} GiB, above max_dense_gib")
    lib = counts.sum(axis=1, dtype=np.float64).A1
    prop = counts.sum(axis=0, dtype=np.float64).A1[ix] / lib.sum()
    x = np.empty((n, len(ix)), dtype=np.float32)
    for start in range(0, n, 512):
        block = slice(start, start + 512)
        mu = lib[block, None] * prop[None, :]
        v = (counts[block, :][:, ix].toarray() - mu) / np.sqrt(mu + mu**2 / theta)
        x[block] = np.clip(v, -np.sqrt(n), np.sqrt(n))
    return x


def pca(a, genes, norm, cfg, dest):
    import scanpy as sc

    dims = cfg["grid"]["pca_fit"]
    require(dims < min(len(genes), a.n_obs), f"PCA requires pca_fit < min(n_cells, hvg), got {dims}")
    ix = a.var_names.get_indexer(genes)
    require((ix >= 0).all() and not a.var.excluded.to_numpy()[ix].any(), "PCA genes not eligible")
    opt = cfg["normalization"]
    if norm == "pearson":
        x = pearson_matrix(a.layers["counts"], ix, opt["pearson_theta"], opt["max_dense_gib"])
    else:
        x = a.X[:, ix].copy()
        if norm == "log1p_scaled":
            # Implicit centering in PCA avoids making the log-normalized matrix dense.
            x = sc.pp.scale(x, zero_center=False, copy=True)
    obj = ad.AnnData(x, var=pd.DataFrame(index=genes))
    sc.pp.pca(obj, n_comps=dims, svd_solver="arpack", zero_center=True, random_state=cfg["seed"])
    require(
        obj.var_names.equals(genes) and obj.varm["PCs"].shape == (len(genes), dims),
        "PCA loading labels/shape mismatch",
    )
    np.savez(
        dest,
        genes=genes.to_numpy(dtype=str),
        loadings=obj.varm["PCs"],
        variance=obj.uns["pca"]["variance"],
        variance_ratio=obj.uns["pca"]["variance_ratio"],
    )
    return validated(obj.obsm["X_pca"], a.n_obs, dims)


def validated(x, n, d):
    x = np.asarray(x, dtype=np.float32, order="C")
    require(
        x.shape == (n, d) and np.isfinite(x).all() and np.ptp(x, axis=0).max() > 0,
        f"expected finite nonconstant {n} × {d} representation, got {x.shape}",
    )
    return x


def batches(a, cfg):
    key = cfg["input"]["batch_key"]
    require(key and key in a.obs, "batch correction requires batch_key")
    batch = a.obs[key].astype(str)
    require(batch.nunique() >= 2, "batch correction needs at least two observed batches")
    return batch


def correct(x, batch, method, args, seed):
    """Backend-specific cell order and orientation checks, including interleaved batches."""
    n, d = x.shape
    opt = dict(args)
    if method == "harmony":
        import harmonypy

        if "ncores" in inspect.signature(harmonypy.run_harmony).parameters:
            opt.setdefault("ncores", 1)
        opt.setdefault("nclust", min(max(2, round(n / 30)), 100))
        require(2 <= opt["nclust"] <= n, "nclust must be between two and n_cells")
        fit = harmonypy.run_harmony(x.copy(), batch.to_frame("batch"), "batch", random_state=seed, **opt)
        result = np.asarray(fit.Z_corr)
        # harmonypy versions differ in orientation. The cell axis is unambiguous (d < n).
        if result.shape == (d, n):
            result = result.T
    elif method == "scanorama":
        import scanorama

        require(
            0 < opt["knn"] < batch.value_counts().min(), "Scanorama knn must be below the smallest batch size"
        )
        blocks = [np.flatnonzero(batch.to_numpy() == label) for label in batch.unique()]
        random.seed(seed)
        np.random.seed(seed)
        integrated = scanorama.assemble([x[ix].copy() for ix in blocks], verbose=0, **opt)
        require(len(integrated) == len(blocks), "Scanorama did not return all batches")
        result = np.empty_like(x)
        for ix, block in zip(blocks, integrated, strict=True):
            require(block.shape == (len(ix), d), "Scanorama changed a batch shape")
            result[ix] = block
    else:
        raise ValueError(method)
    result = validated(result, n, d)
    return result, {**opt, "unchanged_vs_input": bool(np.array_equal(x, result))}


def scvi_space(a, genes, cfg, strategy, dims, model_dir):
    import scvi

    args = strategy["params"]
    batch = batches(a, cfg)
    x = a.layers["counts"][:, a.var_names.get_indexer(genes)].astype(np.float32)
    require((x.sum(axis=1).A1 > 0).all(), "some cells have zero counts on the scVI modelling genes")
    obj = ad.AnnData(x, obs=batch.to_frame("batch"), var=pd.DataFrame(index=genes))
    scvi.settings.seed = cfg["seed"]
    scvi.model.SCVI.setup_anndata(obj, batch_key="batch")
    model = scvi.model.SCVI(
        obj, n_latent=dims, n_layers=args["n_layers"], gene_likelihood=args["gene_likelihood"]
    )
    model.train(
        max_epochs=args["max_epochs"],
        batch_size=args["batch_size"],
        accelerator=args["accelerator"],
        devices=1,
        enable_progress_bar=False,
        enable_checkpointing=False,
        logger=False,
        default_root_dir=str(model_dir.parent),
    )
    require(obj.obs_names.equals(a.obs_names) and obj.var_names.equals(genes), "scVI changed query order")
    z = validated(model.get_latent_representation(), a.n_obs, dims)
    model.save(str(model_dir), save_anndata=False)
    return z, {**args, "n_latent": dims, "device": str(model.device)}


def ad_space(a, x):
    obj = ad.AnnData(sparse.csr_matrix((a.n_obs, 0)), obs=pd.DataFrame(index=a.obs_names))
    obj.obsm["X_compare"] = x
    return obj


def graph_leiden(graph, resolution, seed, iterations):
    import scanpy as sc

    require(
        graph.shape[0] == graph.shape[1]
        and graph.nnz > 0
        and np.isfinite(graph.data).all()
        and (graph.data >= 0).all(),
        "invalid weighted graph",
    )
    obj = ad.AnnData(sparse.csr_matrix((graph.shape[0], 0)))
    sc.tl.leiden(
        obj,
        adjacency=graph,
        directed=False,
        use_weights=True,
        flavor="igraph",
        objective_function="modularity",
        resolution=float(resolution),
        random_state=int(seed),
        n_iterations=iterations,
        key_added="partition",
    )
    return obj.obs["partition"].astype(str).to_numpy()


def build_graph(a, x, cfg, strategy, k):
    import scanpy as sc

    obj = ad_space(a, x)
    if strategy["method"] == "bbknn":
        import bbknn

        options = dict(strategy["params"])
        obj.obs["batch"] = batches(a, cfg).astype("category")
        count = obj.obs["batch"].value_counts()
        within = options["neighbors_within_batch"]
        require(within <= count.min(), "BBKNN requires enough cells in each batch")
        require(
            within > 1 or options["computation"] != "cKDTree",
            "use KDTree for BBKNN with one neighbor per batch",
        )
        if options["trim"] is None:
            options["trim"] = 10 * within * len(count)
        bbknn.bbknn(
            obj,
            batch_key="batch",
            use_rep="X_compare",
            n_pcs=x.shape[1],
            metric="euclidean",
            pynndescent_random_state=cfg["seed"],
            **options,
        )
        settings = dict(options, n_batches=len(count), metric="euclidean", input_dims=x.shape[1])
    else:
        require(k + 1 < len(x), f"k+1 must be below n_cells: {k} + 1 vs {len(x)}")
        # Scanpy counts the query itself. Here k means other cells, as in directed purity.
        settings = {"n_neighbors": k + 1, "method": "umap", "metric": "euclidean", "random_state": cfg["seed"]}
        sc.pp.neighbors(obj, use_rep="X_compare", **settings)
    require(obj.obs_names.equals(a.obs_names), "graph cell order changed")
    graph = sparse.csr_matrix(obj.obsp["connectivities"])
    graph.eliminate_zeros()
    require(graph.shape == (len(x), len(x)) and np.isfinite(graph.data).all(), "invalid graph shape or weights")
    return obj, graph, settings


def make_layout(a, x, cfg, kind, native=None):
    import scanpy as sc

    obj = native if native is not None else ad_space(a, x)
    seed = cfg["seed"]
    if kind == "UMAP":
        opt = cfg["embedding"]["umap"]
        if native is None:
            require(opt["n_neighbors"] < len(x), "UMAP n_neighbors must be below n_cells")
            sc.pp.neighbors(
                obj,
                use_rep="X_compare",
                metric=opt["metric"],
                n_neighbors=opt["n_neighbors"],
                random_state=seed,
            )
        sc.tl.umap(obj, min_dist=opt["min_dist"], spread=opt["spread"], random_state=seed)
        xy = obj.obsm["X_umap"]
    else:
        perplexity = cfg["embedding"]["tsne"]["perplexity"]
        require(perplexity < len(x), "t-SNE perplexity must be below n_cells")
        sc.tl.tsne(obj, use_rep="X_compare", random_state=seed, perplexity=perplexity, n_jobs=1)
        xy = obj.obsm["X_tsne"]
    require(obj.obs_names.equals(a.obs_names), "embedding cell order changed")
    return pd.DataFrame(validated(xy, len(x), 2), index=a.obs_names, columns=["x", "y"])


def plan(cfg):
    grid = cfg["grid"]
    for n in grid["hvg"]:
        for s in cfg["strategies"]:
            for dims in s.get("dims_use", grid["dims_use"]):
                method, norm = s["method"], s["normalization"]
                space = f"{s['name']}_h{n}_d{dims}"
                base = {
                    "strategy": s["name"],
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
    a.write_h5ad(folder / "rna.h5ad")
    grid, seed = cfg["grid"], cfg["seed"]
    ranks = hvg_ranks(a, cfg)
    ranks.to_csv(folder / "hvg_ranks.tsv.gz", sep="\t", index_label="gene")
    spaces, records, problems, computed = {}, [], [], {}

    def issue(key, stage, error):
        msg = f"{type(error).__name__}: {error}"
        print(f"{key} {stage}: {msg}", file=sys.stderr, flush=True)
        problems.append({"id": key, "stage": stage, "reason": msg})
        with (folder / "issues.log").open("a", encoding="utf-8") as log:
            log.write(f"{key} [{stage}]\n")
            traceback.print_exception(error, file=log)
        return f"{stage}: {msg}"

    failures = {}

    def shared(stem, fn):
        if stem in failures:
            raise RuntimeError(failures[stem])
        if stem not in computed:
            try:
                x, options = fn()
                np.save(folder / (stem + ".npy"), x, allow_pickle=False)
                computed[stem] = options
            except BRANCH_ERRORS as exc:
                failures[stem] = issue(stem, "representation", exc)
                raise
        info = computed[stem]
        return np.load(folder / (stem + ".npy"), mmap_mode="r"), info

    selections = {}

    def representation(n, s, dims):
        norm, method = s["normalization"], s["method"]
        if n not in selections:
            selections[n] = choose_hvg(ranks, n)
        genes = selections[n]
        hvg_path = folder / f"hvg_{n}.tsv"
        if not hvg_path.exists():
            genes.to_csv(hvg_path, sep="\t", index_label="gene")
        require(not a.var.loc[genes.index, "excluded"].any(), "a selected model feature is excluded")
        if method == "scvi":
            stem = f"latent_{s['name']}_h{n}_d{dims}"
            arr, info = shared(
                stem, lambda: scvi_space(a, genes.index, cfg, s, dims, folder / (stem + "_model"))
            )
            return arr, stem, "X_scVI", info
        pca_id = f"pca_{norm}_h{n}"
        pcs, _ = shared(pca_id, lambda: (pca(a, genes.index, norm, cfg, folder / (pca_id + ".npz")), {}))
        require(dims <= pcs.shape[1], "dims_use exceeds pca_fit")
        if method in ("none", "bbknn"):
            return pcs[:, :dims], pca_id, "BBKNN graph" if method == "bbknn" else "X_pca", {}
        d = grid["integration_dims"]
        require(dims <= d <= pcs.shape[1], "require dims_use <= integration_dims <= pca_fit")
        stem = f"corrected_{s['name']}_h{n}"
        arr, opt = shared(stem, lambda: correct(pcs[:, :d], batches(a, cfg), method, s["params"], seed))
        if opt["unchanged_vs_input"]:
            audit["notes"].append(f"{stem} 结果与输入 PCA 逐值一致，未观察到校正移动。")
        return arr[:, :dims], stem, "X_" + method, opt

    def layouts(key, x, native=None):
        links = {}
        for name in ("UMAP", "tSNE"):
            if cfg["embedding"][name.lower()] is None:
                continue
            if native is not None and name == "tSNE":
                audit["notes"].append(f"{key} 仅产生图，不用原始 PCA 代替校正空间绘制 t-SNE。")
                continue
            path = f"{key}_{name}.tsv.gz"
            try:
                make_layout(a, x, cfg, name, native).to_csv(
                    folder / path, sep="\t", index_label="cell_id", float_format="%.17g"
                )
                links[name] = path
            except BRANCH_ERRORS as exc:
                issue(key, name, exc)
        require(links, f"no usable embedding for {key}")
        return links

    for strategy, params, space, planned in plan(cfg):
        print(f"Fitting {space}", flush=True)
        graph_only = strategy["method"] == "bbknn"
        try:
            x, stem, rep, effective = representation(params["hvg"], strategy, params["dims"])
            views = {} if graph_only else layouts(space, x)
            spec = {
                "id": space,
                "params": params,
                "coordinates": stem + ".npy",
                "reduction": rep,
                "graph_only": graph_only,
                "effective": effective,
                "views": views,
                "dimensions": x.shape[1],
            }
        except BRANCH_ERRORS as exc:
            reason = issue(space, "space", exc)
            records.extend(dict(r, status="failed", reason=reason) for r in planned)
            continue
        for rec in planned:
            name = rec["id"]
            try:
                obj, graph, graph_opts = build_graph(a, x, cfg, strategy, rec["params"]["k"])
                if graph_only:
                    spec["views"] = layouts(space, x, obj)
                graph_path = name + "_graph.npz"
                sparse.save_npz(folder / graph_path, graph)
                distances_path = name + "_distances.npz"
                sparse.save_npz(folder / distances_path, sparse.csr_matrix(obj.obsp["distances"]))
                labels = pd.DataFrame(index=a.obs_names)
                partitions = []
                for i, resolution in enumerate(grid["resolutions"]):
                    col = f"leiden_{i}"
                    try:
                        labels[col] = graph_leiden(graph, resolution, seed, cfg["clustering"]["n_iterations"])
                        partitions.append(
                            {
                                "id": f"{name}_r{i}",
                                "resolution": resolution,
                                "column": col,
                                "n_clusters": int(labels[col].nunique()),
                            }
                        )
                    except BRANCH_ERRORS as exc:
                        issue(name, f"resolution={resolution}", exc)
                require(partitions, "no usable Leiden partition")
                labels.to_csv(folder / (name + "_clusters.tsv.gz"), sep="\t", index_label="cell_id")
                rec.update(
                    status="completed",
                    labels=name + "_clusters.tsv.gz",
                    partitions=partitions,
                    graph=graph_path,
                    distances=distances_path,
                    graph_params=graph_opts,
                    graph_nnz=int(graph.nnz),
                )
                spaces[space] = spec
                del obj, graph, labels
            except BRANCH_ERRORS as exc:
                rec.update(status="failed", reason=issue(name, "graph", exc))
            records.append(rec)
        del x

    audit["notes"] = list(dict.fromkeys(audit["notes"]))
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
