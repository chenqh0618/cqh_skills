"""Validate the joint plan, read one fixed RNA matrix and reserve validation features."""

from __future__ import annotations

import hashlib
import json
import re
import sys
from importlib import metadata
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.utils.sparsefuncs import mean_variance_axis

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "assets/reference_config.json"
MOUSE_TISSUES = ("lung", "airway", "lung and airways")
DEFAULTS = {
    "none": {},
    "harmony": {"max_iter_harmony": 10, "verbose": False},
    "scanorama": {"knn": 20, "approx": False, "sigma": 15, "alpha": 0.1, "batch_size": 5000},
    "bbknn": {"neighbors_within_batch": 3, "trim": None, "computation": "cKDTree"},
    "scvi": {
        "max_epochs": 100,
        "accelerator": "cpu",
        "batch_size": 128,
        "n_layers": 2,
        "gene_likelihood": "nb",
    },
}
EXTRA_ARGS = {
    "harmony": {
        "theta",
        "lamb",
        "sigma",
        "nclust",
        "tau",
        "block_size",
        "max_iter_kmeans",
        "epsilon_cluster",
        "epsilon_harmony",
        "ncores",
    }
}
SEURAT_ARGS = {
    "none": {},
    "harmony": {"max_iter": 10, "ncores": 1},
    "rpca": {"k.anchor": 5, "k.weight": 100, "k.score": 30},
}
PACKAGES = [
    "anndata",
    "scanpy",
    "numpy",
    "scipy",
    "scikit-learn",
    "umap-learn",
    "numba",
    "pynndescent",
    "pandas",
    "h5py",
    "igraph",
    "leidenalg",
    "matplotlib",
    "pillow",
    "pyucell",
    "harmonypy",
    "scanorama",
    "annoy",
    "bbknn",
    "scvi-tools",
    "torch",
    "lightning",
    "scikit-misc",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def strings(values, what, *, empty=False):
    require(
        isinstance(values, list)
        and (empty or values)
        and all(isinstance(x, str) and x.strip() == x and x for x in values)
        and len(values) == len(set(values)),
        f"{what}: expected distinct nonempty names",
    )
    return values


def read_json(path):
    def unique(items):
        result = {}
        for k, v in items:
            require(k not in result, f"{path}: duplicate key {k}")
            result[k] = v
        return result

    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=unique)


def save_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def id_hash(ids):
    return hashlib.sha256("\n".join(ids).encode("utf-8")).hexdigest()


def versions():
    result = {"python": sys.version.split()[0]}
    for pkg in PACKAGES:
        try:
            result[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            result[pkg] = None
    return result


def merge(base, patch, path="config"):
    require(isinstance(patch, dict), f"{path} must be an object")
    for k, v in patch.items():
        require(k in base, f"unknown option {path}.{k}")
        if isinstance(base[k], dict) and base[k] and isinstance(v, dict) and k != "symbols_by_species":
            merge(base[k], v, f"{path}.{k}")
        else:
            base[k] = v
    return base


def positive_int(x):
    return type(x) is int and x > 0


def axis(values, name, validate=positive_int):
    require(
        isinstance(values, list)
        and values
        and all(validate(x) for x in values)
        and len(set(values)) == len(values),
        f"invalid or duplicate {name}",
    )


def resolve(path, *, require_source=True):
    request = read_json(path)
    cfg = merge(read_json(TEMPLATE), request)
    inp, grid, ev, policy = (cfg[k] for k in ("input", "grid", "evaluation", "reference_policy"))
    for section, key in [
        (inp, "h5ad"),
        (inp, "seurat_rds"),
        (inp, "cells_file"),
        (cfg["panels"], "modules_file"),
        (policy, "reference"),
    ]:
        if section[key] is not None:
            require(isinstance(section[key], str) and section[key].strip(), f"invalid path {key}")
            section[key] = str((Path(path).parent / Path(section[key]).expanduser()).resolve())
    require(
        bool(inp["h5ad"]) != bool(inp["seurat_rds"]), "specify exactly one of input.h5ad and input.seurat_rds"
    )
    if require_source:
        require(Path(inp["h5ad"] or inp["seurat_rds"]).is_file(), "missing RNA input")
    seurat = cfg["seurat"]
    if seurat["rscript"] and "/" in seurat["rscript"]:
        seurat["rscript"] = str((Path(path).parent / Path(seurat["rscript"]).expanduser()).resolve())
    require(
        seurat["nn_method"] in ("rann", "annoy") and 0 <= seurat["prune_snn"] < 1,
        "invalid Seurat graph options",
    )
    require(positive_int(seurat["sct_ncells"]), "invalid sct_ncells")
    if inp["seurat_rds"]:
        require(
            inp["counts_layer"] == "counts" and inp["assay"],
            "Seurat input requires an explicit assay and counts",
        )
        if "strategies" not in request:
            cfg["strategies"] = [dict(backend="seurat", method=k) for k in SEURAT_ARGS]
    require(isinstance(inp["counts_layer"], str) and inp["counts_layer"], "explicit counts_layer required")
    for role in ("mitochondrial", "ribosomal", "sex_markers"):
        require(type(cfg["hvg_exclusions"][role]["enabled"]) is bool, f"{role}.enabled must be boolean")
    require(isinstance(inp["obs_filter"], dict), "obs_filter must be an object mapping obs columns to lists")
    require(not (inp["obs_filter"] and inp["cells_file"]), "choose cells_file or obs_filter")
    strings(inp["celltypes"], "input.celltypes", empty=True)
    strings(inp["condition_keys"], "condition_keys", empty=True)
    strings(cfg["context"]["metadata"], "context.metadata", empty=True)
    strings(cfg["hvg_exclusions"]["extra_symbols"], "extra_symbols", empty=True)
    strings(ev["states"], "evaluation.states", empty=True)
    for key in ("sample_strata", "compare_ids", "detail_ids"):
        strings(ev[key], "evaluation." + key, empty=True)
    if ev["reference_genes"] is not None:
        strings(ev["reference_genes"], "reference_genes", empty=True)
    from evidence import check_policy

    check_policy(ev)
    for key in (
        "k",
        "min_cells",
        "min_units",
        "panel_cap",
        "panel_limit",
        "asw_cap",
        "full_partition_limit",
    ):
        require(positive_int(ev[key]), f"evaluation.{key} must be a positive integer")
    require(ev["min_units"] >= 2, "min_units must be at least 2 for selection")
    require(
        all(np.isfinite(ev[k]) and ev[k] >= 0 for k in ("f1_tolerance", "rho_tolerance")),
        "evaluation tolerances must be nonnegative",
    )
    for key in ("markers", "confirmation"):
        require(isinstance(ev[key], dict), f"evaluation.{key} must map each label to gene(s)")
        for name, genes in ev[key].items():
            strings([name], key)
            ev[key][name] = strings([genes] if isinstance(genes, str) else genes, key)
    require(
        not (marker_set(ev["markers"]) & marker_set(ev["confirmation"])),
        "selection and confirmation genes overlap",
    )
    require(
        not (ev["state_population"] and ev["state_type_column"]),
        "declare state_population or state_type_column, not both",
    )
    require(
        ev["reference_kind"] in ("internal", "independent", "external")
        if ev["label"]
        else not ev["reference_kind"] and not ev["parent"],
        "declare label and reference_kind together",
    )
    require(policy["mode"] in ("auto", "off", "on"), "reference_policy.mode must be auto, off or on")
    is_lung = inp["species"] == "Mus musculus" and inp["tissue"] in MOUSE_TISSUES
    require(
        policy["scope"] in ("", "Epithelial", "Stromal", "Endothelial", "Immune"), "invalid reference scope"
    )
    require(
        policy["mode"] != "on" or (is_lung and not ev["label"] and inp["unit_key"]),
        "reference on requires confirmed mouse lung, an independent unit and no competing label",
    )
    if cfg["panels"]["preset"] is not None:
        organism = cfg["panels"]["preset"].split("_")[0]
        human = inp["species"] == "Homo sapiens" and inp["tissue"] == "lung" and inp["stage"] == "adult"
        require(
            (organism == "mouse" and is_lung) or (organism == "human" and human),
            "confirm species and tissue for lung presets, including stage=adult for human lung",
        )
    require(cfg["hvg"]["flavor"] in ("seurat", "seurat_v3"), "unsupported hvg.flavor")
    for key in ("hvg", "dims_use", "k"):
        axis(grid[key], f"grid.{key}")
    axis(grid["resolutions"], "resolutions", lambda x: type(x) in (float, int) and np.isfinite(x) and x > 0)
    require(all(positive_int(grid[k]) for k in ("pca_fit", "integration_dims")), "invalid fit dimensions")
    require(type(cfg["seed"]) is int and 0 <= cfg["seed"] < 2**31, "invalid seed")
    seeds = [cfg["seed"], *cfg["clustering"]["repeat_seeds"]]
    axis(seeds, "clustering seeds", lambda x: type(x) is int and 0 <= x < 2**31)
    require(
        positive_int(cfg["clustering"]["n_iterations"]) or cfg["clustering"]["n_iterations"] == -1,
        "invalid Leiden n_iterations",
    )
    require(
        all(np.isfinite(v) and v > 0 for v in cfg["normalization"].values()), "invalid normalization values"
    )
    require(0 < cfg["ranking"]["quantile"] < 1 and positive_int(cfg["ranking"]["workers"]), "invalid ranking")
    require(positive_int(cfg["panels"]["max_rank"]) and cfg["panels"]["max_rank"] >= 2, "invalid max_rank")
    require(type(cfg["html"]["gene_expression"]) is bool, "gene_expression must be boolean")
    umap, tsne = cfg["embedding"]["umap"], cfg["embedding"]["tsne"]
    if umap is not None:
        require(
            positive_int(umap["n_neighbors"])
            and umap["n_neighbors"] >= 2
            and 0 <= umap["min_dist"] <= umap["spread"]
            and umap["spread"] > 0,
            "invalid UMAP parameters",
        )
    if tsne is not None:
        require(
            isinstance(tsne, dict) and set(tsne) == {"perplexity"} and tsne["perplexity"] > 0,
            "tsne expects a positive perplexity",
        )
    require(isinstance(cfg["strategies"], list) and cfg["strategies"], "empty strategy list")
    names = set()
    for item in cfg["strategies"]:
        require(
            isinstance(item, dict)
            and "method" in item
            and set(item)
            <= {"name", "method", "normalization", "params", "dims_use", "k", "backend", "batch_key"},
            f"invalid strategy {item}",
        )
        method = item["method"]
        backend = item.setdefault("backend", "seurat" if inp["seurat_rds"] else "scanpy")
        require(backend in ("scanpy", "seurat"), f"unknown backend {backend}")
        is_r = backend == "seurat"
        defaults = SEURAT_ARGS if is_r else DEFAULTS
        require(method in defaults, f"unsupported {backend} method {method}")
        if method == "none":
            require(item.get("batch_key") is None, "none does not correct a batch")
        else:
            item.setdefault("batch_key", inp["batch_key"])
            require(isinstance(item["batch_key"], str) and item["batch_key"], f"{method} needs batch_key")
        norm = item.setdefault(
            "normalization", "LogNormalize" if is_r else "counts" if method == "scvi" else "log1p"
        )
        allowed_norms = (
            ("LogNormalize", "SCT")
            if is_r
            else ("counts",)
            if method == "scvi"
            else ("log1p", "log1p_scaled", "pearson")
        )
        require(norm in allowed_norms, f"incompatible normalization for {backend}/{method}")
        if is_r:
            require(
                min(seeds) > 0 and cfg["clustering"]["n_iterations"] > 0,
                "Seurat requires positive seeds and iterations",
            )
        prefix = "seurat_" if is_r else ""
        name = item.setdefault(
            "name", prefix + (method if norm in ("log1p", "counts", "LogNormalize") else norm + "_" + method)
        )
        require(
            isinstance(name, str) and re.fullmatch(r"[A-Za-z0-9_-]+", name) and name not in names,
            f"duplicate or unsafe strategy name {name}",
        )
        names.add(name)
        options = item.get("params", {})
        extra = {"theta", "lambda", "sigma", "nclust", "early_stop"} if is_r and method == "harmony" else set()
        allowed = set(defaults[method]) | (extra if is_r else EXTRA_ARGS.get(method, set()))
        require(
            isinstance(options, dict) and set(options) <= allowed, f"invalid parameters for {name}: {options}"
        )
        item["params"] = {**defaults[method], **options}
        if method == "rpca":
            require(
                all(positive_int(v) for v in item["params"].values()),
                "RPCA neighborhood parameters must be positive integers",
            )
        axis(item.get("dims_use", grid["dims_use"]), f"{name}.dims_use")
        if method == "scvi":
            for key in ("max_epochs", "batch_size", "n_layers"):
                require(positive_int(item["params"][key]), f"{name}: invalid {key}")
        if method == "scanorama":
            require(
                positive_int(item["params"]["knn"])
                and positive_int(item["params"]["batch_size"])
                and type(item["params"]["approx"]) is bool,
                f"{name}: invalid Scanorama parameters",
            )
        if method == "bbknn":
            require(
                "k" not in item and positive_int(item["params"]["neighbors_within_batch"]),
                "BBKNN uses neighbors_within_batch, not k",
            )
            require(
                item["params"]["computation"] in ("cKDTree", "KDTree", "annoy", "pynndescent"),
                "unsupported BBKNN search",
            )
        else:
            axis(item.get("k", grid["k"]), f"{name}.k")
    return cfg


def marker_set(mapping):
    return {gene for genes in mapping.values() for gene in ([genes] if isinstance(genes, str) else genes)}


def validate_ids(ids, name):
    require(
        len(ids)
        and ids.is_unique
        and not ids.hasnans
        and all(isinstance(x, str) and x.strip() and not re.search(r"[\t\r\n]", x) for x in ids),
        f"{name}: expected unique nonempty string IDs without tabs or newlines",
    )


def selected_ids(obs, inp):
    validate_ids(obs.index, "obs_names")
    if inp["cells_file"]:
        selected = pd.read_csv(
            inp["cells_file"], sep="\t", dtype=str, keep_default_na=False, usecols=["cell_id"]
        )
        ids = pd.Index(selected["cell_id"])
        validate_ids(ids, "cells_file")
        missing = ids.difference(obs.index)
        require(not len(missing), f"{len(missing)} cells absent in H5AD: {missing[:4].tolist()}")
        return ids
    mask = np.ones(len(obs), dtype=bool)
    for key, levels in inp["obs_filter"].items():
        require(key in obs and isinstance(levels, list) and levels, f"invalid obs_filter for {key}")
        values = obs[key].astype("string")
        missing = set(map(str, levels)) - set(values.dropna())
        require(not missing, f"{key}: unknown filter levels {missing}")
        mask &= values.isin(list(map(str, levels))).to_numpy(dtype=bool)
    require(mask.any(), "empty cell selection")
    return obs.index[mask]


def obs_keys(cfg):
    inp, ev, context = cfg["input"], cfg["evaluation"], cfg["context"]
    return list(
        dict.fromkeys(
            x
            for x in (
                inp["unit_key"],
                inp["batch_key"],
                *(s.get("batch_key") for s in cfg["strategies"]),
                cfg["seurat"]["normalization_key"],
                cfg["hvg"]["batch_key"],
                *ev["sample_strata"],
                *inp["condition_keys"],
                ev["label"],
                ev["parent"],
                ev["state_type_column"],
                *context["metadata"],
                context["soupx_removed_percent"],
                context["scrublet"],
            )
            if x
        )
    )


def read_counts(inp):
    """Read just the requested matrix. Preserve external selection order even for a disk slice."""
    from anndata import io

    layer = inp["counts_layer"]
    loc = {"X": "X", "raw.X": "raw/X"}.get(layer, "layers/" + layer)
    with h5py.File(inp["h5ad"], "r") as f:
        require(loc in f, f"missing counts matrix {loc}, no fallback to X")
        obs = io.read_elem(f["obs"])
        var = io.read_elem(f["raw/var" if layer == "raw.X" else "var"])
        validate_ids(var.index, "var_names")
        ids = selected_ids(obs, inp)
        positions = obs.index.get_indexer(ids)
        node = f[loc]
        matrix = io.sparse_dataset(node) if isinstance(node, h5py.Group) else node
        require(matrix.shape == (len(obs), len(var)), "counts and annotations have incompatible shapes")
        if isinstance(node, h5py.Group):
            if len(ids) == len(obs) and np.array_equal(positions, np.arange(len(ids))):
                counts = sparse.csr_matrix(matrix.to_memory())
            else:
                counts = sparse.csr_matrix(matrix[positions, :])
        else:
            # h5py requires sorted fancy indices. Bound the size of a dense read.
            step = max(1, min(1024, 16_000_000 // max(1, len(var))))
            blocks = []
            for start in range(0, len(ids), step):
                ix = positions[start : start + step]
                order = np.argsort(ix)
                blocks.append(sparse.csr_matrix(matrix[ix[order], :][np.argsort(order)]))
            counts = sparse.vstack(blocks, format="csr")
    require(len(ids) >= 3, "need at least three cells")
    data = counts.data
    for start in range(0, len(data), 2_000_000):
        v = data[start : start + 2_000_000]
        require(
            np.isfinite(v).all() and np.all(v >= 0) and np.all(v == np.floor(v)),
            "expected finite nonnegative integer RNA counts, check counts_layer",
        )
    counts.sum_duplicates()
    counts.eliminate_zeros()
    counts.sort_indices()
    require(np.all(counts.sum(axis=1, dtype=np.float64).A1 > 0), "zero RNA library in selected cells")
    return counts, obs.loc[ids].copy(), var, len(obs)


def features(var, cfg):
    inp, rules = cfg["input"], cfg["hvg_exclusions"]
    symbol_key, chromosome = inp["symbol_key"], inp["chromosome_key"]
    if symbol_key:
        require(symbol_key in var, f"missing var symbol field {symbol_key}")
        symbols = var[symbol_key].astype("string").fillna("").str.strip()
    else:
        symbols = pd.Series(var.index, index=var.index, dtype="string")
    unmapped = (symbols == "") | symbols.str.match(r"^ENS[A-Z]*G\d+(?:\.\d+)?$", case=False)
    require(not unmapped.all(), "Ensembl IDs require a verified var symbol_key, not symbol regexes on IDs")
    # A partial annotation may retain Ensembl IDs as names. Keep the counts and report them;
    # no symbol-based model decision is justified for those features.
    if unmapped.any():
        require(
            not set(var.index[unmapped]).intersection(symbols[~unmapped]),
            "feature ID collides with mapped symbol",
        )
        symbols.loc[unmapped] = var.index[unmapped]
    require(not symbols.str.contains(r"[\t\r\n]").any(), "invalid gene symbols")
    codes, names = pd.factorize(symbols, sort=False)
    symbols = pd.Series(pd.Index(names).astype(str))
    masks = {"unmapped": np.bincount(codes, weights=unmapped, minlength=len(names)) > 0}
    reserved = marker_set(cfg["evaluation"]["markers"]) | marker_set(cfg["evaluation"]["confirmation"])
    masks["reserved"] = symbols.isin(reserved).to_numpy(dtype=bool)
    for key in ("mitochondrial", "ribosomal"):
        masks[key] = symbols.str.match(rules[key]["symbol_pattern"], case=False).to_numpy(dtype=bool)
    if chromosome:
        require(chromosome in var, f"missing var chromosome field {chromosome}")
        chr_values = var[chromosome].astype("string").fillna("").str.upper()
        require(chr_values.ne("").all(), "incomplete chromosome annotation")
        mito = chr_values.isin(["M", "MT", "CHRM", "CHRMT"])
        masks["mitochondrial"] = np.bincount(codes, weights=mito, minlength=len(names)) > 0
    sex = rules["sex_markers"]["symbols_by_species"].get(inp["species"], [])
    extra = rules["extra_symbols"]
    for key, genes in (("sex_markers", sex), ("extra_symbols", extra)):
        masks[key] = symbols.str.upper().isin([g.upper() for g in genes]).to_numpy(dtype=bool)
    reasons = [[] for _ in names]
    for key, mask in masks.items():
        if key in ("unmapped", "extra_symbols", "reserved") or rules[key]["enabled"]:
            for i in np.flatnonzero(mask):
                reasons[i].append(key)
    gene_info = pd.DataFrame(masks, index=pd.Index(names, name="gene").astype(str))
    gene_info["excluded"] = [bool(r) for r in reasons]
    gene_info["reason"] = [",".join(r) for r in reasons]
    gene_info["n_features"] = np.bincount(codes)
    mapping = pd.DataFrame(
        {
            "feature_id": var.index,
            "gene": gene_info.index[codes],
            "reason": gene_info["reason"].to_numpy()[codes],
        }
    )
    return codes, gene_info, mapping


def prepare(cfg):
    inp, ev = cfg["input"], cfg["evaluation"]
    if inp["seurat_rds"]:
        from backends.seurat import read_rds

        x, obs, var, n_input = read_rds(cfg)
    else:
        x, obs, var, n_input = read_counts(inp)
    notes = []
    for key in obs_keys(cfg):
        require(key in obs and key != "cell_id", f"missing or reserved obs field: {key}")
        if key in (ev["label"], ev["parent"]) and key not in (inp["unit_key"], inp["batch_key"]):
            obs[key] = obs[key].astype("string").fillna("")
        else:
            require(
                not obs[key].isna().any() and obs[key].astype(str).str.strip().ne("").all(),
                f"missing values in {key}",
            )
    obs = obs[obs_keys(cfg)].copy()
    obs.index = pd.Index(obs.index.astype(str), name="cell_id")
    unit, batch = inp["unit_key"], inp["batch_key"]
    if unit is None or obs[unit].nunique() < 2:
        notes.append("独立样本不足，仅作描述。")
    batch_fields = list(dict.fromkeys(s["batch_key"] for s in cfg["strategies"] if s["method"] != "none"))
    for batch in batch_fields:
        for col in inp["condition_keys"]:
            levels = obs[col].nunique()
            coverage = obs.groupby(batch, observed=True)[col].nunique()
            if levels > 1 and coverage.min() < levels:
                notes.append(
                    f"{batch} 与 {col} 未完全交叉，{int((coverage < levels).sum())}/{len(coverage)} 个分组只覆盖部分条件。校正可能同时改变生物差异。"
                )
    if ev["contrast"]:
        con = ev["contrast"]
        fields = [con["group"], *con.get("strata", [])]
        require(
            set(fields) <= set(inp["condition_keys"]) and unit,
            "contrast needs unit and protected condition_keys",
        )
        for key in fields:
            require(
                obs.groupby(unit, observed=True)[key].nunique().max() == 1,
                f"contrast field {key} varies within independent unit",
            )
        require(
            con["test"] != con["control"]
            and {con["test"], con["control"]} <= set(obs[con["group"]].astype(str)),
            "contrast requires two distinct observed string levels",
        )
    codes, info, mapping = features(var, cfg)
    missing = (marker_set(ev["markers"]) | marker_set(ev["confirmation"])) - set(info.index)
    require(not missing, f"undefined evaluation markers: {sorted(missing)}")
    if info.unmapped.any():
        notes.append(f"{int(info.unmapped.sum())} 个未映射 feature 保留原 ID 与计数，未进入 HVG 候选。")
    if len(info) != len(var):
        # Sum feature counts, never averages of logged expression. Do not merge case variants.
        collapse = sparse.csr_matrix(
            (np.ones(len(codes), dtype=np.int64), (np.arange(len(codes)), codes)), shape=(len(var), len(info))
        )
        before = x.sum(axis=1, dtype=np.float64).A1
        x = (x @ collapse).tocsr()
        require(
            np.array_equal(before, x.sum(axis=1, dtype=np.float64).A1), "gene aggregation changed library sizes"
        )
        notes.append(f"{len(var)} 个 feature 按精确符号合并为 {len(info)} 个基因，逐细胞文库总量不变。")
    # Sparse feature aggregation can return an unsorted CSR matrix. Its transpose
    # must be a canonical dgCMatrix for the R bridge, with no explicit zeros.
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    require(x.has_canonical_format, "failed to canonicalize RNA counts")
    sex = cfg["hvg_exclusions"]["sex_markers"]
    if sex["enabled"] and not sex["symbols_by_species"].get(inp["species"]):
        notes.append("未配置该物种的性别标记，未执行该类排除。")
    # Avoid pandas nullable string fields unsupported by older AnnData writers.
    for key in obs:
        if pd.api.types.is_string_dtype(obs[key]):
            obs[key] = pd.Categorical(obs[key].astype(str))
    a = ad.AnnData(x.astype(np.float32), obs=obs, var=info)
    a.layers["counts"] = x
    from sklearn.utils.sparsefuncs import inplace_csr_row_scale

    inplace_csr_row_scale(a.X, cfg["normalization"]["target_sum"] / a.X.sum(axis=1, dtype=np.float64).A1)
    np.log1p(a.X.data, out=a.X.data)
    a.uns["log1p"] = {"base": None}
    symbols_upper = set(info.index.str.upper())
    meta = {
        "n_input": n_input,
        "n_cells": a.n_obs,
        "n_features": len(var),
        "n_genes": a.n_vars,
        "n_excluded": int(info.excluded.sum()),
        "cell_order_sha256": id_hash(a.obs_names),
        "gene_order_sha256": id_hash(a.var_names),
        "notes": notes,
        "batch_fields": batch_fields,
        "extra_not_found": [
            s for s in cfg["hvg_exclusions"]["extra_symbols"] if s.upper() not in symbols_upper
        ],
        "group_sizes": {
            k: {str(v): int(n) for v, n in obs[k].value_counts().items()}
            for k in dict.fromkeys(
                [
                    unit,
                    inp["batch_key"],
                    *(s.get("batch_key") for s in cfg["strategies"]),
                    *inp["condition_keys"],
                ]
            )
            if k
        },
    }
    return a, mapping, meta


def hvg_ranks(a, config):
    """One deterministic per-unit ranking on eligible genes, reusable across N and PCA recipes."""
    import scanpy as sc

    key = config["hvg"]["batch_key"]
    groups = a.obs.groupby(key, observed=True, sort=False).indices if key else {"all": np.arange(a.n_obs)}
    flavor = config["hvg"]["flavor"]
    ranks = np.full((a.n_vars, len(groups)), np.nan)
    matrix = a.X if flavor == "seurat" else a.layers["counts"]
    for col, (unit, ix) in enumerate(groups.items()):
        require(len(ix) >= 2, f"HVG stratum {unit} has fewer than two cells")
        part = matrix[ix] if len(groups) > 1 else matrix
        _, var = mean_variance_axis(part.astype(np.float64, copy=False), axis=0)
        eligible = np.flatnonzero((~a.var.excluded.to_numpy()) & (var > 0))
        require(len(eligible) >= 2, f"insufficient variable eligible genes for {unit}")
        data = ad.AnnData(part[:, eligible])
        stat = sc.pp.highly_variable_genes(
            data, flavor=flavor, inplace=False, n_top_genes=len(eligible) if flavor == "seurat_v3" else None
        )
        score = stat["dispersions_norm" if flavor == "seurat" else "variances_norm"].to_numpy()
        ok = np.isfinite(score)
        ix = eligible[ok][np.argsort(-score[ok], kind="stable")]
        ranks[ix, col] = np.arange(1, len(ix) + 1)
    return pd.DataFrame(ranks, index=a.var_names, columns=[f"rank:{g}" for g in groups])


def choose_hvg(ranks, n):
    valid = ranks.dropna(how="all")
    stats = pd.DataFrame(
        {
            "top_batches": (valid <= n).sum(axis=1),
            "median_rank": valid.median(axis=1, skipna=True),
            "valid_batches": valid.count(axis=1),
        }
    )
    stats = stats.sort_values(
        ["top_batches", "median_rank", "valid_batches"], ascending=[False, True, False], kind="stable"
    )
    require(len(stats) >= n, f"requested {n} HVGs but only {len(stats)} eligible finite ranks")
    return stats.iloc[:n].copy()
