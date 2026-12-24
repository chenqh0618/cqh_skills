"""Build display-only reductions from a verified fit, without changing its signature."""

import inspect
import numpy as np
import pandas as pd
from scipy import sparse

from inputs import require, save_json, digest


def layouts(a, cfg, fit, base, out):
    emb = cfg["embedding"]
    seed = cfg["seed"]
    require(emb["umap"] or emb["tsne"], "enable UMAP or t-SNE to render the viewer")
    dest = out / "layouts"
    dest.mkdir()
    links = {}
    for name, spec in fit["spaces"].items():
        x = np.load(base / spec["coordinates"], allow_pickle=False, mmap_mode="r")[:, : spec["dimensions"]]
        result = {}
        if spec["graph_only"]:
            require(emb["umap"], "a native graph-only branch needs UMAP for display")
            import scanpy as sc
            from backends.scanpy import ad_space

            (rec,) = [r for r in fit["records"] if r["space"] == name and r["status"] == "completed"]
            graph = sparse.load_npz(base / rec["graph"])
            obj = ad_space(a, x)
            obj.obsp["connectivities"] = graph
            obj.uns["neighbors"] = {
                "connectivities_key": "connectivities",
                "params": {"use_rep": "X_compare", "metric": "euclidean", "method": "umap"},
            }
            sc.tl.umap(obj, min_dist=emb["umap"]["min_dist"], spread=emb["umap"]["spread"], random_state=seed)
            require(obj.obs_names.equals(a.obs_names), "BBKNN changed row order")
            result["UMAP"] = obj.obsm["X_umap"]
        else:
            if emb["umap"]:
                from umap import UMAP

                opt = emb["umap"]
                require(opt["n_neighbors"] < len(x), "UMAP n_neighbors must be below n_cells")
                layout = (
                    {"compatibility_layout": True}
                    if "compatibility_layout" in inspect.signature(UMAP).parameters
                    else {}
                )
                result["UMAP"] = UMAP(**opt, **layout, random_state=seed, n_jobs=1).fit_transform(x)
            if emb["tsne"]:
                from sklearn.manifold import TSNE

                require(emb["tsne"]["perplexity"] < len(x), "t-SNE perplexity must be below n_cells")
                result["tSNE"] = TSNE(**emb["tsne"], random_state=seed, n_jobs=1).fit_transform(x)
        links[name] = {}
        for kind, xy in result.items():
            require(xy.shape == (a.n_obs, 2) and np.isfinite(xy).all() and np.ptp(xy) > 0, "invalid layout")
            path = dest / f"{name}_{kind}.tsv.gz"
            pd.DataFrame(xy, index=a.obs_names, columns=["x", "y"]).to_csv(
                path, sep="\t", index_label="cell_id", float_format="%.17g"
            )
            links[name][kind] = str(path.relative_to(out))
    save_json(
        dest / "layouts.json",
        dict(
            embedding=emb,
            seed=seed,
            views=links,
            fit_sha256=digest(base / "fit.json"),
            checksums={p: digest(out / p) for views in links.values() for p in views.values()},
        ),
    )
    return links
