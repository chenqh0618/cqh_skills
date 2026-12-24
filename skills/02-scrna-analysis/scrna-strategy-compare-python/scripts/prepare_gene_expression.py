#!/usr/bin/env python3
"""Export full, fixed log1p RNA and aligned embeddings to offline gene-search data blocks."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from prepare_reference_panel import coordinates
from scanpy_input import id_hash, require, save_json, validate_ids


def export(a, views, output, *, target_sum, limits=None):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    validate_ids(a.obs_names, "expression cells")
    validate_ids(a.var_names, "gene names")
    require(
        0 < a.n_obs < 2**31 and np.isfinite(target_sum) and target_sum > 0, "unsupported cell count or unit"
    )
    genes = a.var_names.tolist()
    coords = coordinates(Path(views), a.obs_names, output)
    x = sparse.csc_matrix(a.X, copy=True)
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    # Column offsets count nonzero cell/value pairs. Bound request size without splitting a gene.
    start, blocks = 0, []
    while start < len(genes):
        i = int(x.indptr[start])
        stop = np.searchsorted(x.indptr, i + 262144, side="right") - 1
        stop = min(len(genes), start + 256, max(start + 1, int(stop)))
        j = int(x.indptr[stop])
        offsets = (x.indptr[start : stop + 1] - i).tolist()
        values = x.data[i:j].astype("<f4", copy=False)
        require(
            np.isfinite(values).all() and (values > 0).all(), "expected finite nonnegative log1p expression"
        )
        blob = x.indices[i:j].astype("<i4", copy=False).tobytes() + values.tobytes()
        filename = hashlib.sha256(blob).hexdigest() + ".bin"
        (output / filename).write_bytes(blob)
        blocks.append({"file": filename, "offsets": offsets})
        start = stop
    index = {
        "format": 1,
        "layer": "X",
        "unit": f"RNA log1p / {target_sum:g}",
        "n_cells": a.n_obs,
        "cell_order_sha256": id_hash(a.obs_names),
        "genes": genes,
        "chunks": blocks,
        "coordinates": coords,
        "quantiles": [0.01, 0.99],
        "limits": limits or {},
    }
    save_json(output / "index.json", index)
    return index


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("rna", type=Path, help="fixed RNA H5AD, X = log1p after full-library normalization")
    p.add_argument("views", type=Path, help="TSV with record, embedding, path, x, y")
    p.add_argument("--target-sum", type=float, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    result = export(ad.read_h5ad(args.rna), args.views, args.out, target_sum=args.target_sum)
    print(f"{len(result['genes'])} genes, {result['n_cells']} cells, {len(result['chunks'])} blocks")
