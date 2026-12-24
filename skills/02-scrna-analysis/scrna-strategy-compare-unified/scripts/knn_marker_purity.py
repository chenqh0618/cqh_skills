#!/usr/bin/env python3
"""Exact, directed high-signal kNN purity on a fixed high-dimensional cell representation."""
import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist


def id_priority(ids):
    ids = np.asarray(ids, dtype=str)
    if len(np.unique(ids)) != len(ids) or np.any(ids == ""):
        raise ValueError("Cell IDs must be nonempty and unique")
    order = np.argsort(ids, kind="stable")
    ranks = np.empty_like(order)
    ranks[order] = np.arange(len(ids))
    return ranks


def exhaustive_neighbors(coords, priority, i, k):
    distances = cdist(coords[i:i+1], coords, metric="euclidean")[0]
    distances[i] = np.inf
    return np.lexsort((priority, distances))[:k]


def exact_neighbors(coords, ids, k, block_size=1024, workers=1):
    x = np.ascontiguousarray(coords, dtype=np.float64)
    if x.ndim != 2 or not x.shape[1] or len(x) != len(ids) or not np.isfinite(x).all():
        raise ValueError("Expected one finite row of coordinates per cell ID")
    if not 0 < k < len(x) or block_size < 1:
        raise ValueError("Require 0 < k < number of cells and a positive block size")
    priority = id_priority(ids)
    tree = cKDTree(x, leafsize=64)
    n_query = min(len(x), k + 2)
    neighbors = np.empty((len(x), k), dtype=np.int32)
    for start in range(0, len(x), block_size):
        end = min(start + block_size, len(x))
        ii = np.arange(start, end)
        distances, ix = tree.query(x[start:end], k=n_query, eps=0, p=2, workers=workers)
        outer = distances[:, -1].copy()
        distances[ix == ii[:, None]] = np.inf
        order = np.lexsort((priority[ix], distances), axis=1)[:, :k]
        chosen = np.take_along_axis(ix, order, axis=1)
        if n_query < len(x):
            cutoff = distances[np.arange(len(ii)), order[:, -1]]
            # A tie can extend beyond the query, including when self was omitted among duplicates.
            for j in np.flatnonzero(cutoff == outer):
                chosen[j] = exhaustive_neighbors(x, priority, ii[j], k)
        neighbors[start:end] = chosen
    return neighbors


def high_signal_masks(values, quantile=.9):
    x = np.asarray(values, dtype=np.float64)
    if x.ndim != 2 or not len(x) or not 0 <= quantile <= 1:
        raise ValueError("Expected a cell-by-signal matrix and a valid quantile")
    available = np.isfinite(x).all(axis=0)
    if np.any(~available & ~np.isnan(x).all(axis=0)):
        raise ValueError("Partially missing or infinite cell signal")
    cutoff = np.full(x.shape[1], np.nan)
    if available.any():
        cutoff[available] = np.quantile(x[:, available], quantile, axis=0, method="linear")
    return (x > 0) & (x >= cutoff), cutoff


def edge_counts(neighbors, high, sample_codes, n_samples, ks, block_size=1024):
    """Count outgoing high-to-high edges by center cell's sample, at each prefix k."""
    ns, signals = high.shape
    if len(neighbors) != ns or len(sample_codes) != ns or max(ks) > neighbors.shape[1] or min(ks) < 1:
        raise ValueError("Incompatible neighborhoods, masks, samples or k")
    counts = np.zeros((len(ks), n_samples, signals), dtype=np.int64)
    for start in range(0, ns, block_size):
        stop = min(start + block_size, ns)
        adjacent = high[neighbors[start:stop]]
        previous = 0
        totals = np.zeros((stop-start, signals), dtype=np.int32)
        for i in np.argsort(ks):
            k = ks[i]
            totals += adjacent[:, previous:k].sum(axis=1, dtype=np.int32)
            np.add.at(counts[i], sample_codes[start:stop], totals * high[start:stop])
            previous = k
    return counts


def rank_purities(scores):
    """Rank within one fixed cell set and scope by exact edge fractions."""
    top, unavailable = [], []
    for (kind, signal), group in scores.groupby(["signal_type", "signal"], sort=False):
        if group.branch.duplicated().any() or group.n_high.nunique(dropna=False) != 1 or group.n_cells.nunique() != 1 or group.cutoff.nunique(dropna=False) != 1:
            raise ValueError(f"Inconsistent branches or high-signal definition: {kind}/{signal}")
        n, h = int(group.n_cells.iat[0]), int(group.n_high.iat[0])
        reason = None
        if group.cutoff.isna().all():
            reason = "信号不可用"
        elif h < 2:
            reason = f"高信号细胞 {h}/{n:,}，至少需要 2 个"
        elif h == n:
            reason = "所有细胞均为高信号"
        else:
            ordered = []
            for row in group.to_dict("records"):
                a, b = int(row["high_high_edges"]), int(row["neighbor_slots"])
                if b != h * int(row["k"]) or not 0 <= a <= b:
                    raise ValueError("Invalid edge counts")
                ordered.append((Fraction(a,b), row["branch"], row))
            ordered.sort(key=lambda item: (-item[0], item[1]))
            if len(ordered) > 1 and ordered[0][0] == ordered[-1][0]:
                reason = "所有成功分支的局部纯度相同"
            else:
                for rank, (fraction, _, row) in enumerate(ordered[:3], 1):
                    top.append(dict(row, rank=rank, same_purity_branches=sum(x[0]==fraction for x in ordered)))
        if reason:
            unavailable.append(dict(signal_type=kind, signal=signal, n_cells=n, n_high=h, reason=reason))
    return (pd.DataFrame(top, columns=[*scores.columns,"rank","same_purity_branches"]),
            pd.DataFrame(unavailable, columns=["signal_type","signal","n_cells","n_high","reason"]))


def score_rows(names, n, totals, cutoff, k, edges, branch):
    rows = []
    for j,(kind,name) in enumerate(names):
        h = int(totals[j])
        slots = h*k
        rows.append(dict(signal_type=kind,signal=name,branch=branch,k=k,n_cells=n,n_high=h,
                         cutoff=cutoff[j],high_high_edges=int(edges[j]),neighbor_slots=slots,
                         purity=edges[j]/slots if slots else np.nan,
                         baseline=(h-1)/(n-1) if h else np.nan))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)
    calc = sub.add_parser("score")
    for key in ("coordinates","signals","output"):
        calc.add_argument("--"+key, type=Path, required=True)
    calc.add_argument("--space-id", required=True)
    calc.add_argument("--dimensions", nargs="+", required=True)
    calc.add_argument("--kind", choices=["gene","module"], required=True)
    calc.add_argument("--columns", nargs="+", required=True)
    calc.add_argument("--id", default="cell_id")
    calc.add_argument("--k", nargs="+", type=int, default=[15,20,30])
    ranking = sub.add_parser("rank")
    for key in ("scores","top3","unavailable"):
        ranking.add_argument("--"+key, type=Path, required=True)
    args = ap.parse_args()
    if args.command == "rank":
        top, bad = rank_purities(pd.read_csv(args.scores, sep="\t"))
        for table, path in [(top,args.top3),(bad,args.unavailable)]:
            table.to_csv(path, sep="\t", index=False)
        return
    def load(path):
        df = pd.read_csv(path, sep="\t", dtype={args.id:str},keep_default_na=False).set_index(args.id)
        if not df.index.is_unique or "" in df.index:
            raise ValueError("Invalid cell IDs")
        return df
    x, y = load(args.coordinates), load(args.signals)
    if set(x.index) != set(y.index):
        raise ValueError("Coordinate and signal cell sets differ")
    high, cutoff = high_signal_masks(y.loc[x.index,args.columns].replace("",np.nan))
    ks = sorted(set(args.k))
    neighbors = exact_neighbors(x[args.dimensions],x.index,max(ks))
    edges = edge_counts(neighbors,high,np.zeros(len(x),dtype=int),1,ks)
    rows = []
    for i,k in enumerate(ks):
        rows.extend(score_rows([(args.kind,col) for col in args.columns],len(x),high.sum(axis=0),cutoff,k,
                               edges[i,0],f"{args.space_id}_k{k}"))
    pd.DataFrame(rows).to_csv(args.output,sep="\t",index=False)


if __name__=="__main__":
    main()

