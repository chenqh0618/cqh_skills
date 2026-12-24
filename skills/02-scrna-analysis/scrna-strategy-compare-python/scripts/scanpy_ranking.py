"""Rank signal concentration and verify per-unit numerators on the same cells."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from knn_marker_purity import (
    edge_counts,
    exact_neighbors,
    high_signal_masks,
    rank_purities,
    score_rows,
)
from rank_signal_clusters import FIELDS, STATS, top_clusters
from scanpy_fit import read_frame
from scanpy_input import id_hash, require, save_json


def export_table(rows, columns, path):
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False, float_format="%.17g")


def count_rows(base, fit, records, ids, names, high, cutoffs, quantile):
    totals = high.sum(axis=0)
    for rec in records:
        spec = fit["spaces"][rec["space"]]
        p = rec["params"]
        labels = read_frame(base / rec["labels"], ids)
        for part in rec["partitions"]:
            codes, levels = pd.factorize(labels[part["column"]], sort=False)
            counts = np.bincount(codes)
            hits = np.zeros((len(levels), len(names)), dtype=np.int64)
            np.add.at(hits, codes, high)
            for j, (kind, signal) in enumerate(names):
                for i, cluster in enumerate(levels):
                    yield {
                        "signal_type": kind,
                        "signal": signal,
                        "branch": rec["id"],
                        "normalization": p["normalization"],
                        "integration": p["integration"],
                        "reduction": spec["reduction"],
                        "hvg": p["hvg"],
                        "pc": "NA" if p["integration"] == "scvi" else p["dims"],
                        "dims": p["dims"],
                        "k": p["k"],
                        "resolution": part["resolution"],
                        "cluster": str(cluster),
                        "top_pct": round(100 * (1 - quantile), 10),
                        "cutoff": float(cutoffs[j]),
                        "n_cells": len(ids),
                        "n_clusters": len(levels),
                        "n_high": int(totals[j]),
                        "size": int(counts[i]),
                        "hits": int(hits[i, j]),
                    }


def by_unit_top(records, base, top, ids, high, names, codes, units):
    rows = []
    for rec in records:
        selected = [r for r in top if r["branch"] == rec["id"]]
        if not selected:
            continue
        labels = read_frame(base / rec["labels"], ids)
        cols = {p["resolution"]: p["column"] for p in rec["partitions"]}
        for r in selected:
            mask = labels[cols[r["resolution"]]].to_numpy() == r["cluster"]
            signal = high[:, names.index((r["signal_type"], r["signal"]))]
            total = {}
            for field, selection in [("size", mask), ("n_high", signal), ("hits", mask & signal)]:
                total[field] = np.bincount(codes[selection], minlength=len(units))
                require(int(total[field].sum()) == r[field], "F1 per-sample totals disagree")
            for i, unit in enumerate(units):
                row = {k: r[k] for k in ("signal_type", "signal", "rank", "branch", "resolution", "cluster")}
                rows.append(dict(row, unit=unit, **{key: counts[i] for key, counts in total.items()}))
    return rows


def rank(a, cfg, values, fields, fit, base, out):
    out = Path(out)
    out.mkdir()
    ids = a.obs_names
    require(
        id_hash(ids) == fit["input"]["cell_order_sha256"] and values.index.equals(ids), "ranking order mismatch"
    )
    records = [r for r in fit["records"] if r["status"] == "completed"]
    requested = {(k, name): f for k in ("gene", "module") for name, f in fields[k].items()}
    names = [key for key, spec in requested.items() if "reason" not in spec]
    matrix = values[[requested[key]["column"] for key in names]]
    quantile = cfg["ranking"]["quantile"]
    high, cutoff = high_signal_masks(matrix.to_numpy(), quantile)
    totals = high.sum(axis=0)
    unit = cfg["input"]["unit_key"]
    if unit:
        codes, units = pd.factorize(a.obs[unit].astype(str), sort=False)
    else:
        codes, units = np.zeros(len(ids), dtype=int), ["unassigned"]
    per_unit = np.zeros((len(units), len(names)), dtype=np.int64)
    np.add.at(per_unit, codes, high)
    columns = [*FIELDS, "dims"]
    winners, notes = [], []
    with gzip.open(out / "signal_cluster_counts.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        # Keep exact sorting while bounding the number of candidate clusters held in memory.
        for start in range(0, len(names), 32):
            sel = slice(start, start + 32)
            group = list(count_rows(base, fit, records, ids, names[sel], high[:, sel], cutoff[sel], quantile))
            writer.writerows(group)
            top, reasons = top_clusters({**r, "resolution": str(r["resolution"])} for r in group)
            winners.extend(dict(r, resolution=float(r["resolution"])) for r in top)
            notes.extend(reasons)
    export_table(winners, ["rank", *columns, *STATS], out / "signal_cluster_top3.tsv")
    selected = by_unit_top(records, base, winners, ids, high, names, codes, units)
    export_table(
        selected,
        ["signal_type", "signal", "rank", "branch", "resolution", "cluster", "unit", "size", "n_high", "hits"],
        out / "signal_cluster_by_unit.tsv",
    )

    rows, samples, spaces = [], {}, {}
    for space, spec in fit["spaces"].items():
        if spec["graph_only"] or not names:
            continue
        branches = [r for r in records if r["space"] == space]
        ks = [r["params"]["k"] for r in branches]
        x = np.load(base / spec["coordinates"], allow_pickle=False, mmap_mode="r")[:, : spec["dimensions"]]
        neighbors = exact_neighbors(x, ids, max(ks), workers=cfg["ranking"]["workers"])
        counted = edge_counts(
            neighbors,
            high,
            codes,
            len(units),
            ks,
            block_size=max(1, min(1024, 16_000_000 // (max(ks) * len(names)))),
        )
        spaces[space] = {
            "k": ks,
            "dimensions": spec["dimensions"],
            "coordinates_sha256": fit["checksums"][spec["coordinates"]],
        }
        for i, rec in enumerate(branches):
            rows.extend(score_rows(names, len(ids), totals, cutoff, ks[i], counted[i].sum(axis=0), rec["id"]))
            samples[rec["id"]] = counted[i]
        del x, neighbors
    scores = pd.DataFrame(
        rows,
        columns=[
            "signal_type",
            "signal",
            "branch",
            "k",
            "n_cells",
            "n_high",
            "cutoff",
            "high_high_edges",
            "neighbor_slots",
            "purity",
            "baseline",
        ],
    )
    scores.to_csv(out / "knn_all.tsv.gz", sep="\t", index=False, float_format="%.17g")
    top, bad = rank_purities(scores)
    top.to_csv(out / "knn_top3.tsv", sep="\t", index=False)
    bad.to_csv(out / "knn_unranked.tsv", sep="\t", index=False)
    sample_rows = []
    for r in top.to_dict("records"):
        j = names.index((r["signal_type"], r["signal"]))
        edges = samples[r["branch"]][:, j]
        require(
            edges.sum() == r["high_high_edges"] and per_unit[:, j].sum() * r["k"] == r["neighbor_slots"],
            "kNN per-sample totals disagree",
        )
        for i, key in enumerate(units):
            sample_rows.append(
                {
                    "signal_type": r["signal_type"],
                    "signal": r["signal"],
                    "branch": r["branch"],
                    "rank": r["rank"],
                    "unit": key,
                    "k": r["k"],
                    "n_high": per_unit[i, j],
                    "high_high_edges": edges[i],
                    "neighbor_slots": per_unit[i, j] * r["k"],
                }
            )
    export_table(
        sample_rows,
        ["signal_type", "signal", "branch", "rank", "unit", "k", "n_high", "high_high_edges", "neighbor_slots"],
        out / "knn_by_unit.tsv",
    )
    save_json(
        out / "scope.json",
        {
            "quantile": quantile,
            "compare": "positive and >= linear quantile",
            "cell_order_sha256": id_hash(ids),
            "units": unit,
            "f1_notes": notes,
            "spaces": spaces,
            "exclude_self": True,
            "knn": "Euclidean, exact, distance ties by cell ID, no graph-only strategies",
        },
    )
    missing = {(r.signal_type, r.signal): r.reason for r in bad.itertuples()}
    result = {}
    for metric, selected, keep in [
        ("f1", winners, ("resolution", "cluster", "f1", "same_f1_branches")),
        ("knn", top.to_dict("records"), ("k", "purity", "baseline", "same_purity_branches")),
    ]:
        best = {(r["signal_type"], r["signal"]): r for r in selected if r["rank"] == 1}
        targets = []
        for pair, field in requested.items():
            target = {"signal_type": pair[0], "signal": pair[1]}
            if "label" in field:
                target["label"] = field["label"]
            if pair in best:
                target.update({k: best[pair][k] for k in ("branch", *keep)})
            elif "reason" in field:
                target["reason"] = field["reason"]
            elif metric == "knn":
                target["reason"] = missing.get(pair, "没有可比较的高维表示。")
            else:
                target["reason"] = "缺少多簇分区，或高信号为空或覆盖全部细胞。"
            targets.append(target)
        result[metric + "_targets"] = targets
    save_json(out / "targets.json", result)
    return result
