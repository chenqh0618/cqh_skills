"""Exhaustive fixed-label screening. Only the expensive native repeats are shortlisted."""

from collections import defaultdict
import numpy as np
import pandas as pd

from evaluation_metrics import UNKNOWN


class FullScreen:
    """One pass per partition on all called cells. No cell-subsampling threshold for admission."""

    def __init__(self, md, parents, cfg):
        self.keep = md.label.ne(UNKNOWN).to_numpy()
        self.labels, self.y = np.unique(md.label[self.keep].to_numpy(), return_inverse=True)
        self.units, self.u = np.unique(md.unit[self.keep].to_numpy(), return_inverse=True)
        self.U, self.L = len(self.units), len(self.labels)
        self.parents = np.array([parents[label] for label in self.labels])
        self.truth = np.bincount(self.u * self.L + self.y, minlength=self.U * self.L).reshape(self.U, self.L)
        self.support = (self.truth.sum(0) >= cfg["min_cells"]) & ((self.truth > 0).sum(0) >= cfg["min_units"])
        self.protected = set(cfg.get("protected_labels", []))
        self.valid = self.U >= 2 and self.L >= 2 and self.support.any()

    def score(self, clusters):
        codes, levels = pd.factorize(clusters, sort=False)
        if len(codes) != len(self.keep) or (codes < 0).any():
            raise ValueError("invalid or missing cluster membership")
        if not self.valid:
            return np.nan, len(levels), {}
        K = len(levels)
        c = codes[self.keep]
        # Bound scratch memory even for very fine partitions. All unit strata are used
        # within each block so training votes exactly exclude the query unit.
        width = max(1, 2_000_000 // (self.U * self.L))
        calls = np.zeros_like(self.truth)
        hits = np.zeros_like(self.truth)
        for start in range(0, K, width):
            k = min(width, K - start)
            take = (c >= start) & (c < start + k)
            code = (self.u[take] * k + c[take] - start) * self.L + self.y[take]
            hist = np.bincount(code, minlength=self.U * k * self.L).reshape(self.U, k, self.L)
            total = hist.sum(axis=2)
            frac = hist / np.maximum(1, total[:, :, None])
            votes = frac.sum(axis=0, keepdims=True) - frac
            pred = votes.argmax(axis=2)
            ui, ci = np.where(votes.sum(axis=2) >= 1e-9)
            lab = pred[ui, ci]
            np.add.at(calls, (ui, lab), total[ui, ci])
            np.add.at(hits, (ui, lab), hist[ui, ci, lab])
        good = self.truth > 0
        f1 = np.divide(2.0 * hits, self.truth + calls, out=np.full(hits.shape, np.nan), where=good)
        # Match classification(): unit -> identity -> parent, equal weight at each level.
        macro = np.mean(
            [
                np.nanmean(f1[:, self.support & (self.parents == family)], axis=0).mean()
                for family in np.unique(self.parents[self.support])
            ]
        )
        guard = {}
        for j, label in enumerate(self.labels):
            if label in self.protected and good[:, j].sum() >= 2:
                guard[label] = float(np.mean(hits[good[:, j], j] / self.truth[good[:, j], j]))
        return float(macro), K, guard


def shortlist(rows, cfg):
    """Additive user inclusions, global near ties, family coverage and matched controls.

    Input rows may also be reconstructed from audited all-cell F1 tables. A missing
    reference never turns an arbitrary ID into a biological winner.
    """
    if not rows:
        return set()
    by_id = {r["candidate"]: r for r in rows}
    if len(by_id) != len(rows):
        raise ValueError("duplicate candidate in screening")
    reasons = defaultdict(list)
    families = defaultdict(list)
    tol = cfg["f1_tolerance"]
    valid = [r for r in rows if np.isfinite(r["full_F1"])]
    most = max((r["full_F1"] for r in valid), default=np.nan)

    def add(row, reason):
        if reason not in reasons[row["candidate"]]:
            reasons[row["candidate"]].append(reason)

    def priority(r):
        return (-r["full_F1"], float(r["resolution"]), r["candidate"])

    for r in rows:
        families[r["family"]].append(r)
        r["best_F1_gap"] = most - r["full_F1"]
        r["near"] = bool(r["best_F1_gap"] <= tol + 1e-12)
        if r["near"]:
            add(r, "global_near_tie")
        if len(rows) <= cfg["full_partition_limit"]:
            add(r, "small_grid")
    for family in families.values():
        rated = sorted((r for r in family if np.isfinite(r["full_F1"])), key=priority)
        if not rated:
            add(min(family, key=lambda r: (float(r["resolution"]), r["candidate"])), "diagnostic_only")
            continue
        add(rated[0], "family_best")
        near = [r for r in rated if rated[0]["full_F1"] - r["full_F1"] <= tol + 1e-12]
        add(min(near, key=lambda r: (float(r["resolution"]), priority(r))), "coarsest_near_tie")
        for lab in cfg.get("protected_labels", []):
            supported = [r for r in rated if lab in r.get("protected_recall", {})]
            if supported:
                add(max(supported, key=lambda r: r["protected_recall"][lab]), "protected:" + lab)
    for key in cfg.get("detail_ids", []):
        if key not in by_id:
            raise ValueError(f"unknown requested detail partition {key}")
        add(by_id[key], "requested")
    if cfg.get("baseline"):
        base = [r for r in valid if r.get("space") == cfg["baseline"]]
        if base:
            add(min(base, key=priority), "baseline")

    # Baseline space is declared by the adapter after matching model features,
    # normalization, backend and dimension. Do not infer it from a branch name.
    def resolution_key(row):
        # A JSON literal 0.57 and the computed value 57 * .01 differ by one ULP.
        # Fail explicitly below if normalization makes the match ambiguous.
        return format(float(row["resolution"]), ".14g")

    lookup = defaultdict(list)
    for r in rows:
        lookup[r.get("space"), r.get("k"), resolution_key(r)].append(r)
    for r in rows:
        baseline = r.get("baseline")
        matches = lookup.get((baseline, r.get("k"), resolution_key(r)), []) if baseline else []
        if len(matches) > 1:
            raise ValueError(f"ambiguous matched control for {r['candidate']}")
        match = matches[0] if matches else None
        r["matched_control"] = match["candidate"] if match else ""
        r["delta_F1"] = r["full_F1"] - match["full_F1"] if match else np.nan
        if match and match is not r and r["candidate"] in reasons:
            add(match, "matched_control")
    for r in rows:
        r["review_reason"] = "|".join(reasons.get(r["candidate"], []))
        r["selected"] = bool(r["review_reason"])
        if r["near"] and not r["selected"]:
            raise RuntimeError("near-optimal partition was omitted")
    return set(reasons)
