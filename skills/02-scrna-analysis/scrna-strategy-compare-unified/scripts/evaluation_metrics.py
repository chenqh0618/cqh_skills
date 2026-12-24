"""Metrics on one fixed population. Sample-held-out scores use biological units."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score, average_precision_score, silhouette_samples
from sklearn.neighbors import NearestNeighbors

UNKNOWN = ""


def nearest(x, query, reference, k, exclude_self=False):
    model = NearestNeighbors(algorithm="brute", metric="euclidean", n_jobs=1).fit(x[reference])
    nn = reference[model.kneighbors(x[query], n_neighbors=k + int(exclude_self), return_distance=False)]
    if exclude_self:
        nn = np.stack([row[row != center][:k] for row, center in zip(nn, query)])
    return nn


def cross_unit(x, units, k):
    nn = np.full((len(units), k), -1, dtype=np.int64)
    if not len(units):
        return nn
    for unit in np.unique(units):
        ref = np.flatnonzero(units != unit)
        query = np.flatnonzero(units == unit)
        if len(ref) >= k:
            nn[query] = nearest(x, query, ref, k)
    return nn


def vote(y, nn):
    labels, codes = np.unique(y, return_inverse=True)
    counts = np.zeros((len(nn), len(labels)), dtype=int)
    np.add.at(counts, (np.arange(len(nn))[:, None], codes[nn]), 1)
    return labels[counts.argmax(axis=1)]


def macro(table, key):
    by_type = table.groupby(["parent", "label"])[key].mean()
    return by_type.groupby("parent").mean()


def classification(y, predicted, units, parents, cfg, emit):
    rows = []
    for name in np.unique(y):
        truth, calls = y == name, predicted == name
        by_unit = (
            pd.DataFrame({"unit": units, "truth": truth, "calls": calls, "tp": truth & calls})
            .groupby("unit")
            .sum()
        )
        eligible = truth.sum() >= cfg["min_cells"] and (by_unit.truth > 0).sum() >= cfg["min_units"]
        for unit, row in by_unit.iterrows():
            f1 = 2 * row.tp / (row.truth + row.calls) if row.truth else np.nan
            recall = row.tp / row.truth if row.truth else np.nan
            info = dict(
                unit=unit,
                label=name,
                parent=parents[name],
                cells=int(row.truth),
                calls=int(row.calls),
                tp=int(row.tp),
                eligible=eligible,
            )
            emit("f1", f1, "unit_label", **info)
            emit("recall", recall, "unit_label", **info)
            if eligible and row.truth:
                rows.append(dict(info, f1=f1, recall=recall))
    if not rows:
        emit("macro_f1", np.nan, reason="no reference label meets cell and unit support")
        return
    a = pd.DataFrame(rows)
    for key in ["f1", "recall"]:
        by_parent = macro(a, key)
        for parent, value in by_parent.items():
            emit("macro_" + key, value, "class", parent=parent)
        emit(
            "macro_" + key,
            by_parent.mean(),
            cells=len(y),
            units=len(np.unique(units)),
            labels=a.label.nunique(),
            groups=len(by_parent),
        )
    for unit in np.unique(units):
        rest = a[a.unit != unit]
        if len(rest) and rest.label.nunique() == a.label.nunique():
            emit("macro_f1", macro(rest, "f1").mean(), "delete_unit", unit=unit)


def partition_map(clusters, y, units):
    labels = np.unique(y[y != UNKNOWN])
    u, ui = np.unique(units, return_inverse=True)
    c, ci = np.unique(clusters, return_inverse=True)
    keep = y != UNKNOWN
    hist = np.zeros((len(u), len(c), len(labels)))
    np.add.at(hist, (ui[keep], ci[keep], np.searchsorted(labels, y[keep])), 1)
    frac = hist / np.maximum(hist.sum(axis=2, keepdims=True), 1)
    pred = np.full(len(y), UNKNOWN, object)
    for i in range(len(u)):
        votes = frac.sum(axis=0) - frac[i]
        targets = labels[votes.argmax(axis=1)].astype(object)
        targets[votes.sum(axis=1) < 1e-9] = UNKNOWN
        pred[ui == i] = targets[ci[ui == i]]
    return pred


def check_partition(c, md, cfg, parents, emit):
    y, units = md.label.to_numpy(), md.unit.to_numpy()
    known = y != UNKNOWN
    emit("clusters", len(np.unique(c)), cells=len(c))
    if not known.any():
        emit("macro_f1", np.nan, reason="no fixed identity reference")
        return None
    if len(np.unique(y[known])) >= 2:
        emit("reference_ari", adjusted_rand_score(y[known], c[known]), cells=int(known.sum()))
    ct = pd.crosstab(y[known], c[known])
    for name, value in (1 - ct.div(ct.sum(axis=1), axis=0).pow(2).sum(axis=1)).items():
        emit("fragmentation", value, "label", label=name, parent=parents[name], cells=int(ct.loc[name].sum()))
    if md.unit[known].nunique() < 2 or md.label[known].nunique() < 2:
        emit("macro_f1", np.nan, reason="at least two reference identities and independent units required")
        return None
    pred = partition_map(c, y, units)
    classification(y[known], pred[known], units[known], parents, cfg, emit)
    return pred


def check_markers(md, pred, markers, parents, emit):
    for target, column in markers.items():
        if target not in parents:
            emit("marker_ap", np.nan, "label", label=target, reason="target outside reference")
            continue
        for unit, grp in md[md.parent == parents[target]].groupby("unit", sort=False):
            i = grp.index.to_numpy()
            pos = pred[i] == target
            score = grp[column].to_numpy(dtype=float)
            if not np.isfinite(score).all():
                raise ValueError(f"non-finite marker: {column}")
            info = dict(
                label=target, parent=parents[target], unit=unit, cells=len(pos), positive=int(pos.sum())
            )
            emit("marker_prevalence", pos.mean(), "unit_label", **info)
            if pos.any() and not pos.all():
                ap = average_precision_score(pos, score)
                emit("marker_ap", ap, "unit_label", **info)
                emit("marker_ap_lift", ap - pos.mean(), "unit_label", **info)
            else:
                emit("marker_ap", np.nan, "unit_label", reason="no positive or negative mapped member", **info)


def seed_stability(seed_labels, emit):
    if len(seed_labels) < 2:
        emit("min_seed_ari", np.nan, reason="fewer than two native seed partitions")
        return
    aris = []
    for (s, a), (t, b) in combinations(seed_labels.items(), 2):
        pair = f"{s}/{t}"
        ari = adjusted_rand_score(a, b)
        aris.append(ari)
        emit("seed_ari", ari, "seed_pair", pair=pair, cells=len(a))
        ct = pd.crosstab(a, b)
        n = ct.to_numpy()
        j = n / (n.sum(axis=1)[:, None] + n.sum(axis=0)[None, :] - n)
        for matrix, counts, src, dst, name in [
            (j, n, ct.index, ct.columns, pair),
            (j.T, n.T, ct.columns, ct.index, f"{t}/{s}"),
        ]:
            for i, cl in enumerate(src):
                bidx = int(matrix[i].argmax())
                emit(
                    "best_cluster_jaccard",
                    matrix[i, bidx],
                    "cluster",
                    label=str(cl),
                    matched=str(dst[bidx]),
                    pair=name,
                    cells=int(counts[i].sum()),
                )
    emit("min_seed_ari", min(aris), seed_pairs=len(aris))


def evaluate_space(x, md, cfg, parents, emit):
    k = cfg["k"]
    known = np.flatnonzero(md.label.to_numpy() != UNKNOWN)
    if len(known) and md.label.iloc[known].nunique() >= 2:
        u = md.unit.to_numpy()[known]
        y = md.label.to_numpy()[known]
        nn = cross_unit(x[known], u, k)
        ok = nn[:, 0] >= 0
        if ok.any():
            classification(y[ok], vote(y, nn[ok]), u[ok], parents, cfg, emit)
        else:
            emit("macro_f1", np.nan, reason="no held-out unit has k eligible training cells")
        rng = np.random.default_rng(cfg["seed"])
        idx = cfg.get("_asw_panel")
        if idx is None:
            idx = np.sort(rng.choice(known, min(cfg["asw_cap"], len(known)), replace=False))
        labels = md.label.to_numpy()[idx]
        supported = pd.Series(labels).value_counts()
        idx = idx[np.isin(labels, supported.index[supported >= 2])]
        labels = md.label.to_numpy()[idx]
        if 1 < len(np.unique(labels)) < len(labels):
            sil = silhouette_samples(x[idx], labels)
            by_unit = (
                pd.DataFrame({"label": labels, "unit": md.unit.to_numpy()[idx], "asw": sil})
                .groupby(["label", "unit"])
                .asw.agg(["mean", "size"])
            )
            for (name, unit), r in by_unit.iterrows():
                emit(
                    "label_asw",
                    r["mean"],
                    "unit_label",
                    label=name,
                    parent=parents[name],
                    unit=unit,
                    cells=int(r["size"]),
                )
            by_label = by_unit["mean"].groupby("label").mean()
            for name, val in by_label.items():
                emit(
                    "label_asw", val, "label", label=name, parent=parents[name], cells=int(sum(labels == name))
                )
            emit("label_asw", by_label.groupby(by_label.index.map(parents)).mean().mean(), cells=len(idx))
        else:
            emit("label_asw", np.nan, reason="insufficient supported labels on common ASW panel")
    else:
        emit("macro_f1", np.nan, reason="fewer than two fixed reference identities")
    fields = cfg["condition"]
    if not fields or not len(known) or md.unit.nunique() < 2:
        emit("mixing_gap", np.nan, reason="requires reference, independent units and declared condition strata")
        return
    groups = md.iloc[known].groupby(["label", *fields], dropna=False).groups
    for name in np.unique(md.label.to_numpy()[known]):
        for values in md[fields].drop_duplicates().itertuples(index=False, name=None):
            if (name, *values) not in groups:
                emit(
                    "mixing_gap",
                    np.nan,
                    "stratum",
                    label=name,
                    cells=0,
                    units=0,
                    stratum=dict(zip(fields, map(str, values))),
                    reason="no anchored cell in design stratum",
                )
    mix = []
    for key, group in groups.items():
        idx = np.array(group)
        name = key[0]
        stratum = dict(zip(fields, map(str, key[1:])))
        u = md.unit.to_numpy()[idx]
        if len(idx) <= k or len(set(u)) < 2:
            emit(
                "mixing_gap",
                np.nan,
                "stratum",
                label=name,
                cells=len(idx),
                units=len(set(u)),
                stratum=stratum,
                reason="n<=k or only one independent unit",
            )
            continue
        nn = nearest(x, idx, idx, k, True)
        observed = np.mean(md.unit.to_numpy()[nn] != u[:, None], axis=1)
        gaps = []
        for unit in np.unique(u):
            take = u == unit
            expected = 1 - (take.sum() - 1) / (len(idx) - 1)
            obs = observed[take].mean()
            gaps.append(obs - expected)
            info = dict(
                label=name,
                parent=parents[name],
                unit=unit,
                stratum=stratum,
                cells=int(take.sum()),
                units=len(set(u)),
            )
            for metric, val in [
                ("mixing_observed", obs),
                ("mixing_expected", expected),
                ("mixing_gap", obs - expected),
            ]:
                emit(metric, val, "unit_stratum", **info)
        mix.append((name, parents[name], np.mean(gaps)))
    if mix:
        a = pd.DataFrame(mix, columns=["label", "parent", "gap"])
        by_parent = a.groupby(["parent", "label"]).gap.mean().groupby("parent").mean()
        for p, v in by_parent.items():
            emit("mixing_gap", v, "class", parent=p)
        emit("mixing_gap", by_parent.mean(), strata=len(mix))
    else:
        emit("mixing_gap", np.nan, reason="no estimable condition stratum")


def state_groups(md, cfg):
    if cfg.get("state_type_column"):
        groups = md[cfg["state_type_column"]]
    elif cfg.get("state_population"):
        return [(str(cfg["state_population"]), np.arange(len(md)))]
    elif cfg.get("label"):
        groups = md.label
    elif cfg.get("parent"):
        groups = md.parent
    else:
        return [("未声明类型", np.arange(len(md)))]
    valid = ~groups.isin(cfg["unknown"])
    return [(str(name), np.flatnonzero((groups == name) & valid)) for name in sorted(groups[valid].unique())]


def evaluate_state(x, md, cfg, emit):
    if not cfg["states"]:
        return
    for population, idx in state_groups(md, cfg):

        def by_type(metric, value, scope="summary", **meta):
            emit(metric, value, scope, population=population, **meta)

        evaluate_state_group(x[idx], md.iloc[idx].reset_index(drop=True), cfg, by_type)


def evaluate_state_group(x, md, cfg, emit):
    modules = cfg["states"]
    if not modules:
        return
    # Each caller supplies a fixed population. Eligibility never uses treatment labels.
    units = md.unit.to_numpy()
    nn = cross_unit(x, units, cfg["k"])
    ok = nn[:, 0] >= 0
    contrast = cfg.get("contrast")
    scores = md[modules].to_numpy(dtype=float)
    predictions = np.zeros_like(scores)
    # Use the same distance-ordered sum for every program. Changing the number
    # of columns must not change floating-point ties in Spearman ranks.
    for j in range(cfg["k"]):
        predictions[ok] += scores[nn[ok, j]]
    predictions[ok] /= cfg["k"]
    for column, module in enumerate(modules):
        z = scores[:, column]
        if not np.isfinite(z).all():
            raise ValueError(f"non-finite state: {module}")
        rows = []
        for unit in sorted(set(units[ok])):
            idx = np.flatnonzero(ok & (units == unit))
            hat = predictions[idx, column]
            rho = np.nan
            if len(idx) >= 3 and np.ptp(z[idx]) > 0 and np.ptp(hat) > 0:
                rho = float(spearmanr(z[idx], hat).statistic)
            info = dict(unit=unit, label=module, cells=len(idx))
            emit(
                "state_rho",
                rho,
                "unit_module",
                reason="" if np.isfinite(rho) else "constant scores or fewer than three cells",
                **info,
            )
            # Expected score under uniform sampling from the exact eligible pool.
            # This is conditional on leaving the query unit out, not the grand mean.
            chance = (z.sum() - z[idx].sum()) / (len(z) - len(idx))
            row = dict(unit=unit, raw=z[idx].mean(), predicted=hat.mean(), chance=chance, rho=rho)
            emit("state_observed", row["raw"], "unit_module", **info)
            emit("state_reconstructed", row["predicted"], "unit_module", **info)
            emit("state_chance", chance, "unit_module", **info)
            if contrast:
                for f in [contrast["group"], *contrast.get("strata", [])]:
                    col = md.iloc[idx][f]
                    if col.nunique() != 1:
                        raise ValueError(f"contrast metadata varies within independent unit: {unit}/{f}")
                    row[f] = col.iloc[0]
            rows.append(row)
        if not rows:
            emit(
                "state_rho",
                np.nan,
                "module",
                label=module,
                reason="insufficient independent units or eligible neighbors",
            )
            continue
        a = pd.DataFrame(rows)
        emit("state_rho", a.rho.mean(), "module", label=module, units=int(a.rho.notna().sum()))
        if not contrast:
            continue
        fields = contrast.get("strata", [])
        for key, b in a.groupby(fields) if fields else [((), a)]:
            key = key if isinstance(key, tuple) else (key,)
            group = contrast["group"]
            test = b[b[group] == contrast["test"]]
            ctrl = b[b[group] == contrast["control"]]
            info = dict(
                label=module,
                stratum=dict(zip(fields, map(str, key))),
                test_units=len(test),
                control_units=len(ctrl),
            )
            if min(len(test), len(ctrl)) < 2:
                emit(
                    "effect_change",
                    np.nan,
                    "contrast",
                    reason="fewer than two independent units in an arm",
                    **info,
                )
                continue
            raw = test.raw.mean() - ctrl.raw.mean()
            pred = test.predicted.mean() - ctrl.predicted.mean()
            chance = test.chance.mean() - ctrl.chance.mean()
            for metric, v in [
                ("effect_original", raw),
                ("effect_predicted", pred),
                ("effect_change", pred - raw),
                ("effect_chance", chance),
            ]:
                emit(metric, v, "contrast", **info)


def within_unit_graphs(x, md, cfg):
    graphs = {}
    units = md.unit.to_numpy()
    for population, ids in state_groups(md, cfg):
        for unit in np.unique(units[ids]):
            idx = ids[units[ids] == unit]
            if len(idx) > cfg["k"]:
                graphs[(population, unit)] = (idx, nearest(x, idx, idx, cfg["k"], True))
    return graphs


def topology(x, units, reference, k, emit):
    for (population, unit), (idx, ref) in reference.items():
        nn = nearest(x, idx, idx, k, True)
        hits = (nn[:, :, None] == ref[:, None, :]).any(axis=2).sum(axis=1)
        emit(
            "within_unit_jaccard",
            np.mean(hits / (2 * k - hits)),
            "unit",
            unit=unit,
            population=population,
            cells=len(idx),
        )
