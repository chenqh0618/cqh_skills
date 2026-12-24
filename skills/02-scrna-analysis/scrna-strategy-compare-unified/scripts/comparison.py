"""Explain differences on fixed IDs without constructing the full grid squared."""

from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations
import gzip
import json
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

from knn_marker_purity import exact_neighbors


def overlap(left, right):
    """Nonzero contingency cells only. Jaccard is unchanged by renaming clusters."""
    l, il = np.unique(left.astype(str), return_inverse=True)
    r, ir = np.unique(right.astype(str), return_inverse=True)
    na, nb = np.bincount(il), np.bincount(ir)
    keys, ic, hits = np.unique(il * len(r) + ir, return_inverse=True, return_counts=True)
    ia, ib = np.divmod(keys, len(r))
    jac = hits / (na[ia] + nb[ib] - hits)
    best_a, best_b = np.zeros(len(l)), np.zeros(len(r))
    np.maximum.at(best_a, ia, jac)
    np.maximum.at(best_b, ib, jac)
    mutual = (best_a[ia] == jac) & (best_b[ib] == jac)
    a_degree = np.bincount(ia)[ia]
    b_degree = np.bincount(ib)[ib]
    rows = pd.DataFrame(
        dict(
            left_cluster=l[ia],
            right_cluster=r[ib],
            intersection=hits,
            left_n=na[ia],
            right_n=nb[ib],
            left_fraction=hits / na[ia],
            right_fraction=hits / nb[ib],
            jaccard=jac,
            left_best=best_a[ia] == jac,
            right_best=best_b[ib] == jac,
            reciprocal_best=mutual,
            left_to_n=a_degree,
            right_from_n=b_degree,
        )
    )
    return rows, jac[ic], mutual[ic]


def matched_changes(grid, info):
    """Adjacent tested settings, other recorded factors fixed. Never call a multi-factor edit a main effect."""
    fixed = ("backend", "normalization", "integration", "batch_key", "hvg", "dims", "k", "resolution")
    signatures = {}
    for row in grid:
        params = {k: row.get(k) for k in fixed}
        settings = info[row["candidate"]].get("settings", {})
        params.update({"param." + k: json.dumps(v, sort_keys=True) for k, v in settings.items()})
        # Different integration methods necessarily use different method-specific arguments.
        # Such pairs are recipe comparisons, never effects of a shared numeric parameter.
        signatures[row["candidate"]] = params
    axes = sorted({k for p in signatures.values() for k in p})
    for axis in axes:
        groups = defaultdict(list)
        for row in grid:
            d = signatures[row["candidate"]]
            if d.get(axis) is None:
                continue
            if axis == "integration":
                key = tuple((k, d.get(k)) for k in fixed if k not in ("integration", "batch_key"))
            else:
                key = tuple((k, d.get(k)) for k in axes if k != axis)
            groups[key].append(row)
        for records in groups.values():

            def get(row):
                return signatures[row["candidate"]][axis]

            def order(row):
                value = get(row)
                if axis.startswith("param."):
                    value = json.loads(value)
                if isinstance(value, (int, float)):
                    return (0, float(value), row["candidate"])
                return (1, str(value), row["candidate"])

            records.sort(key=order)
            if axis in ("hvg", "dims", "k", "resolution") or axis.startswith("param."):
                pairs = zip(records, records[1:])
            else:
                pairs = combinations(records, 2)
            for x, y in pairs:
                if get(x) == get(y):
                    continue
                if axis == "integration":
                    if get(y) == "none":
                        x, y = y, x
                    if get(x) != "none" and x.get("batch_key") != y.get("batch_key"):
                        continue
                yield dict(
                    axis="integration_recipe" if axis == "integration" else axis,
                    left=x["candidate"],
                    right=y["candidate"],
                    before=get(x),
                    after=get(y),
                    delta_F1=y["full_F1"] - x["full_F1"],
                    delta_clusters=y["n_clusters"] - x["n_clusters"],
                    both_near=x["near"] and y["near"],
                )


def _decisions(report, info, lookup):
    for task in report["tasks"]:
        eligible = [
            r
            for r in task["rows"]
            if r["status"] not in ("未通过预设保护条件", "稳定性诊断", "初筛读数", "保留证据不足")
        ]
        winner = eligible[0] if eligible and eligible[0] is task["rows"][0] else None
        if not winner:
            yield dict(
                purpose=task["title"],
                status="暂不推荐",
                candidate=None,
                why=task["note"],
                evidence=task["rows"][0]["evidence"] if task["rows"] else None,
            )
            continue
        alt = eligible[1] if len(eligible) > 1 else None
        ident = winner["candidate"]
        rec = lookup.get(ident)
        base = rec["matched_control"] if rec else info[ident].get("baseline")
        value = winner.get("value")
        if rec:
            delta = rec.get("delta_F1")
        else:
            ref = next((r for r in task["rows"] if r["candidate"] == base), None)
            delta = value - ref["value"] if ref else None
        yield dict(
            purpose=task["title"],
            status=winner["status"],
            candidate=ident,
            params=json.dumps(winner["params"], ensure_ascii=False),
            value=value,
            matched_control=base,
            delta_vs_control=delta,
            alternative=alt["candidate"] if alt else None,
            delta_vs_alternative=value - alt["value"] if alt else None,
            why=task["note"],
            evidence=winner["evidence"],
            alternative_evidence=alt["evidence"] if alt else None,
        )


def _representatives(grid, cfg, task):
    ranked = [r["candidate"] for r in task["rows"] if r["status"] not in ("未通过预设保护条件", "稳定性诊断")]
    counts = Counter()
    result = ranked[:2]
    # Compare even when identity scores are unavailable. In that case the anchor is
    # a reproducible display choice, not a scientific recommendation.
    order = sorted(
        grid,
        key=lambda r: (
            -r["full_F1"] if np.isfinite(r["full_F1"]) else 2,
            float(r["resolution"]),
            r["candidate"],
        ),
    )
    for r in order:
        if counts[r["family"]] < cfg.get("representatives_per_family", 1):
            result.append(r["candidate"])
            counts[r["family"]] += 1
    result.extend(cfg.get("compare_ids", []))
    if len(set(result)) < 2 and len(order) > 1:
        result.extend(r["candidate"] for r in order[:2])
    return list(dict.fromkeys(result))


def reference_support(inp):
    """Count rejections in the full denominator, also for samples with no accepted label."""
    if not inp.cfg.get("label"):
        return []
    md = inp.md
    keys = list(dict.fromkeys(["unit", *inp.cfg["condition"]]))
    frame = md.groupby(keys + ["label"], sort=True, dropna=False).size().rename("cells").reset_index()
    frame["total"] = frame.groupby(keys).cells.transform("sum")
    frame["fraction"] = frame.cells / frame.total
    frame["rejected"] = frame.label == ""
    return frame


def cluster_support(ids, labels, inp, metrics):
    rows = []
    st = metrics[(metrics.metric == "best_cluster_jaccard") & metrics.candidate.isin(ids)]
    lower = {}
    for name in ids:
        seed = str(inp.parts[name][1].get("seed", "original"))
        if not st.empty:
            subset = st[(st.candidate == name) & st.pair.str.startswith(seed + "/", na=False)]
            lower = subset.groupby("label", observed=True).value.min().to_dict()
        frame = pd.DataFrame(dict(cluster=labels(name).astype(str), unit=inp.md.unit, label=inp.md.label))
        for key, block in frame.groupby("cluster", sort=True):
            n = len(block)
            owners = block.unit.value_counts() if inp.cfg.get("unit") else {}
            known = block.label[block.label != ""].value_counts()
            rows.append(
                dict(
                    candidate=name,
                    cluster=key,
                    cells=n,
                    units=len(owners),
                    largest_unit_fraction=owners.iloc[0] / n if len(owners) else np.nan,
                    assigned=int(known.sum()),
                    unassigned=n - int(known.sum()),
                    leading_reference=known.index[0] if len(known) else "",
                    leading_fraction_all=known.iloc[0] / n if len(known) else np.nan,
                    min_seed_jaccard=lower.get(key, np.nan),
                )
            )
    return rows


def effects_table(metrics, info):
    frame = metrics[
        metrics.metric.isin(["effect_original", "effect_predicted", "effect_change", "effect_chance"])
    ]
    if frame.empty:
        return []
    keys = ["candidate", "population", "label", "stratum"]
    df = frame.pivot(index=keys, columns="metric", values="value").reset_index()
    support = frame[frame.metric == "effect_change"][keys + ["test_units", "control_units", "reason"]]
    df = df.merge(support, on=keys, validate="one_to_one")
    for k in ["effect_original", "effect_predicted", "effect_chance"]:
        if k not in df:
            df[k] = np.nan
    df["matched_control"] = df.candidate.map(lambda c: info[c].get("baseline"))
    df["absolute_shift"] = df.effect_change.abs()
    df["gain_vs_chance"] = (df.effect_original - df.effect_chance).abs() - df.absolute_shift
    df["sign_reversed"] = (df.effect_original * df.effect_predicted < 0).where(df.effect_change.notna())
    controls = df[keys + ["absolute_shift"]].rename(
        columns={"candidate": "matched_control", "absolute_shift": "control_shift"}
    )
    df = df.merge(controls, on=["matched_control", *keys[1:]], how="left", validate="many_to_one")
    df["change_vs_control"] = df.absolute_shift - df.control_shift
    return df


def compare(inp, info, grid, metrics, report, out):
    cfg = inp.cfg
    lookup = {r["candidate"]: r for r in grid}

    def save(data, name, label):
        frame = data if isinstance(data, pd.DataFrame) else pd.DataFrame(data)
        if frame.empty:
            return
        frame.to_csv(out / name, sep="\t", index=False, na_rep="NA", float_format="%.12g")
        report["links"].append({"label": label, "path": name})

    save(list(_decisions(report, info, lookup)), "decisions.tsv", "按用途取舍与相对增益")
    save(reference_support(inp), "reference_by_unit.tsv", "逐样本参照及未判定分母")
    save(effects_table(metrics, info), "effect_preservation.tsv.gz", "逐程序处理效应与相对基线偏移")
    if not grid:
        return
    if not set(cfg.get("compare_ids", [])) <= lookup.keys():
        raise ValueError("compare_ids includes unavailable partition IDs")
    changes = pd.DataFrame(matched_changes(grid, info))
    if not changes.empty:
        save(changes, "sensitivity.tsv.gz", "匹配参数的分区差异")
        agg = (
            changes.assign(abs_F1=changes.delta_F1.abs())
            .groupby("axis")
            .agg(
                pairs=("left", "size"),
                estimated=("delta_F1", "count"),
                median_abs_delta_F1=("abs_F1", "median"),
                max_abs_delta_F1=("abs_F1", "max"),
                both_near=("both_near", "sum"),
            )
            .reset_index()
        )
        save(agg, "sensitivity_summary.tsv", "各参数敏感性")
        near = changes.loc[changes.both_near]
        if len(near):
            save(
                near[near.axis.isin(["hvg", "dims", "k", "resolution"])],
                "near_neighbors.tsv.gz",
                "相邻参数均在 F1 容差内",
            )
    reps = _representatives(grid, cfg, report["tasks"][1])
    anchor = reps[0]
    pairs = {}

    def include(left, right, reason):
        if left == right:
            return
        key = (right, left) if (right, left) in pairs else (left, right)
        pairs.setdefault(key, []).append(reason)

    for key in reps[1:]:
        include(anchor, key, "representative")
    for key in reps:
        ctrl = lookup[key]["matched_control"]
        if ctrl:
            include(ctrl, key, "matched_control")
    if not changes.empty:
        # Compare adjacent resolutions at each representative, even if its other
        # resolutions are too far from the top F1 to justify re-seeding.
        adjacent = changes[
            (changes.axis == "resolution") & (changes.left.isin(reps) | changes.right.isin(reps))
        ]
        for row in adjacent.itertuples():
            if lookup[row.left]["space"] == lookup[row.right]["space"]:
                include(row.left, row.right, "adjacent_resolution")
        for axis, sub in changes.groupby("axis"):
            if not sub.delta_F1.notna().any():
                continue
            row = sub.loc[sub.delta_F1.abs().idxmax()]
            if abs(row.delta_F1) > 1e-12:
                include(row.left, row.right, "largest_change:" + axis)

    @lru_cache(maxsize=4)
    def labels(key):
        return inp.labels(inp.parts[key][1]["labels"])

    support_ids = list(dict.fromkeys([*reps, *(v for pair in pairs for v in pair)]))
    save(
        cluster_support(support_ids, labels, inp, metrics),
        "cluster_support.tsv.gz",
        "逐簇独立样本、身份与稳定性",
    )
    if not pairs:
        report["notes"].append("仅有一个成功分区，无法比较成员变化。")
        return
    k = cfg["k"]
    panel_ids = inp.ids[inp.panel]

    @lru_cache(maxsize=4)
    def neighbors(space):
        spec = spaces[space]
        if spec.get("graph_only") or k >= len(panel_ids):
            return None
        return exact_neighbors(inp.coordinates(spec), panel_ids, k)

    spaces = {s["id"]: s for s in inp.spaces}
    unit = inp.md.unit.to_numpy()
    codes, units = pd.factorize(unit)
    ns = np.bincount(codes)
    records, by_unit, matrices = [], [], []
    consistency = np.zeros(len(unit))
    same = np.zeros(len(unit), int)
    n_compared = 0
    # Per-cell rows are streamed; their number grows linearly in representative comparisons.
    with gzip.open(out / "cell_changes.tsv.gz", "wt", compresslevel=3) as stream:
        for i, (left, right) in enumerate(pairs):
            ident = f"P{i + 1}"
            a, b = labels(left), labels(right)
            mat, cell_j, mutual = overlap(a, b)
            mat.insert(0, "pair", ident)
            matrices.append(mat)
            if left == anchor and "representative" in pairs[left, right]:
                consistency += cell_j
                same += mutual
                n_compared += 1
            s, t = lookup[left]["space"], lookup[right]["space"]
            na, nb = neighbors(s), neighbors(t)
            local = np.full(len(inp.panel), np.nan)
            if na is not None and nb is not None:
                for start in range(0, len(na), 512):
                    ix = slice(start, start + 512)
                    shared = (na[ix, :, None] == nb[ix, None, :]).any(2).sum(1)
                    local[ix] = shared / (2 * k - shared)
            per_cell = pd.DataFrame(
                dict(
                    pair=ident,
                    cell_id=inp.ids,
                    left_cluster=a,
                    right_cluster=b,
                    membership_jaccard=cell_j,
                    reciprocal_best=mutual,
                )
            )
            per_cell["knn_jaccard"] = np.nan
            per_cell.loc[inp.panel, "knn_jaccard"] = local
            per_cell.to_csv(stream, header=i == 0, index=False, sep="\t", float_format="%.7g", na_rep="NA")
            row = dict(
                pair=ident,
                left=left,
                right=right,
                reason="|".join(pairs[left, right]),
                left_branch=lookup[left]["branch"],
                right_branch=lookup[right]["branch"],
                left_resolution=lookup[left]["resolution"],
                right_resolution=lookup[right]["resolution"],
                cells=len(a),
                ari=adjusted_rand_score(a, b),
                nmi=normalized_mutual_info_score(a, b),
                mean_membership_jaccard=cell_j.mean(),
                non_reciprocal=int((~mutual).sum()),
                k=k,
                knn_cells=int(np.isfinite(local).sum()),
                mean_knn_jaccard=local.mean(),
                same_space=s == t,
                knn_missing="" if np.isfinite(local).any() else "graph_only or panel size <= k",
            )
            records.append(row)
            for j, owner in enumerate(units):
                take = codes == j
                sub = local[take[inp.panel]]
                by_unit.append(
                    dict(
                        pair=ident,
                        unit=owner,
                        cells=ns[j],
                        non_reciprocal=int((~mutual[take]).sum()),
                        mean_membership_jaccard=cell_j[take].mean(),
                        mean_knn_jaccard=sub.mean() if len(sub) else np.nan,
                    )
                )
    save(records, "strategy_pairs.tsv", "跨策略 ARI、NMI 与近邻重叠")
    save(pd.concat(matrices, ignore_index=True), "cluster_matches.tsv.gz", "簇拆分、合并与对应")
    if cfg.get("unit"):
        save(by_unit, "pair_by_unit.tsv.gz", "逐样本成员变化")
    report["links"].append({"label": "逐细胞对应与近邻变化", "path": "cell_changes.tsv.gz"})
    if n_compared:
        frame = pd.DataFrame(
            dict(
                cell_id=inp.ids,
                unit=unit,
                anchor=anchor,
                anchor_cluster=labels(anchor),
                comparisons=n_compared,
                mean_membership_jaccard=consistency / n_compared,
                reciprocal_fraction=same / n_compared,
            )
        )
        save(frame, "cell_consistency.tsv.gz", "逐细胞跨方案一致性")
    report["pairs"] = [
        {
            k: v
            for k, v in r.items()
            if k in ("left_branch", "right_branch", "left_resolution", "right_resolution", "ari", "nmi", "pair")
        }
        for r in records
        if r["left_branch"] and r["right_branch"]
    ]
    report["notes"].append(
        f"对照锚点 {anchor}，比较 {len(pairs)} 对代表、相邻分辨率或匹配分区。簇号跨图无对应含义。"
        "成员 Jaccard 使用全部细胞，近邻重叠使用固定评价面板。"
    )
