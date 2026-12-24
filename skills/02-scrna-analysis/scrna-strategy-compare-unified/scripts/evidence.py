"""Audit evidence before tie breaking and keep post-selection tests out of ranking."""

from collections import defaultdict
import numpy as np
import pandas as pd


def check_policy(cfg):
    labels = cfg.get("protected_labels", [])
    if (
        not isinstance(labels, list)
        or not all(isinstance(v, str) and v.strip() for v in labels)
        or len(labels) != len(set(labels))
    ):
        raise ValueError("protected_labels must contain unique identity names")
    for key in ("min_protected_recall", "min_cluster_jaccard", "max_effect_shift", "direction_floor"):
        val = cfg.get(key)
        if val is not None and (type(val) not in (float, int) or not np.isfinite(val) or not 0 <= val <= 1):
            raise ValueError(f"{key}: expected a finite threshold in [0,1] or null")
    if cfg.get("min_protected_recall") is not None and not labels:
        raise ValueError("min_protected_recall requires protected_labels")
    if any(cfg.get(k) is not None for k in ("max_effect_shift", "direction_floor")):
        if not cfg.get("contrast") or not cfg.get("states"):
            raise ValueError("effect protection requires both contrast and states")
    n = cfg.get("representatives_per_family", 1)
    if type(n) is not int or n < 1:
        raise ValueError("representatives_per_family must be a positive integer")


def assess(metrics, cfg, info, selected, out):
    """Optional hard limits are user-specified. Missing evidence cannot pass a limit."""
    block = defaultdict(list)
    details = defaultdict(list)
    checks = []

    def check(candidate, domain, item, value, acceptable, cells=None, units=None):
        state = "diagnostic" if acceptable is None else ("pass" if acceptable else "withheld")
        checks.append(
            dict(
                candidate=candidate,
                domain=domain,
                item=item,
                value=value,
                cells=cells,
                units=units,
                status=state,
            )
        )
        if state == "withheld":
            block[candidate].append(f"{domain} {item}")

    eligible = [k for k, v in info.items() if v["kind"] == "space" or k in selected]
    labels = cfg.get("protected_labels", [])
    cutoff = cfg.get("min_protected_recall")
    recall = metrics[(metrics.metric == "recall") & (metrics.scope == "unit_label") & metrics.value.notna()]
    by_label = {}
    if not recall.empty:
        by_label = (
            recall.groupby(["candidate", "label"], observed=True)
            .agg(value=("value", "mean"), units=("unit", "nunique"), cells=("cells", "sum"))
            .to_dict("index")
        )
    stability = metrics[metrics.metric == "best_cluster_jaccard"]
    worst = {}
    if not stability.empty:
        for r in stability.loc[stability.groupby("candidate", observed=True).value.idxmin()].itertuples():
            worst[r.candidate] = (str(r.label), r.value, int(r.cells))
    for candidate in eligible:
        for label in labels:
            r = by_label.get((candidate, label), {})
            units, cells = r.get("units", 0), r.get("cells", 0)
            val = r.get("value", np.nan)
            ok = units >= max(2, cfg["min_units"]) and val >= cutoff if cutoff is not None else None
            check(candidate, "保护身份", label, val, ok, cells, units)
            desc = f"{val:.3f}" if np.isfinite(val) else "未估计"
            details[candidate].append(f"保护身份 {label} 召回 {desc}（{cells} 个细胞，{units} 个单位）")
        if candidate in selected:
            lab, val, n = worst.get(candidate, ("缺少种子重复", np.nan, 0))
            limit = cfg.get("min_cluster_jaccard")
            check(candidate, "最低簇匹配", lab, val, None if limit is None else val >= limit, n)
            if np.isfinite(val):
                details[candidate].append(f"最低簇匹配 Jaccard {val:.3f}（簇 {lab}，{n} 个细胞）")

    # A comparable transfer target must have enough independent animals on each side.
    # Use original/predicted effects, never a change in the integrated assay itself.
    limit, floor = cfg.get("max_effect_shift"), cfg.get("direction_floor")
    by_space = defaultdict(list)
    effects = metrics[metrics.metric.isin(["effect_original", "effect_predicted", "effect_change"])]
    if not effects.empty and "population" in effects:
        for index, group in effects.groupby(["candidate", "population", "label", "stratum"], observed=True):
            space, pop, label, stratum = index
            vals = dict(zip(group.metric, group.value))
            raw, pred, shift = (
                vals.get(k, np.nan) for k in ("effect_original", "effect_predicted", "effect_change")
            )
            estimable = bool(np.isfinite(raw) and np.isfinite(pred))
            name = f"{pop}/{label} {stratum}"
            reverse = bool(estimable and raw * pred < 0)
            fail = (limit is not None and abs(shift) > limit) or (
                floor is not None and abs(raw) >= floor and raw != 0 and raw * pred <= 0
            )
            ok = None if limit is None and floor is None else (estimable and not fail)
            check(space, "处理效应", name, shift, ok)
            by_space[space].append((label, raw, pred, shift, reverse))
    for space, node in info.items():
        if node["kind"] not in ("space", "graph"):
            continue
        values = by_space[space]
        valid = [v for v in values if np.isfinite(v[3])]
        if limit is not None or floor is not None:
            if set(cfg["states"]) - {v[0] for v in valid}:
                check(space, "处理效应", "缺少可估程序或可比空间", np.nan, False)
        if valid:
            details[space].append(
                f"同期效应可估 {len(valid)}/{len(values)} 项，反向 {sum(v[4] for v in valid)} 项，"
                f"最大绝对偏移 {max(abs(v[3]) for v in valid):.4f}"
            )
    for pid in selected:
        space = info[pid]["space"]
        block[pid].extend(v for v in block[space] if v.startswith("处理效应 "))
        details[pid].extend(v for v in details[space] if v.startswith("同期效应"))
    if checks:
        pd.DataFrame(checks).to_csv(out / "evidence_checks.tsv.gz", sep="\t", index=False, na_rep="NA")
    cfg["_blocked"] = block
    cfg["_guard_details"] = details


def annotate(report, cfg, metrics):
    """Decorate decisions only after they are frozen. Confirmation AP cannot change a rank."""
    blind = metrics[(metrics.metric == "confirmation_marker_ap_lift") & metrics.value.notna()]
    results = defaultdict(list)
    if not blind.empty:
        for (candidate, label), part in blind.groupby(["candidate", "label"], observed=True):
            role = "一致性检查" if label in cfg.get("diagnostic_confirmation", []) else "预留复核"
            results[candidate].append(
                f"{role} {label} AP 增量 {part.value.mean():+.3f}（{part.unit.nunique()} 个单位）"
            )
    for task in report["tasks"]:
        if task.get("purpose") == "resolution" and cfg.get("confirmation"):
            task["note"] += " 另列复核基因，未用于候选排序。"
        for row in task["rows"]:
            key = row["candidate"]
            extra = cfg.get("_guard_details", {}).get(key, [])
            if extra:
                row["evidence"] += " · " + " · ".join(extra)
            row["details"].extend(results.get(key, []))
            failed = cfg.get("_blocked", {}).get(key, [])
            if failed:
                row["status"] = "未通过预设保护条件"
                row["details"].insert(0, "需复核或缺少证据 · " + "、".join(failed))
        if task["rows"] and all(r["status"] == "未通过预设保护条件" for r in task["rows"]):
            task["note"] += " 没有通过预设保护条件的候选，暂不推荐。"
