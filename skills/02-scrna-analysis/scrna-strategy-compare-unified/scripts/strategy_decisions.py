"""Task-specific decisions from measured, common-support results."""

import json
import numpy as np
import pandas as pd


def delta(value, baseline):
    return "—" if baseline is None else f"{value - baseline:+.3f}"


def available(data, candidate, metric, scope="summary"):
    if data.index.name == "by_candidate" and candidate not in data.index:
        return None
    data = data.loc[[candidate]] if data.index.name == "by_candidate" else data[data.candidate == candidate]
    z = data[(data.metric == metric) & (data.scope == scope)].value.dropna()
    return float(z.iloc[0]) if len(z) else None


def display(value):
    return "未估计" if value is None or not np.isfinite(value) else f"{value:.3f}"


def common(data, keys, metric, scope, index):
    if not keys:
        return pd.DataFrame()
    if data.index.name == "by_candidate" and len(keys) <= 4:
        data = data.loc[keys]
    subset = data[(data.metric == metric) & (data.scope == scope) & data.candidate.isin(keys)]
    if subset.empty:
        return pd.DataFrame()
    return subset.pivot(index=index, columns="candidate", values="value").reindex(columns=keys).dropna()


def record(key, info):
    cfg = info[key]
    return {"candidate": key, "record": cfg["record"], "params": cfg["params"]}


def paired_f1(data, key, ref):
    pair = common(data, [key, ref], "macro_f1", "delete_unit", ["unit"]) if key != ref else pd.DataFrame()
    if pair.empty:
        return "", False
    change = pair[key] - pair[ref]
    return f"固定预测删一单位的差值范围 {change.min():+.4g} 至 {change.max():+.4g}", bool(
        change.min() < -1e-12 and change.max() > 1e-12
    )


def supporting_rows(data, key):
    a = data.loc[[key]]
    result = []
    fold = a[(a.metric == "recall") & (a.scope == "unit_label") & a.value.notna()]
    if not fold.empty:
        values = (
            fold.groupby(["parent", "label"])
            .agg(value=("value", "mean"), n=("cells", "sum"), units=("unit", "nunique"))
            .sort_values("value")
        )
        for (parent, label), r in values.head(30).iterrows():
            result.append(
                f"{parent} / {label} · 跨样本召回 {r.value:.3f} · {int(r.n)} 个参考阳性细胞，{int(r.units)} 个单位"
            )
    for metric, title in [("fragmentation", "标签碎片化"), ("neighborhood_confusion", "邻域同簇异标签比例")]:
        for r in a[(a.metric == metric) & a.value.notna()].nlargest(3, "value").itertuples():
            result.append(f"{title} · {r.label} {r.value:.3f}（{int(r.cells)} 个细胞）")
    worst = a[a.metric == "best_cluster_jaccard"].nsmallest(1, "value")
    for r in worst.itertuples():
        result.append(
            f"最低簇匹配 Jaccard · 簇 {r.label} → {r.matched} · {r.value:.3f}（种子 {r.pair}，{int(r.cells)} 个细胞）"
        )
    # Raw AP is interpreted together with the local positive prevalence.
    ap = a[a.metric.isin(["marker_ap", "marker_prevalence"]) & a.value.notna()]
    if not ap.empty:
        both = ap.pivot(index=["label", "unit"], columns="metric", values="value")
        if "marker_ap" in both:
            for lab, r in both.dropna().groupby("label").mean().iterrows():
                result.append(
                    f"{lab} · 留出 marker AP {r.marker_ap:.3f} · 成员阳性率 {r.marker_prevalence:.3f}"
                )
    return result


def choose_identity(data, info, cfg, selected, partition=False):
    title = "聚类分辨率" if partition else "身份图谱"
    role = "partition" if partition else "space"
    pool = [i for i, v in info.items() if v["kind"] == role and (not partition or i in selected)]
    eligible = [i for i in pool if available(data, i, "macro_f1") is not None]
    task = {"title": title, "purpose": "resolution" if partition else "identity", "note": "", "rows": []}
    if not eligible:
        task["note"] = "缺少可比较的留出独立样本身份结果或该用途未进入深评。"
        if partition:
            for key in pool:
                ari = available(data, key, "min_seed_ari")
                if ari is not None:
                    task["rows"].append(
                        dict(
                            record(key, info),
                            status="稳定性诊断",
                            value=ari,
                            comparator=None,
                            evidence=f"最低种子 ARI {ari:.3f}，身份分辨能力未定。",
                            details=supporting_rows(data, key),
                        )
                    )
        return task
    f = {i: available(data, i, "macro_f1") for i in eligible}
    baseline = cfg.get("baseline")
    st = {i: available(data, i, "min_seed_ari") for i in eligible}
    best = max(f, key=f.get)
    near = [i for i in eligible if f[best] - f[i] <= cfg["f1_tolerance"] + 1e-12]
    close = [i for i in near if not cfg.get("_blocked", {}).get(i)] or near
    mk = (
        common(data, close, "marker_ap_lift", "unit_label", ["parent", "label", "unit"])
        if partition
        else pd.DataFrame()
    )
    if not mk.empty:
        mk = mk[~mk.index.get_level_values("label").isin(cfg.get("diagnostic_markers", []))]
        if not mk.empty:
            mk = mk[mk.groupby(level=["parent", "label"])[close[0]].transform("size") >= cfg["min_units"]]
    lifts = mk.groupby(["parent", "label"]).mean().groupby("parent").mean().mean() if not mk.empty else {}
    seed_comparable = all(st[i] is not None for i in close)

    def sort_key(i):
        if not partition:
            return (-f[i], i != baseline, i)
        return (
            -(st[i] if seed_comparable else 0),
            -lifts.get(i, -1),
            float(info[i]["params"]["resolution"]),
            -f[i],
            i,
        )

    order = sorted(close, key=sort_key) + sorted(
        (i for i in eligible if i not in close), key=lambda i: (-f[i], i)
    )
    first = order[0]
    task["note"] = (
        f"共比较 {len(eligible)}/{len(pool)} 项。身份 F1 与最高值相差 ≤{cfg['f1_tolerance']:g} 时，"
        + (
            "优先考虑换种子稳定性，再看共同可估的留出 marker AP 增量及较粗分辨率。"
            if partition
            else "展示近似方案及相对基线的分层得失。"
        )
    )
    if partition and not len(lifts):
        task["note"] += " 没有通过独立性和共同覆盖检查的 marker AP 增量，未据此优选。"
    elif partition:
        task["note"] += (
            f" 近优方案共同的 marker 证据覆盖 {mk.index.get_level_values('label').nunique()} 个身份、{len(mk)} 条身份与独立单位组合。"
        )
    if cfg.get("reference_kind") == "internal":
        task["note"] += " 参照来自项目内部，建议只反映内部标签一致性。"
    if partition and not seed_comparable:
        task["note"] += " 近似方案的换种子覆盖不齐，稳定性无法作为共同优选依据。"
    if len(eligible) == 1:
        task["note"] += " 仅一项有证据，无法进行方案间比较。"
    for j, i in enumerate(order):
        row = record(i, info)
        if partition:
            neighbors = sorted(
                (
                    k
                    for k in eligible
                    if info[k]["space"] == info[i]["space"]
                    and info[k]["params"].get("k") == info[i]["params"].get("k")
                    and k != i
                ),
                key=lambda k: float(info[k]["params"]["resolution"]),
            )
            lower = [
                k
                for k in neighbors
                if float(info[k]["params"]["resolution"]) < float(info[i]["params"]["resolution"])
            ]
            control = info[i].get("control")
            ref = (
                control
                if control and control in f and control != i
                else (lower[-1] if lower else (neighbors[0] if neighbors else None))
            )
        else:
            ref = info[i].get("baseline", baseline)
            if ref not in f:
                ref = None
        ptext, uncertain = paired_f1(data, i, ref) if ref else ("", False)
        role_name = "首选" if j == 0 else ("备选" if j == 1 else "其他候选")
        if len(eligible) == 1:
            role_name = "唯一可评价项"
        tie = False
        if j and i in close:
            _, swapped = paired_f1(data, i, first)
            if partition:
                seed_pair = common(data, [first, i], "seed_f1", "seed", ["seed"])
                if not seed_pair.empty:
                    gaps = seed_pair[first] - seed_pair[i]
                    if gaps.min() < 0 < gaps.max():
                        ptext += "；不同种子的身份 F1 次序发生变化"
                tie = (swapped or abs(f[i] - f[first]) < 1e-12) and (not seed_comparable or st[i] == st[first])
            else:
                tie = swapped or abs(f[i] - f[first]) < 1e-12
        if tie:
            role_name = "并列参考"
        parts = [f"macro-F1 {f[i]:.3f}", f"相对 {ref} 的差值 {delta(f[i], f[ref])}" if ref else "无同口径基线"]
        if partition:
            parts.extend([f"最低种子 ARI {display(st[i])}", f"共同 marker AP 增量 {display(lifts.get(i))}"])
        else:
            parts.extend(
                [
                    f"ASW {display(available(data, i, 'label_asw'))}",
                    f"条件内跨样本混合偏差 {display(available(data, i, 'mixing_gap'))}",
                ]
            )
            if ref and ref != i:
                cls = common(data, [i, ref], "macro_f1", "class", ["parent"])
                if not cls.empty:
                    change = cls[i] - cls[ref]
                    parts.append("各大类 F1 差值 " + "、".join(f"{k} {v:+.3f}" for k, v in change.items()))
        if ptext:
            parts.append(ptext)
        if uncertain and ref != i:
            parts.append("删样本后差值跨零")
        sub = data.loc[[i]]
        summary = sub[(sub.metric == "macro_f1") & (sub.scope == "summary")].iloc[0]
        parts.append(f"{int(summary.cells)} 个有参照细胞，{int(summary.units)} 个独立单位")
        row.update(
            status=role_name,
            evidence=" · ".join(parts),
            value=f[i],
            comparator=ref,
            details=supporting_rows(data, i),
        )
        task["rows"].append(row)
    if any(row["status"] == "并列参考" for row in task["rows"]):
        task["rows"][0]["status"] = "并列首选"
    return task


def choose_state(data, info, cfg):
    task = {"title": "类型内连续状态", "purpose": "state", "note": "", "rows": []}
    keys = [
        k
        for k, v in info.items()
        if v["kind"] == "space"
        and k in cfg["_state_spaces"]
        and available(data, k, "state_rho", "module") is not None
    ]
    paired = (
        common(data, keys, "state_rho", "unit_module", ["population", "label", "unit"])
        if keys
        else pd.DataFrame()
    )
    if not paired.empty:
        supported = paired.groupby(["population", "label"]).size()
        paired = paired[paired.index.droplevel("unit").isin(supported.index[supported >= cfg["min_units"]])]
    if paired.empty:
        task["note"] = "缺少固定程序、深评空间或达到最低独立单位数的共同程序。"
        return task
    rho = paired.groupby(["population", "label"]).mean().mean()
    if rho.max() <= 0 or set(paired.index.get_level_values("population")) == {"未声明类型"}:
        task["note"] = (
            "共同样本上没有可支持类型内状态推荐的正向预测，或输入尚未声明固定细胞类型。详见逐单位读数。"
        )
        return task
    effects = common(data, keys, "effect_change", "contrast", ["population", "label", "stratum"])
    if not effects.empty:
        effects = effects[effects.index.droplevel("stratum").isin(paired.index.droplevel("unit").unique())]
    # Compare drift within each program before averaging ranks across program scales.
    drift = effects.abs().groupby(["population", "label"]).mean() if not effects.empty else pd.DataFrame()
    dranks = drift.rank(axis=1, method="average").mean() if not drift.empty else {}
    best = rho.idxmax()
    near = [k for k in keys if rho[k] > 0 and rho[best] - rho[k] <= cfg["rho_tolerance"] + 1e-12]
    near = [k for k in near if not cfg.get("_blocked", {}).get(k)] or near
    ranked = sorted(near, key=lambda i: (dranks.get(i, 0), -rho[i], i)) + sorted(
        set(keys) - set(near), key=lambda i: (-rho[i], i)
    )
    first = ranked[0]
    base = cfg.get("baseline")
    task["note"] = (
        f"对 {paired.index.get_level_values('label').nunique()} 个共同程序按独立样本求相关，再对程序等权。与最高相关相差 ≤{cfg['rho_tolerance']:g} 时，按各程序的同期效应绝对偏移名次优选。"
    )
    if effects.empty:
        task["note"] += " 缺少共同可估的条件对比，本次依据连续程序相关。"
    else:
        task["note"] += " 这里只对连续状态作相对排序，判断处理方向请单独查看同期效应保留。"
    if len(keys) == 1:
        task["note"] += " 仅一项有证据。"
    for j, k in enumerate(ranked):
        details = [
            f"{pop} / {name} · 跨样本 ρ {v:.3f}"
            for (pop, name), v in paired[k].groupby(["population", "label"]).mean().items()
        ]
        source = data[
            (data.candidate == k)
            & data.metric.isin(["effect_original", "effect_predicted", "effect_change"])
            & data.value.notna()
        ]
        if not source.empty:
            for (pop, name, stratum), r in (
                source.pivot(index=["population", "label", "stratum"], columns="metric", values="value")
                .dropna()
                .iterrows()
            ):
                group = ", ".join(f"{f}={v}" for f, v in json.loads(stratum).items()) or "全组"
                details.append(
                    f"{pop} / {name} · {group} · RNA {r.effect_original:+.4f} → 邻域 {r.effect_predicted:+.4f} · 偏移 {r.effect_change:+.4f}"
                )
        base = info[k].get("baseline", cfg.get("baseline"))
        facts = [
            f"平均跨样本 ρ {rho[k]:.3f}",
            f"相对 {base} 的差值 {delta(rho[k], rho[base])}" if base in rho else "无同口径基线",
        ]
        if not drift.empty:
            facts.append(
                "各程序效应平均绝对偏移 " + "、".join(f"{p}/{m} {v:.4f}" for (p, m), v in drift[k].items())
            )
        part = data.loc[[k]].query("metric == 'within_unit_jaccard'").value.dropna()
        if len(part):
            facts.append(f"单位内近邻 Jaccard {part.mean():.3f}")
        status = "首选" if j == 0 else ("备选" if j == 1 else "其他候选")
        if len(keys) == 1:
            status = "唯一可评价项"
        units = paired.index.get_level_values("unit").unique()
        comp = first if j else base
        if comp in keys and comp != k and len(units) > 1:
            changed = [
                (q[k] - q[comp]).groupby(["population", "label"]).mean().mean()
                for u in units
                if len(q := paired[paired.index.get_level_values("unit") != u])
            ]
            if changed:
                facts.append(f"相对 {comp} 的删样本 ρ 差值 {min(changed):+.3f} 至 {max(changed):+.3f}")
                if j and k in near and min(changed) <= 0 <= max(changed) and dranks.get(k) == dranks.get(first):
                    status = "并列参考"
        facts.append(f"{len(units)} 个独立单位")
        task["rows"].append(
            dict(
                record(k, info),
                status=status,
                evidence=" · ".join(facts),
                value=float(rho[k]),
                comparator=base,
                details=details,
            )
        )
    if any(row["status"] == "并列参考" for row in task["rows"]):
        task["rows"][0]["status"] = "并列首选"
    return task


def summarize(metrics, info, selected, cfg, panel, total):
    metrics = metrics.set_index(
        pd.Index(metrics.candidate.astype(str), name="by_candidate"), drop=False
    ).sort_index()
    tasks = [
        choose_identity(metrics, info, cfg, selected),
        choose_identity(metrics, info, cfg, selected, True),
        choose_state(metrics, info, cfg),
    ]
    if cfg.get("contrast") and cfg.get("states") and cfg["_state_spaces"]:
        tasks.append(choose_effect(metrics, info, cfg))
    ref = {"external": "外部转移标签", "independent": "独立参照", "internal": "内部一致性参照"}.get(
        cfg.get("reference_kind"), "无身份参照"
    )
    coverage = (
        f"{total:,} 个固定细胞 · 共同面板 {len(panel):,} 个 · {panel.unit[panel.unit != ''].nunique()} 个独立单位 · "
        f"{ref}，面板中 {int(panel.label.ne('').sum()):,} 个有细分标签 · {sum(v['kind'] == 'space' for v in info.values())} 个可用空间，"
        f"{len(selected)}/{sum(v['kind'] == 'partition' for v in info.values())} 个分区深评"
    )
    return {"coverage": coverage, "tasks": tasks, "notes": cfg.get("notes", [])}


def choose_effect(data, info, cfg):
    """Assess directional retention separately from positive within-unit rank correlation."""
    task = {"purpose": "effect", "title": "同期处理效应保留", "rows": []}
    keys = [key for key in info if key in cfg["_state_spaces"]]
    indices = ["population", "label", "stratum"]
    original = common(data, keys, "effect_original", "contrast", indices)
    predicted = common(data, keys, "effect_predicted", "contrast", indices)
    chance = common(data, keys, "effect_chance", "contrast", indices)
    note = (
        "随机预期按各留出单位实际可选的其他细胞计算，留出本身可能使预期差值反向。"
        "这里只检查固定 RNA 的方向和偏移，正式处理推断应回到独立单位原始观测。"
    )
    if original.empty or predicted.empty or chance.empty:
        task["note"] = "缺少各候选共同可估的分层处理对比。" + note
        return task
    use = original.index.intersection(predicted.index).intersection(chance.index)
    use = use[use.get_level_values("population") != "未声明类型"]
    if len(use) == 0:
        task["note"] = "没有声明可比类型或程序。" + note
        return task
    raw = original.loc[use, keys[0]]
    null = chance.loc[use, keys[0]]
    if not (
        np.allclose(original.loc[use].to_numpy(), raw.to_numpy()[:, None], rtol=0, atol=1e-10)
        and np.allclose(chance.loc[use].to_numpy(), null.to_numpy()[:, None], rtol=0, atol=1e-10)
    ):
        raise ValueError("RNA or leave-unit-out null differs between candidates")
    floor = cfg.get("direction_floor") or 0.0
    keep = (raw.abs() >= floor) & (raw.abs() > 1e-12)
    use = use[keep]
    if not len(use):
        task["note"] = "没有达到预设幅度的非零 RNA 效应。" + note
        return task
    raw, null = raw[keep], null[keep]

    def average(v):
        return float(v.groupby(level=["population", "label"]).mean().mean())

    baseline_error = average((raw - null).abs())
    held = []
    for key in keys:
        pred = predicted.loc[use, key]
        ok = int((raw * pred > 0).sum())
        error = average((raw - pred).abs())
        gain = baseline_error - error
        valid = ok == len(use) and gain > 1e-12 and not cfg.get("_blocked", {}).get(key)
        row = dict(
            record(key, info),
            status="保留证据不足",
            value=gain,
            comparator=info[key].get("baseline"),
            evidence=f"同向 {ok}/{len(use)} · 平均绝对偏移 {error:.4g} · 相对随机预期的误差改善 {gain:+.4g}",
            details=[
                f"{pop} / {module} · {stratum} · RNA {a:+.4g} · 邻域 {b:+.4g} · 随机预期 {c:+.4g}"
                for (pop, module, stratum), a, b, c in zip(use, raw, pred, null)
            ],
        )
        held.append((not valid, -gain, key, row))
    for i, (rejected, _, __, row) in enumerate(sorted(held)):
        if not rejected:
            row["status"] = (
                "唯一可评价项" if len(keys) == 1 else "首选" if i == 0 else "备选" if i == 1 else "其他候选"
            )
        task["rows"].append(row)
    task["note"] = (
        f"共同对比中 |RNA 差值| ≥ {floor:g} 的非零项需全部同向，且平均绝对偏移优于随机预期。"
        "同一程序在各层取均值后对类型与程序等权。" + note
    )
    if all(item[0] for item in held):
        task["note"] = "暂无满足方向与偏移要求的方案，不推荐用邻域重构判断处理效应。" + task["note"]
    return task
