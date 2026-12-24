"""Resolve ordered positive signatures and freeze RNA measurements before any comparisons."""

from __future__ import annotations

import colorsys
import json

import anndata as ad
import numpy as np
import pandas as pd
from matplotlib import colormaps
from matplotlib.colors import to_hex

import plot_cell_context as ctx
from inputs import read_json, require, save_json, strings
from lung_panels import LungPanels


def definitions(cfg):
    opt, types = cfg["panels"], cfg["input"]["celltypes"]
    preset = {}
    if opt["preset"] is not None:
        selector = LungPanels(cfg["input"]["species"])
        preset = selector.select_panels(types)
        require(
            opt["preset"] in (selector.organism + "_lung", preset["preset"]),
            "preset does not match selected cell types",
        )
        types = preset["celltypes"]
    genes = opt["genes"] if opt["genes"] is not None else preset.get("genes", [])
    strings(genes, "Gene panel", empty=True)
    default_modules = {k: v["genes"] for k, v in preset.get("modules", {}).items()}
    require(opt["modules_file"] is None or opt["modules"] is None, "choose modules_file or modules")
    modules = read_json(opt["modules_file"]) if opt["modules_file"] else opt["modules"]
    require(opt["modules_mode"] in ("replace", "merge"), "modules_mode must be replace or merge")
    if modules is None:
        modules = default_modules
    elif opt["modules_mode"] == "merge":
        modules = {**default_modules, **modules}
    require(isinstance(modules, dict), "panels.modules must be a gene set dictionary")
    require(not set(cfg["evaluation"]["states"]) - set(modules), "evaluation.states must name defined modules")
    classes = opt["cellclass_identity"]
    if classes is None:
        classes = preset.get("cellclass_identity", {}).get("panels", {})
    for entries in (classes, modules):
        require(isinstance(entries, dict), "expected {name: [positive marker genes]} for modules/identities")
        strings(list(entries), "signature IDs", empty=True)
        for key, members in entries.items():
            strings(members, key)
            require(
                not any(g.endswith(("+", "-")) for g in members), "only positive untagged symbols supported"
            )
    require(set(opt["by_celltype"]) <= set(types), "by_celltype must use the declared canonical cell types")
    by_type, identities = {}, {}
    for t in types:
        entry = preset.get("by_celltype", {}).get(t, {})
        overrides = opt["by_celltype"].get(t, {})
        require(
            set(overrides) <= {"genes", "modules", "identity_module"}, f"unknown by_celltype fields for {t}"
        )
        by_type[t] = {}
        for key, pool in [("genes", genes), ("modules", modules)]:
            requested = overrides.get(key, [v for v in entry.get(key, []) if v in pool])
            strings(requested, f"{t}.{key}", empty=True)
            require(set(requested) <= set(pool), f"{t}.{key} contains undefined signals")
            by_type[t][key] = requested
        identifier = overrides.get("identity_module", entry.get("identity_module"))
        if "identity_module" in overrides and identifier is not None:
            require(identifier in modules, f"{t}: unknown identity module {identifier}")
        if len(types) > 1 and identifier in modules:
            identities[t] = identifier
    return {
        "celltypes": types,
        "genes": genes,
        "modules": modules,
        "cellclass_identity": classes,
        "by_celltype": by_type,
        "identity_modules": identities,
        "source": opt["source"],
        "preset": preset,
    }


def freeze(a, cfg, defs, out):
    """Positive pyUCell signatures use exact intersection, no graph smoothing, full gene ranks."""
    available = set(a.var_names)
    max_rank = cfg["panels"]["max_rank"]
    data, fields, coverage, signatures = {}, {}, [], {}
    unit = f"RNA log1p / {cfg['normalization']['target_sum']:g}"
    for kind, items in [
        ("gene", {g: [g] for g in defs["genes"]}),
        ("module", defs["modules"]),
        ("cellclass_identity", defs["cellclass_identity"]),
    ]:
        fields[kind] = {}
        for name, members in items.items():
            hit = [g for g in members if g in available]
            missing = [g for g in members if g not in available]
            field = {"id": name, "column": f"{kind}:{name}"}
            if kind == "module":
                template = defs["preset"].get("modules", {}).get(name)
                if template and template["genes"] == members:
                    field["label"] = template["label"]
            if kind == "gene":
                if hit:
                    field["unit"] = unit
                else:
                    field["reason"] = f"{name} 不在输入基因中。"
            elif len(hit) < 2:
                field["reason"] = f"{name} 仅匹配 {len(hit)}/{len(members)} 个基因，UCell 至少需要 2 个。"
            elif len(hit) > max_rank:
                field["reason"] = f"{name} 匹配数超过 max_rank，未计算。"
            else:
                canonical = tuple(sorted(hit))
                column = signatures.setdefault(canonical, field["column"])
                field.update(unit="RNA pyUCell", limits=[0.0, 1.0], column=column)
            coverage.append(
                {
                    "signal_type": kind,
                    "signal": name,
                    "requested": len(members),
                    "matched": len(hit),
                    "fraction": len(hit) / len(members),
                    "members": json.dumps(hit, ensure_ascii=False),
                    "missing": json.dumps(missing, ensure_ascii=False),
                    "reason": field.get("reason", ""),
                    "column": field["column"] if "reason" not in field else "",
                }
            )
            fields[kind][name] = field
    present = [g for g, spec in fields["gene"].items() if "reason" not in spec]
    if present:
        by_gene = a.X[:, a.var_names.get_indexer(present)].tocsc()
        for j, gene in enumerate(present):
            field = fields["gene"][gene]
            arr = by_gene[:, j].toarray().ravel()
            field["limits"] = ctx.scale_limits(arr, [0.01, 0.99])
            data[field["column"]] = arr
    if signatures:
        import pyucell

        obj = ad.AnnData(a.X, obs=pd.DataFrame(index=a.obs_names), var=pd.DataFrame(index=a.var_names))
        pyucell.compute_ucell_scores(
            obj,
            signatures={column: list(members) for members, column in signatures.items()},
            max_rank=max_rank,
            ties_method="average",
            missing_genes="skip",
            suffix="",
            n_jobs=1,
            chunk_size=500,
            device="cpu",
        )
        require(obj.obs_names.equals(a.obs_names), "pyUCell cell order changed")
        for col in signatures.values():
            values = obj.obs[col].to_numpy()
            require(
                np.isfinite(values).all() and (values >= 0).all() and (values <= 1).all(),
                f"invalid pyUCell values for {col}",
            )
            data[col] = values
    values = pd.DataFrame(data, index=a.obs_names)
    for row in coverage:
        col = row["column"]
        row["all_zero"] = bool(not values[col].any()) if col else None
    fields["celltype_identity"] = {}
    for t, key in defs["identity_modules"].items():
        fields["celltype_identity"][t] = dict(
            fields["module"][key], id=t, label=t + " · " + fields["module"][key].get("label", key)
        )
    save_json(out / "panels.json", defs)
    save_json(out / "signal_fields.json", fields)
    values.to_csv(out / "signals.tsv.gz", sep="\t", index_label="cell_id", float_format="%.17g")
    pd.DataFrame(
        coverage,
        columns=[
            "signal_type",
            "signal",
            "requested",
            "matched",
            "fraction",
            "members",
            "missing",
            "reason",
            "column",
            "all_zero",
        ],
    ).to_csv(out / "coverage.tsv", sep="\t", index=False)
    return values, fields


def plot_groups(defs, fields, cfg):
    groups, gaps = {}, {}
    types = defs["celltypes"]
    for kind, key in [("gene", "genes"), ("module", "modules")]:
        items = fields[kind]
        pages = groups[kind] = []
        gaps[kind] = []
        if not items and (
            cfg["panels"][key] is not None or (kind == "module" and cfg["panels"]["modules_file"])
        ):
            continue
        assigned = {item for t in types for item in defs["by_celltype"][t][key]}
        common = [spec for name, spec in items.items() if name not in assigned]
        if common:
            pages.append({"fields": common})
        for t in types:
            requested = defs["by_celltype"][t][key]
            if requested:
                pages.append({"celltypes": [t], "fields": [items[name] for name in requested]})
            elif len(types) > 1:
                gaps[kind].append({"celltypes": [t], "reason": f"{t} 未提供专属 {key} 面板。"})
        if not items and not gaps[kind]:
            gaps[kind].append({"reason": f"未提供预设 {key}，当前对象无可核实的面板定义。"})
    groups["cellclass_identity"] = [{"fields": list(fields["cellclass_identity"].values())}]
    if not fields["cellclass_identity"]:
        gaps["cellclass_identity"] = [{"reason": "当前对象未提供适用的大类连续身份面板。"}]
    if len(types) > 1:
        identity = fields["celltype_identity"]
        groups["celltype_identity"] = []
        keys = [t for t in types if t in identity]
        for start in range(0, len(keys), 6):
            part = keys[start : start + 6]
            groups["celltype_identity"].append({"celltypes": part, "fields": [identity[t] for t in part]})
        gaps["celltype_identity"] = [
            {"celltypes": [t], "reason": f"{t} 缺少连续身份评分定义。"} for t in types if t not in identity
        ]
    return groups, gaps


def palette(levels):
    colors = colormaps["tab20" if len(levels) > 10 else "tab10"].colors
    if len(levels) > 20:
        colors = [
            colorsys.hsv_to_rgb(i * 0.61803399 % 1, 0.60 + 0.18 * (i % 2), 0.72 + 0.18 * (i % 3 == 0))
            for i in range(len(levels))
        ]
    return {str(k): to_hex(c) for k, c in zip(levels, colors)}


def context(a, cfg, notes):
    opt, inp = cfg["context"], cfg["input"]
    counts = a.layers["counts"]
    total = counts.sum(axis=1, dtype=np.float64).A1
    data = pd.DataFrame(index=a.obs_names)
    tech, metadata = [], []
    units = {
        "nCount": ("nCount", "UMIs"),
        "nFeature": ("nFeature", "detected genes"),
        "mitochondrial_percent": ("Mitochondrial", "% of RNA counts"),
        "ribosomal_percent": ("Ribosomal", "% of RNA counts"),
        "soupx_removed_percent": ("SoupX removed", "% of input UMIs"),
        "scrublet": ("Scrublet score", "raw score (0–1)"),
    }
    for role in strings(opt["technical_roles"], "technical_roles", empty=True):
        require(role in units, f"unknown technical role {role}")
        label, unit = units[role]
        if role == "nCount":
            arr = total
        elif role == "nFeature":
            arr = counts.getnnz(axis=1)
        elif role in ("mitochondrial_percent", "ribosomal_percent"):
            mask = a.var[role.removesuffix("_percent")].to_numpy()
            if not mask.any():
                notes.append(f"{role} 缺少匹配基因，未绘制。")
                continue
            arr = counts[:, mask].sum(axis=1, dtype=np.float64).A1 * 100 / total
        else:
            if not opt[role]:
                notes.append(f"未指定已核实的逐细胞 {role} 字段，保留原筛选。")
                continue
            series = a.obs[opt[role]]
            upper = 1 if role == "scrublet" else 100
            require(
                not pd.api.types.is_bool_dtype(series) and series.astype(float).between(0, upper).all(),
                f"invalid {role} data or units",
            )
            arr = series.to_numpy(dtype=float)
        data[role] = arr
        tech.append(
            {"column": role, "label": label, "unit": unit, "limits": ctx.scale_limits(arr, [0.01, 0.99])}
        )
    keys = opt["metadata"] or [*inp["condition_keys"], inp["batch_key"], inp["unit_key"]]
    for key in dict.fromkeys(k for k in keys if k):
        column = "obs:" + key
        data[column] = a.obs[key].astype(str)
        pal = opt["palettes"].get(key) or palette(data[column].unique())
        require(set(data[column]) <= set(pal), f"incomplete metadata palette for {key}")
        metadata.append({"column": column, "label": key, "palette": pal})
    return data, {"seed": cfg["seed"], "technical": tech, "metadata": metadata}
