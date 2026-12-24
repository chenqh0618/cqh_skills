"""Bridge a verified fit to comparable evaluation tables, RNA panels and the offline viewer."""

from __future__ import annotations

import os
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

import evaluate_strategies
import plot_cell_context
import plot_signal_panels
from build_viewer import build
from plot_cell_context import metadata_page, save_pair, screen_positions
from prepare_gene_expression import export
from scanpy_fit import read_frame
from scanpy_input import MOUSE_TISSUES, read_json, require, save_json
from scanpy_panels import context, freeze, palette, plot_groups
from scanpy_ranking import rank


def relative(path, root):
    return Path(os.path.relpath(path, root)).as_posix()


def reference_mapping(cfg, base, out, notes):
    inp, opt = cfg["input"], cfg["reference_policy"]
    if opt["mode"] == "off" or cfg["evaluation"]["label"]:
        return None
    if inp["species"] != "Mus musculus" or inp["tissue"] not in MOUSE_TISSUES:
        return None
    if not inp["unit_key"]:
        notes.append("缺少独立单位字段，未接入小鼠肺参考评价。")
        return None
    from reference_bridge import map_query, reference

    try:
        pack = reference(opt["reference"], opt["version"])
        folder = out / "mapping"
        map_query(base / "rna.h5ad", "layer:counts", pack, folder, opt["scope"])
        return {
            "mapping": "mapping",
            "scope": opt["scope"],
            "species": inp["species"],
            "tissue": inp["tissue"],
            "version": opt["version"],
            "reference": str(pack),
        }
    except (OSError, ValueError, ImportError, KeyError) as exc:
        (out / "reference_failure.log").write_text(traceback.format_exc())
        notes.append(f"小鼠肺参考映射未完成，保留其余评价。{type(exc).__name__}: {exc}")
        return None


def evaluation_input(a, cfg, fit, base, out, values, fields, defs, ref, notes):
    ev, inp = dict(cfg["evaluation"]), cfg["input"]
    ev.update(
        seed=cfg["seed"], unit=inp["unit_key"], condition=inp["condition_keys"], cells="evaluation_cells.tsv.gz"
    )
    cells = a.obs.copy()
    states = []
    for name in ev["states"]:
        require(name in fields["module"], f"unknown state module {name}")
        field = fields["module"][name]
        if "reason" in field:
            notes.append(field["reason"])
            continue
        key = "program:" + name
        cells[key] = values[field["column"]]
        states.append(key)
    ev["states"] = states
    if not states:
        notes.append("未指定可评分的类型内程序，常规状态评价不提供优选。")
    if len(defs["celltypes"]) == 1 and not ev["state_type_column"] and not ev["state_population"]:
        ev["state_population"] = defs["celltypes"][0]
    if ref:
        ev["mouse_lung_reference"] = ref
    hvgs = {
        n: set(pd.read_csv(base / f"hvg_{n}.tsv", sep="\t", dtype=str, keep_default_na=False)["gene"])
        for n in {s["params"]["hvg"] for s in fit["spaces"].values()}
    }
    panel_genes = set(defs["genes"]).union(*defs["modules"].values(), *defs["cellclass_identity"].values())
    measured = set(a.var_names)
    signal_members = {
        "gene": {g: [g] for g in defs["genes"]},
        "module": defs["modules"],
        "cellclass_identity": defs["cellclass_identity"],
    }
    overlap = []
    for kind, entries in signal_members.items():
        for name, members in entries.items():
            genes = measured.intersection(members)
            for n, selected in hvgs.items():
                hits = sorted(genes & selected)
                overlap.append(
                    {
                        "signal_type": kind,
                        "signal": name,
                        "state": kind == "module" and name in cfg["evaluation"]["states"],
                        "hvg": n,
                        "matched": len(genes),
                        "n_overlap": len(hits),
                        "genes": ",".join(hits),
                    }
                )
    if overlap:
        pd.DataFrame(overlap).to_csv(out / "signal_hvg_overlap.tsv", sep="\t", index=False)
        if any(row["n_overlap"] for row in overlap):
            notes.append("面板与建模基因有重叠，信号集中度和程序保留度属于本批数据的一致性证据。")
    markers, audit = {}, []
    for name, gene in ev["markers"].items():
        require(gene in a.var_names, f"unknown evaluation marker {gene}")
        key = "heldout:" + name
        cells[key] = a.X[:, a.var_names.get_loc(gene)].toarray().ravel()
        markers[name] = key
        audit.append((name, gene))
    if ref and not markers:
        mapping = pd.read_csv(out / "mapping/marker_coverage.tsv", sep="\t", keep_default_na=False)
        for row in mapping.itertuples():
            audit.extend((row.label, symbol) for symbol in row.detected_features.split(",") if symbol)
    ev["markers"] = markers
    evidence = [
        {
            "label": lab,
            "gene": gene,
            "panel_overlap": gene in panel_genes,
            "hvg_overlap": ",".join(str(n) for n in sorted(hvgs) if gene in hvgs[n]),
        }
        for lab, gene in audit
    ]
    if evidence:
        pd.DataFrame(evidence).to_csv(out / "marker_overlap.tsv", sep="\t", index=False)
        overlap = {r["label"] for r in evidence if r["panel_overlap"] or r["hvg_overlap"]}
        if overlap:
            ev["diagnostic_markers"] = sorted(overlap)
            notes.append(
                "部分参照 marker 与 HVG 或展示面板重叠，对应 AP 仅作一致性诊断，不参与优选。详见 marker_overlap.tsv。"
            )
    cells.to_csv(out / ev["cells"], sep="\t", index_label="cell_id", float_format="%.17g")
    ev["spaces"] = []
    baselines = {}
    for space in fit["spaces"].values():
        p = space["params"]
        if p["integration"] == "none":
            baselines.setdefault((p["hvg"], p["dims"], p["normalization"]), space["id"])
    for name, spec in fit["spaces"].items():
        recs = [r for r in fit["records"] if r["space"] == name and r["status"] == "completed"]
        p = spec["params"]
        match = baselines.get((p["hvg"], p["dims"], p["normalization"]))
        sp = {
            "id": name,
            "params": p,
            "record": recs[0]["id"],
            "family": p["strategy"],
            "baseline": match,
            "graph_only": spec["graph_only"],
            "partitions": [],
        }
        if not spec["graph_only"]:
            sp.update(
                coordinates=relative(base / spec["coordinates"], out),
                dimensions=spec["dimensions"],
                coordinate_ids=relative(base / "cells.tsv.gz", out),
            )
        for rec in recs:
            for part in rec["partitions"]:
                label = {"path": relative(base / rec["labels"], out), "column": part["column"]}
                record = {
                    "id": part["id"],
                    "resolution": part["resolution"],
                    "seed": cfg["seed"],
                    "labels": label,
                    "params": {"k": rec["params"]["k"]},
                    "record": rec["id"],
                }
                if cfg["clustering"]["repeat_seeds"]:
                    record["native_scanpy"] = {
                        "graph": relative(base / rec["graph"], out),
                        "graph_sha256": fit["checksums"][rec["graph"]],
                        "cell_order_sha256": fit["input"]["cell_order_sha256"],
                        "seeds": cfg["clustering"]["repeat_seeds"],
                        "n_iterations": cfg["clustering"]["n_iterations"],
                    }
                sp["partitions"].append(record)
        ev["spaces"].append(sp)
    # A small grid can afford checking all resolutions, including near ties.
    parts = [p["id"] for s in ev["spaces"] for p in s["partitions"]]
    if len(parts) <= ev["full_partition_limit"]:
        ev["detail_ids"] = parts
    ev["spaces"].extend(
        {"id": r["id"], "status": "failed", "reason": r["reason"]}
        for r in fit["records"]
        if r["status"] == "failed"
    )
    ev["notes"] = notes.copy()
    save_json(out / "evaluation_input.json", ev)


def evaluate(a, cfg, fit, base, out, values, fields, defs, notes):
    ref = reference_mapping(cfg, base, out, notes)
    evaluation_input(a, cfg, fit, base, out, values, fields, defs, ref, notes)
    folder = out / "evaluation"
    folder.mkdir()
    evaluate_strategies.run(out / "evaluation_input.json", folder)
    report = read_json(folder / "evaluation.json")
    for name, label in [
        ("ranking/signal_cluster_top3.tsv", "各信号 F1 前三名"),
        ("ranking/signal_cluster_by_unit.tsv", "入选簇逐样本计数"),
        ("ranking/knn_top3.tsv", "各信号 kNN 前三名"),
        ("ranking/knn_by_unit.tsv", "kNN 逐样本计数"),
        ("ranking/knn_unranked.tsv", "局部纯度不可排名原因"),
        ("coverage.tsv", "Gene 与 UCell 覆盖"),
        ("marker_overlap.tsv", "参照 marker 重叠"),
        ("signal_hvg_overlap.tsv", "基因、模块与 HVG 重叠"),
        ("branches.tsv", "实际分支与缺项"),
    ]:
        if (out / name).is_file():
            report["links"].append({"label": label, "path": "../" + name})
    save_json(folder / "evaluation.json", report)
    return ref


def clusters(xy, labels, rec, output, seed, name):
    pos = screen_positions(xy)
    order = np.random.default_rng(seed).permutation(len(xy))
    pages = []
    for start in range(0, len(rec["partitions"]), 6):
        selected = rec["partitions"][start : start + 6]
        entries = []
        for p in selected:
            col = p["column"]
            levels = sorted(labels[col].unique(), key=int)
            entries.append(
                {
                    "column": col,
                    "label": f"r = {p['resolution']}   ({len(levels)} clusters)",
                    "palette": palette(levels),
                }
            )
        image = metadata_page(entries, labels, pos, order, f"Leiden · {name}", rec["id"], clusters=True)
        stem = f"cluster_{len(pages) + 1:02d}"
        save_pair(image, output / stem)
        pages.append(
            {
                "path": stem + ".png",
                "resolutions": [p["resolution"] for p in selected],
                "caption": " · ".join(e["label"] for e in entries),
                "fields": entries,
            }
        )
    return pages


def prefix(pages, folder, out):
    for page in pages:
        if "path" in page:
            page["path"] = relative(folder / page["path"], out)
    return pages


def plot(a, cfg, fit, base, out, defs, values, fields, attrs, styles):
    groups, gaps = plot_groups(defs, fields, cfg)
    views, rows, records = {}, [], []
    for space, specs in fit["spaces"].items():
        print(f"Rendering {space}", flush=True)
        successful = [r for r in fit["records"] if r["space"] == space and r["status"] == "completed"]
        local = {r["id"]: {} for r in successful}
        for name, path in specs["views"].items():
            xy = read_frame(base / path, a.obs_names, numeric=True)
            folder = out / "figures" / space / name
            caption = f"{a.n_obs:,} cells · {space}"
            panels = plot_signal_panels.render(xy, values, groups, folder, name + " · frozen RNA", caption)
            panels.update(
                plot_cell_context.render(xy, attrs, styles, folder, name + " · cell context", caption)
            )
            for kind, items in gaps.items():
                panels.setdefault(kind, []).extend(items)
            for pages in panels.values():
                pages.sort(key=lambda page: "path" not in page)
                prefix(pages, folder, out)
            for rec in successful:
                key = rec["id"]
                rows.append(
                    {
                        "record": key,
                        "embedding": name,
                        "path": relative(base / path, out),
                        "x": "x",
                        "y": "y",
                        "space": space,
                    }
                )
                labels = read_frame(base / rec["labels"], a.obs_names)
                pages = clusters(xy, labels, rec, folder / key, cfg["seed"], name)
                local[key][name] = dict(panels, cluster=prefix(pages, folder / key, out))
        views.update(local)
    pd.DataFrame(rows).to_csv(out / "views.tsv", sep="\t", index=False)
    for r in sorted(fit["records"], key=lambda item: item["status"] != "completed"):
        records.append(
            {
                "id": r["id"],
                "status": r["status"],
                "params": r["params"],
                "reason": r.get("reason", ""),
                "views": views.get(r["id"], {}),
            }
        )
    return records


def deliver(a, cfg, defs, fit, base, out):
    require(fit["spaces"], f"no completed graph, inspect {base}/fit.json")
    notes = fit["input"]["notes"].copy()
    if cfg["input"]["condition_keys"]:
        notes.append("条件字段用于分层评价，不保证整合保留处理效应。")
    if any(sp["graph_only"] for sp in fit["spaces"].values()):
        notes.append("BBKNN 只参与原图分区、换种子与逐簇 F1，不参与校正坐标或欧氏 kNN 排名。")
    if not defs["celltypes"]:
        notes.append("未声明基础细胞类型清单，仅展示已提供的面板。")
    if fit["issues"]:
        notes.append(f"拟合记录中有 {len(fit['issues'])} 条异常，见分支记录与 fit.json。")
    notes.append("固定 RNA 评分。单位混合和簇内富集只描述本批细胞，不能证明谱系或处理效应。")
    attrs, styles = context(a, cfg, notes)
    save_json(out / "context.json", styles)
    attrs.to_csv(out / "context.tsv.gz", sep="\t", index_label="cell_id")
    print("Freezing expression and signature scores", flush=True)
    values, fields = freeze(a, cfg, defs, out)
    print("Ranking signals and evaluating native partitions", flush=True)
    targets = rank(a, cfg, values, fields, fit, base, out / "ranking")
    ref = evaluate(a, cfg, fit, base, out, values, fields, defs, notes)
    records = plot(a, cfg, fit, base, out, defs, values, fields, attrs, styles)
    labels = {
        "strategy": "策略",
        "normalization": "预处理",
        "integration": "整合",
        "hvg": "HVG",
        "dims": "维数",
        "k": "图 k",
    }
    axes = [
        {"key": k, "label": title, "values": list(dict.fromkeys(r["params"][k] for r in records))}
        for k, title in labels.items()
    ]
    manifest = dict(
        title=cfg["title"],
        description=f"{a.n_obs:,} 个固定细胞 · {a.n_vars:,} 个 RNA 特征 · Python / Scanpy",
        axes=axes,
        records=records,
        celltypes=defs["celltypes"],
        by_celltype=defs["by_celltype"],
        notes=notes,
        signal_panels_per_page=6,
        evaluation="evaluation/evaluation.json",
        **targets,
    )
    if cfg["html"]["gene_expression"] and any(v["gene"] for r in records for v in r["views"].values()):
        limits = {name: v["limits"] for name, v in fields["gene"].items() if "limits" in v}
        export(
            a,
            out / "views.tsv",
            out / "gene_expression",
            target_sum=cfg["normalization"]["target_sum"],
            limits=limits,
        )
        manifest["gene_expression"] = "gene_expression/index.json"
    if ref:
        from prepare_reference_panel import prepare

        space_map = {
            s: [r["id"] for r in fit["records"] if r["status"] == "completed" and r["space"] == s]
            for s in fit["spaces"]
        }
        prepare(
            out / "mapping",
            Path(ref["reference"]),
            out / "reference_panel",
            ref["scope"],
            out / "views.tsv",
            out / "evaluation",
            space_map,
        )
        manifest["reference_panel"] = "reference_panel/index.json"
    save_json(out / "viewer.json", manifest)
    return build(out / "viewer.json", out / "site/compare.html")
