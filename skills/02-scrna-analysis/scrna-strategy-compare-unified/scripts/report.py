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
from fit import read_frame
from inputs import MOUSE_TISSUES, read_json, require, save_json, digest
from panels import context, freeze, palette, plot_groups
from ranking import rank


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
        path: set(pd.read_csv(base / path, sep="\t", dtype=str, keep_default_na=False)["gene"])
        for path in sorted({s["hvg_file"] for s in fit["spaces"].values()})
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
                        "hvg": len(selected),
                        "feature_set": n,
                        "matched": len(genes),
                        "n_overlap": len(hits),
                        "genes": ",".join(hits),
                    }
                )
    if overlap:
        pd.DataFrame(overlap).to_csv(out / "signal_hvg_overlap.tsv", sep="\t", index=False)
        if any(row["n_overlap"] for row in overlap):
            notes.append("面板与建模基因有重叠，信号集中度和程序保留度属于本批数据的一致性证据。")
    from validation_markers import prepare_markers

    prepare_markers(a, cells, ev, panel_genes, hvgs, ref, out, notes)
    cells.to_csv(out / ev["cells"], sep="\t", index_label="cell_id", float_format="%.17g")
    ev["spaces"] = []
    baselines = {}
    strategies = {s["name"]: s for s in cfg["strategies"]}

    def signature(spec):
        p = spec["params"]
        return p["backend"], p["normalization"], p["hvg"], p["dims"], spec["hvg_sha256"]

    for space in fit["spaces"].values():
        p = space["params"]
        if p["integration"] == "none":
            baselines.setdefault(signature(space), space["id"])
    for name, spec in fit["spaces"].items():
        recs = [r for r in fit["records"] if r["space"] == name and r["status"] == "completed"]
        p = spec["params"]
        match = None if spec["graph_only"] else baselines.get(signature(spec))
        sp = {
            "id": name,
            "params": p,
            "record": recs[0]["id"],
            "family": p["strategy"],
            "settings": strategies[p["strategy"]]["params"],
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
                if cfg["clustering"]["repeat_seeds"] and p["backend"] == "seurat":
                    record["native_seurat"] = {
                        "graph": relative(base / rec["native_graph"], out),
                        "graph_sha256": fit["checksums"][rec["native_graph"]],
                        "cell_order_sha256": fit["input"]["cell_order_sha256"],
                        "backend": "leidenbase",
                        "algorithm": 4,
                        "seeds": cfg["clustering"]["repeat_seeds"],
                        "iterations": cfg["clustering"]["n_iterations"],
                        "rscript": cfg["seurat"]["rscript"],
                    }
                elif cfg["clustering"]["repeat_seeds"]:
                    record["native_scanpy"] = {
                        "graph": relative(base / rec["graph"], out),
                        "graph_sha256": fit["checksums"][rec["graph"]],
                        "cell_order_sha256": fit["input"]["cell_order_sha256"],
                        "seeds": cfg["clustering"]["repeat_seeds"],
                        "n_iterations": cfg["clustering"]["n_iterations"],
                    }
                sp["partitions"].append(record)
        ev["spaces"].append(sp)
    ev["spaces"].extend(
        {"id": r["id"], "status": "failed", "reason": r["reason"]}
        for r in fit["records"]
        if r["status"] == "failed"
    )
    ev["notes"] = notes.copy()
    save_json(out / "evaluation_input.json", ev)


RANKING_LINKS = [
    ("ranking/signal_cluster_top3.tsv", "各信号 F1 前三名"),
    ("ranking/signal_cluster_by_unit.tsv", "入选簇逐样本计数"),
    ("ranking/knn_top3.tsv", "各信号 kNN 前三名"),
    ("ranking/knn_by_unit.tsv", "kNN 逐样本计数"),
    ("ranking/knn_unranked.tsv", "局部纯度不可排名原因"),
]


def evaluate(a, cfg, fit, base, out, values, fields, defs, notes, screen=False):
    ref = reference_mapping(cfg, base, out, notes)
    evaluation_input(a, cfg, fit, base, out, values, fields, defs, ref, notes)
    folder = out / "evaluation"
    folder.mkdir()
    evaluate_strategies.run(out / "evaluation_input.json", folder, screen=screen)
    report = read_json(folder / "evaluation.json")
    for name, label in [
        *RANKING_LINKS,
        ("coverage.tsv", "Gene 与 UCell 覆盖"),
        ("marker_overlap.tsv", "参照 marker 重叠"),
        ("signal_hvg_overlap.tsv", "基因、模块与 HVG 重叠"),
        ("branches.tsv", "实际分支与缺项"),
    ]:
        if (out / name).is_file():
            report["links"].append({"label": label, "path": "../" + name})
    save_json(folder / "evaluation.json", report)
    return ref


def clusters(xy, labels, rec, output, seed, name, focus):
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
        singles = []
        for part, entry in zip(selected, entries):
            if len(entries) > 1 and (rec["id"], part["resolution"]) in focus:
                one = metadata_page([entry], labels, pos, order, f"Leiden · {name}", rec["id"], clusters=True)
                filename = part["column"] + ".png"
                one.save(output / filename, format="PNG", dpi=(300, 300), compress_level=3)
                singles.append({"resolution": part["resolution"], "path": filename, "caption": entry["label"]})
        pages.append(
            {
                "path": stem + ".png",
                "focus": singles,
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
        for tile in page.get("focus", []):
            tile["path"] = relative(folder / tile["path"], out)
    return pages


def plot(a, cfg, fit, base, out, defs, values, fields, attrs, styles):
    from layouts import layouts

    coordinates = layouts(a, cfg, fit, base, out)
    result = read_json(
        out / "display.json" if (out / "display.json").is_file() else out / "evaluation/evaluation.json"
    )
    focus = {
        (r[side + "_branch"], r[side + "_resolution"])
        for r in result.get("pairs", [])
        for side in ("left", "right")
    }
    groups, gaps = plot_groups(defs, fields, cfg)
    views, rows, records = {}, [], []
    for space, specs in fit["spaces"].items():
        print(f"Rendering {space}", flush=True)
        successful = [r for r in fit["records"] if r["space"] == space and r["status"] == "completed"]
        local = {r["id"]: {} for r in successful}
        for name, path in coordinates[space].items():
            xy = read_frame(out / path, a.obs_names, numeric=True)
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
                        "path": path,
                        "x": "x",
                        "y": "y",
                        "space": space,
                    }
                )
                labels = read_frame(base / rec["labels"], a.obs_names)
                pages = clusters(xy, labels, rec, folder / key, cfg["seed"], name, focus)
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


def evaluation_options(cfg):
    return {k: v for k, v in cfg.items() if k not in ("embedding", "title", "html", "ranking")}


def seal_evaluation(out, base, cfg):
    files = [
        out / name
        for name in (
            "resolved.json",
            "evaluation_input.json",
            "panels.json",
            "signals.tsv.gz",
            "signal_fields.json",
            "context.json",
            "context.tsv.gz",
            "evaluation/evaluation.json",
        )
    ]
    root = out / "evaluation"
    report = read_json(root / "evaluation.json")
    files.extend((root / r["path"]).resolve() for r in report["links"])
    if (out / "mapping").exists():
        files.extend(p for p in (out / "mapping").rglob("*") if p.is_file())
    if (out / "ranking" / "targets.json").exists():
        files.append(out / "ranking" / "targets.json")
    save_json(
        out / "evaluated.json",
        dict(
            fit=relative(base, out),
            fit_digest=digest(base / "fit.json"),
            files={relative(f, out): digest(f) for f in set(files)},
        ),
    )


def verify_evaluation(source, cfg):
    stamp = read_json(source / "evaluated.json")
    fit = (source / stamp["fit"]).resolve()
    require(digest(fit / "fit.json") == stamp["fit_digest"], "different fit manifest")
    for name, expected in stamp["files"].items():
        require(digest(source / name) == expected, f"evaluation checksum mismatch for {name}")
    require(
        evaluation_options(read_json(source / "resolved.json")) == evaluation_options(cfg),
        "analytical settings changed, use --reuse-fit for fresh evaluation",
    )
    return fit


def deliver(a, cfg, defs, fit, base, out, stage, source=None, rank_signals=False):
    require(fit["spaces"], f"no completed graph, inspect {base}/fit.json")
    notes = fit["input"]["notes"].copy()
    if cfg["input"]["condition_keys"]:
        notes.append("条件字段用于分层评价，不保证整合保留处理效应。")
    if any(sp["graph_only"] for sp in fit["spaces"].values()):
        notes.append("BBKNN 只参与原图分区、换种子与逐簇 F1，不参与校正坐标或欧氏 kNN 排名。")
    if defs and not defs["celltypes"]:
        notes.append("未声明基础细胞类型清单，仅展示已提供的面板。")
    if fit["issues"]:
        notes.append(f"拟合记录中有 {len(fit['issues'])} 条异常，见分支记录与 fit.json。")
    notes.append("固定 RNA 评分。单位混合和簇内富集只描述本批细胞，不能证明谱系或处理效应。")
    if source:
        # Never recompute the model, reference, RNA scores or recommendations when rendering.
        defs = read_json(source / "panels.json")
        styles = read_json(source / "context.json")
        attrs = read_frame(source / "context.tsv.gz", a.obs_names)
        for spec in styles["technical"]:
            attrs[spec["column"]] = attrs[spec["column"]].astype(float)
        fields = read_json(source / "signal_fields.json")
        values = read_frame(source / "signals.tsv.gz", a.obs_names, numeric=True)
        ref = read_json(source / "evaluation_input.json").get("mouse_lung_reference")
        report = read_json(source / "evaluation/evaluation.json")
        notes = report["notes"].copy()
        for link in report["links"]:
            link["path"] = relative(source / "evaluation" / link["path"], out)
        if (
            "ranking/targets.json" in read_json(source / "evaluated.json")["files"]
            and read_json(source / "resolved.json")["ranking"] == cfg["ranking"]
        ):
            targets = read_json(source / "ranking/targets.json")
        elif rank_signals:
            targets = rank(a, cfg, values, fields, fit, base, out / "ranking")
            report["links"] = [l for l in report["links"] if "/ranking/" not in l["path"]]
            for name, label in RANKING_LINKS:
                report["links"].append(dict(label=label, path=name))
        else:
            targets = {}
            report["links"] = [l for l in report["links"] if "/ranking/" not in l["path"]]
            notes.append("无同口径逐信号排名，仅展示冻结分数与系统评价。")
        save_json(out / "display.json", report)
    else:
        attrs, styles = context(a, cfg, notes)
        save_json(out / "context.json", styles)
        attrs.to_csv(out / "context.tsv.gz", sep="\t", index_label="cell_id")
        print("Freezing common RNA and reference inputs", flush=True)
        values, fields = freeze(a, cfg, defs, out)
        if rank_signals or stage == "full":
            targets = rank(a, cfg, values, fields, fit, base, out / "ranking")
        ref = evaluate(a, cfg, fit, base, out, values, fields, defs, notes, screen=(stage == "screen"))
        if stage == "screen":
            return None
        seal_evaluation(out, base, cfg)
        if stage == "evaluate":
            return None
    records = plot(a, cfg, fit, base, out, defs, values, fields, attrs, styles)
    labels = {
        "backend": "后端",
        "strategy": "策略",
        "batch_key": "整合分组",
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
        description=f"{a.n_obs:,} 个固定细胞 · {a.n_vars:,} 个 RNA 特征 · 固定 RNA 评分",
        axes=axes,
        records=records,
        celltypes=defs["celltypes"],
        by_celltype=defs["by_celltype"],
        notes=notes,
        signal_panels_per_page=6,
        evaluation="display.json" if source else "evaluation/evaluation.json",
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
            (source or out) / "mapping",
            Path(ref["reference"]),
            out / "reference_panel",
            ref["scope"],
            out / "views.tsv",
            (source or out) / "evaluation",
            space_map,
        )
        manifest["reference_panel"] = "reference_panel/index.json"
    save_json(out / "viewer.json", manifest)
    return build(out / "viewer.json", out / "site/compare.html")
