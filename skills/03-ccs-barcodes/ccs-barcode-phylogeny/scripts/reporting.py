"""Portable local HTML, SVG, streaming XLSX and offline archives."""

import colorsys
import csv
import shutil
import subprocess
import zipfile
from collections import Counter

import xlsxwriter
from common import (
    METHODS,
    SKILL,
    atomic,
    check,
    compact,
    dump,
    fasta,
    group_js,
    open_text,
    rows,
    sha,
)

NAMES = {
    "summary": "建树结果",
    "attempts": "搜索与重试",
    "support": "各树路径与分枝",
    "comparison": "两法比较",
    "consensus50_ml": "共识固定拓扑拟合",
    "annotations": "注释匹配",
    "reference_summary": "参考来源",
    "reference_changes": "参考改写",
    "groups": "分组与序列",
    "recovery": "类型恢复",
    "haplotypes": "单倍型",
    "members": "成员细胞",
    "nodes": "内部枝",
    "multifurcations": "多叉节点",
    "branches": "全部枝",
    "split_comparison": "共有和特有枝",
    "not_estimable": "末端不足",
    "figures": "图形索引",
    "cells": "细胞筛选",
    "reference_sites": "参考逐位计数",
    "masked_substitutions": "掩码替换",
    "unmatched": "未匹配 ID",
}
PALETTE = [
    "#127c85",
    "#c35d32",
    "#6357ad",
    "#258652",
    "#bc487a",
    "#4072bb",
    "#ab7820",
    "#0082ae",
    "#9f4a3f",
    "#778a32",
    "#5f6a8b",
    "#86358c",
]
TEXT_COLUMNS = set(
    (
        "sample target celltype cell_key cell_id id analysis_celltype threshold node parent partner "
        "ml_node consensus_node haplotype seq_sha256 reference_sha256 ml_input_sha256"
    ).split()
)


def colors(labels):
    for i, label in enumerate(sorted(labels)):
        if i < len(PALETTE):
            color = PALETTE[i]
        else:
            rgb = colorsys.hls_to_rgb((i * 0.618034) % 1, 0.35 + 0.075 * (i % 3), 0.58)
            color = "#" + "".join(f"{round(c * 255):02x}" for c in rgb)
        yield label, color


def workbook(out, index):
    pages = {}
    opts = {
        "constant_memory": True,
        "strings_to_formulas": False,
        "strings_to_urls": False,
        "tmpdir": str(out / ".work"),
        "use_zip64": True,
    }
    with xlsxwriter.Workbook(out / "phylogeny.xlsx", opts) as book:
        head = book.add_format(
            {"bg_color": "#173447", "font_color": "#FFFFFF", "bold": True, "valign": "vcenter"}
        )
        title = book.add_format({"font_size": 16, "bold": True, "font_color": "#006B64"})
        guide = book.add_worksheet("阅读指南")
        guide.set_column(0, 0, 32)
        guide.set_column(1, 1, 98)
        guide.set_row(0, 32)
        guide.write(0, 0, "HMF 单倍型树", title)
        guide.write(0, 1, index["label"], title)
        notes = [
            ("共识与注释", index["consensus_method"] + "  /  " + index["column"]),
            ("树方法", " + ".join(index["methods"])),
            ("重复口径", "一个单倍型一个末端。不同组合会重复使用细胞。双方法共用一次搜索。"),
            ("UFBoot", "只采用所选轮次的重复树计数。未收敛组和参数边界提示需单独判断。"),
            ("长度", "length_ml 为每个位点的期望替换数。length_display 仅用于等高展示。"),
            ("数据表", "各表对应同名 TSV。大表自动分表。未匹配和逐位审计详见压缩 TSV。"),
        ]
        for i, (name, desc) in enumerate(notes, 1):
            guide.write_row(i, 0, [name, desc])
        guide.write_row(8, 0, ["工作表", "内容"], head)
        for file, label in index["tables"]:
            name = file.split(".")[0]
            if name in {"reference_sites", "masked_substitutions", "unmatched"}:
                continue
            with open_text(out / "tables" / file) as f:
                reader = csv.reader(f, delimiter="\t")
                header = next(reader)

                def new_sheet(page, header=header, label=label):
                    tab = book.add_worksheet(page)
                    tab.freeze_panes(1, 2)
                    tab.set_row(0, 25)
                    tab.write_row(0, 0, header, head)
                    for col, h in enumerate(header):
                        width = (
                            39
                            if h
                            in (
                                "cell_key",
                                "cell_id",
                                "id",
                                "mutations",
                                "celltype_counts",
                                "file",
                                "prefix",
                                "model",
                            )
                            else max(14, len(h) + 3)
                        )
                        tab.set_column(col, col, width)
                    guide.write_url(9 + len(pages), 0, f"internal:'{page}'!A1", string=page)
                    guide.write(9 + len(pages), 1, label)
                    pages[page] = 0
                    return tab

                sheet = new_sheet(name)
                number = 1
                for row in reader:
                    if pages[sheet.name] == 1048575:
                        sheet.autofilter(0, 0, pages[sheet.name], len(header) - 1)
                        number += 1
                        sheet = new_sheet(f"{name}_{number}")
                    pages[sheet.name] += 1
                    line = pages[sheet.name]
                    for col, (field, value) in enumerate(zip(header, row, strict=True)):
                        if field not in TEXT_COLUMNS and value and value[0] in "-0123456789.":
                            try:
                                value = float(value)
                            except ValueError:
                                pass
                        check(sheet.write(line, col, value) == 0, name, line, field, "Excel cell too long")
                sheet.autofilter(0, 0, max(pages[sheet.name], 1), len(header) - 1)
    return pages


def atlas(out, cfg, groups, info, versions):
    labels = {typ for values in info["celltype_groups"].values() for typ in values}
    built = [g for g in groups if g["state"] == "built"]
    example = min(
        built or groups,
        key=lambda g: (g["convergence"] != "converged", not g["mixed_tips"], abs(g["haplotypes"] - 24)),
    )
    files = {f.name.split(".")[0]: f.name for f in (out / "tables").glob("*.tsv*")}
    files["figures"] = "figures.tsv"
    ids = set()
    for g in built:
        for tip in group_js(out / "data" / (g["id"] + ".js"))["tips"].values():
            ids.update((g["sample"], k) for k, _, _ in tip["members"])
    methods = list(METHODS) if cfg["method"] == "both" else [cfg["method"]]
    index = dict(
        info,
        label=cfg["run_label"],
        groups=groups,
        methods=methods,
        column=cfg["celltype_column"],
        version=versions["iqtree"],
        seed=cfg["seed"],
        consensus_method=cfg["consensus_method"],
        example=example["id"],
        colors=list(colors(labels)),
        builtCells=len(ids),
        tables=[(files[k], label) for k, label in NAMES.items() if k in files],
    )
    (out / "web").mkdir(exist_ok=True)
    for p in (SKILL / "assets/web").iterdir():
        if p.suffix in {".html", ".js", ".css"}:
            shutil.copyfile(p, (out if p.suffix == ".html" else out / "web") / p.name)
    atomic(out / "data/index.js", "window.runIndex=" + compact(index).replace("<", r"\u003c") + ";\n")
    subprocess.run(["node", str(SKILL / "scripts/render.cjs")], cwd=out, check=True)
    return index


def validate(out, index):
    figures = {(r["id"], r["method"], r["layout"]): r for r in rows(out / "tables/figures.tsv")}
    counts = Counter()
    for g in index["groups"]:
        counts[g["convergence"]] += 1
        data = group_js(out / "data" / (g["id"] + ".js"))
        cells = fasta(out / g["raw"])
        haps = fasta(out / g["hap"])
        check(
            cells.pop("REF") == haps.pop("REF")
            and len(cells) == g["cells"]
            and haps.keys() == data["tips"].keys()
            and len(haps) == g["haplotypes"]
            and sha(out / g["hap"]) == g["ml_input_sha256"],
            g["id"],
            "FASTA mismatch",
        )
        for key, tip in data["tips"].items():
            for k, _, _ in tip["members"]:
                check(cells.pop(k) == haps[key], g["id"], k, "Member mismatch")
        check(not cells, g["id"], "Unassigned members")
        expected = set(index["methods"]) if g["state"] == "built" else set()
        check(g["trees"].keys() == expected == data["trees"].keys(), g["id"], "Method mismatch")
        for method, tree in g["trees"].items():
            counts["trees"] += 1
            for field in (
                "rooted",
                "tree_file",
                "ultrametric",
                "fitted",
                "rooted_topology",
                "classic",
                "circular",
                "topology",
            ):
                if field in tree:
                    check((out / tree[field]).stat().st_size > 0, tree[field])
                    if field in ("classic", "circular", "topology"):
                        counts["figures"] += 1
                        check(figures[g["id"], method, field]["file"] == tree[field], tree[field])
    check(counts["figures"] == len(figures), "Figure count")
    return dict(counts)


def archive(out, name, files):
    target = out / name
    tmp = target.with_suffix(".zip.part")
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=4) as z:
        for p in sorted(files):
            z.write(
                p,
                p.relative_to(out),
                compress_type=zipfile.ZIP_STORED
                if p.suffix in {".xlsx", ".zip", ".gz"}
                else zipfile.ZIP_DEFLATED,
            )
    tmp.replace(target)


def deliver(out, cfg, groups, info, versions):
    index = atlas(out, cfg, groups, info, versions)
    counts = validate(out, index)
    pages = workbook(out, index)
    report = dict(
        status="passed",
        groups=len(groups),
        counts=counts,
        selected_cells=index["selected_cells"],
        built_cells=index["builtCells"],
        workbook=pages,
        methods=index["methods"],
        checks=[
            "input hashes and projections",
            "REF and member sequences",
            "leaf sets and degrees",
            "exact split counts from selected bootstrap trees",
            "SVG counts and local tree paths",
        ],
    )
    dump(out / "validation.json", report)

    def files(folder):
        return [p for p in (out / folder).rglob("*") if p.is_file()]

    archive(
        out,
        "sequences.zip",
        files("references")
        + files("fasta")
        + [
            out / "tables" / name
            for name in ("haplotypes.tsv.gz", "members.tsv.gz", "groups.tsv", "reference_summary.tsv")
        ],
    )
    archive(
        out,
        "trees.zip",
        [p for p in files("trees") if p.suffix in {".nwk", ".contree", ".treefile"}]
        + [out / "tables" / name for name in ("support.tsv", "attempts.tsv", "summary.tsv")],
    )
    payload = [
        out / name
        for name in (
            "results.html",
            "atlas.html",
            "method.html",
            "sequences.zip",
            "trees.zip",
            "phylogeny.xlsx",
            "validation.json",
            "provenance.json",
        )
    ]
    for subdir in ("tables", "references", "fasta", "web", "figures", "data", "trees"):
        payload.extend(files(subdir))
    digests = {str(p.relative_to(out)): sha(p) for p in sorted(payload)}
    atomic(out / "SHA256SUMS", "".join(f"{h}  {p}\n" for p, h in digests.items()))
    archive(out, "offline.zip", payload + [out / "SHA256SUMS"])
    return report, sha(out / "offline.zip")
