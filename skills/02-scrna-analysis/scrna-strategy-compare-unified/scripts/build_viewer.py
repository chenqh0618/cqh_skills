#!/usr/bin/env python3
"""Build a local-image comparison viewer from a result manifest (stdlib only)."""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
from urllib.parse import quote, urlsplit

from gene_expression import package_binary, read_expression

TEMPLATE = Path(__file__).resolve().parents[1] / "assets/viewer.html"
PICKER_SCRIPT = TEMPLATE.with_name("signal_picker.js")
IDENTITY_KINDS = ("cellclass_identity", "celltype_identity")
BIOLOGICAL_KINDS = ("gene", "module", *IDENTITY_KINDS)
FIGURE_KINDS = ("cluster", *BIOLOGICAL_KINDS, "technical", "metadata")
TYPE_PANELS = ("gene", "module", "celltype_identity")
PANEL_FIELDS = {"gene": "genes", "module": "modules"}
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".webp", ".svg"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def text_field(value, name):
    require(isinstance(value, str) and bool(value.strip()), f"{name}: expected nonempty text")
    return value


def name_list(value, context, *, allow_empty=False):
    require(isinstance(value, list) and (value or allow_empty), f"{context}: expected a list of names")
    names = [text_field(name, context) for name in value]
    require(len(set(names)) == len(names), f"{context}: duplicate name")
    return names


def expected_panels(by_type, celltypes):
    require(isinstance(by_type, dict) and set(by_type) == set(celltypes),
            "by_celltype must cover the declared celltypes")
    result = {}
    for name, spec in by_type.items():
        require(isinstance(spec, dict), f"by_celltype/{name}: expected a panel definition")
        result[name] = {kind: set(name_list(spec.get(field), f"by_celltype/{name}/{field}", allow_empty=True))
                        for kind, field in PANEL_FIELDS.items()}
    return result


def check_scope(view, celltypes, expected, context):
    require(view.get("cellclass_identity"), f"{context}: cellclass_identity needs a score page or missing reason")
    if not celltypes:
        return  # The class panels still apply when the input type inventory is unresolved.
    if len(celltypes) == 1:
        require(not view.get("celltype_identity"), f"{context}: omit celltype_identity for a single celltype")
        return
    for kind in TYPE_PANELS:
        require(kind in view, f"{context}: missing {kind} pages")
        if kind in PANEL_FIELDS and not view[kind]:
            continue  # An explicit empty list closes this content at the user's request.
        covered = {name for page in view[kind] for name in page.get("celltypes", [])}
        missing = [name for name in celltypes if name not in covered]
        require(not missing, f"{context}/{kind}: missing celltypes: {', '.join(missing)}")
        if kind in PANEL_FIELDS:
            for name in celltypes:
                shown = {signal for page in view[kind] if name in page.get("celltypes", celltypes)
                         for signal in page.get("signals", [])}
                missing_ids = sorted(expected[name][kind] - shown)
                require(not missing_ids, f"{context}/{kind}/{name}: missing signal IDs: {', '.join(missing_ids)}")


def file_hash(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


class DeliveryFiles:
    """Plan relocatable URLs before copying anything or replacing the HTML."""
    def __init__(self, output):
        self.root = output.parent.resolve()
        self.assets = self.root / (output.stem + "_assets")
        self.hashes = {}
        self.copies = {}
        self.gene_scripts = {}

    def gene_script(self, source):
        path = source.resolve(strict=True)
        if path not in self.hashes:
            self.hashes[path] = file_hash(path)
        sha = self.hashes[path]
        require(sha == source.stem, f"Expression asset checksum mismatch: {source}")
        target = self.assets / "gene" / sha[:2] / (sha + ".js")
        require(target.resolve() == target, f"unexpected symlink in delivery asset path: {target}")
        self.gene_scripts[target] = path
        return quote(target.relative_to(self.root).as_posix(), safe="/")

    def url(self, source, *, download=False):
        path = source.resolve(strict=True)
        # Use a real in-tree path so that even absolute symlinks are relocatable.
        if path.is_relative_to(self.root) and path.name == source.name:
            target = path
        else:
            if path not in self.hashes:
                self.hashes[path] = file_hash(path)
            sha = self.hashes[path]
            if download:
                target = self.assets / "tables" / sha / source.name
            else:
                target = self.assets / sha[:2] / (sha + source.suffix.lower())
            require(target.resolve() == target, f"unexpected symlink in delivery asset path: {target}")
            self.copies[target] = (path, sha)
        return quote(target.relative_to(self.root).as_posix(), safe="/")

    def materialize(self):
        for dest, src in self.gene_scripts.items():
            package_binary(src, dest, self.hashes[src])
        for dest, (src, sha) in self.copies.items():
            if dest.exists() and file_hash(dest) == sha:
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as stream:
                tmp = Path(stream.name)
            try:
                shutil.copy2(src, tmp)
                require(file_hash(tmp) == sha, f"source changed during copy: {src}")
                os.replace(tmp, dest)
            finally:
                tmp.unlink(missing_ok=True)


def scalar_key(value):
    require(type(value) in (str, int, float), "axis values must be text or finite numbers")
    if isinstance(value, str):
        return text_field(value, "axis value")
    require(math.isfinite(value), "axis values must be finite")
    return str(int(value)) if value == int(value) else str(value)


def prepare_targets(entries, records, metric, *, scoped=False):
    """Resolve each rank-one signal's page separately for every embedding."""
    require(isinstance(entries, list), f"{metric}_targets must be a list")
    by_id = {record["id"]: record for record in records}
    targets, seen = [], set()
    for entry in entries:
        require(isinstance(entry, dict), "each ranking target must be an object")
        kind = entry.get("signal_type")
        require(kind in ("gene", "module", *IDENTITY_KINDS), "unknown ranked signal_type")
        signal = text_field(entry.get("signal"), "ranked signal")
        label = text_field(entry.get("label", signal), "ranked signal label")
        require((kind, signal) not in seen, f"duplicate {metric} target: {kind}/{signal}")
        seen.add((kind, signal))
        target = {"signal_type": kind, "signal": signal, "label": label}
        if "reason" in entry:
            require("branch" not in entry, f"{signal}: unavailable target has a branch")
            target["reason"] = text_field(entry["reason"], f"{signal}.reason")
        else:
            branch = text_field(entry.get("branch"), f"{signal}.branch")
            record = by_id.get(branch)
            require(record and record.get("status", "completed") == "completed",
                    f"{signal}: {metric} branch must exist and be completed: {branch}")
            tie_field = "same_f1_branches" if metric == "f1" else "same_purity_branches"
            ties = entry.get(tie_field, 1)
            require(type(ties) is int and ties >= 1, f"{signal}: invalid tie count")
            score_field = "f1" if metric == "f1" else "purity"
            score = entry.get(score_field)
            require(type(score) in (int, float) and 0 <= score <= 1, f"{signal}: invalid {score_field}")
            target.update({score_field: score, tie_field: ties})
            if metric == "f1":
                resolution = entry.get("resolution")
                require(type(resolution) in (int, float) and math.isfinite(resolution),
                        f"{signal}: invalid resolution")
                target.update(resolution=resolution, cluster=scalar_key(entry.get("cluster")))
            else:
                require("resolution" not in entry and "cluster" not in entry,
                        f"{signal}: kNN targets have no cluster or resolution")
                k, baseline = entry.get("k"), entry.get("baseline")
                require(type(k) is int and k > 0, f"{signal}: invalid neighbor count")
                if "k" in record["params"]:
                    require(scalar_key(k) == scalar_key(record["params"]["k"]), f"{signal}: k mismatch")
                require(type(baseline) in (int, float) and 0 <= baseline <= 1, f"{signal}: invalid baseline")
                target.update(k=k, baseline=baseline)
            pages = {}
            for embedding, view in record["views"].items():
                matches = []
                for i, page in enumerate(view.get(kind, [])):
                    names = page.get("signals", [])
                    require(isinstance(names, list), f"{signal}: signals must be a list")
                    if (signal if scoped or kind in IDENTITY_KINDS else label) in names and "path" in page:
                        matches.append(i)
                # A shared signal can be plotted in multiple type sections under the same stable ID.
                if scoped or kind in IDENTITY_KINDS:
                    require(matches, f"{branch}/{embedding}: missing {kind} page for signal ID {signal}")
                else:
                    require(len(matches) == 1, f"{branch}/{embedding}: expected one {kind} page for {label}")
                pages[embedding] = matches[0]
            target.update(branch=branch, pages=pages)
            if metric == "f1":
                cluster_pages = {}
                for embedding, view in record["views"].items():
                    tagged = any("resolutions" in p for p in view["cluster"])
                    if tagged:
                        matches = [i for i,p in enumerate(view["cluster"]) if scalar_key(resolution) in
                                   [scalar_key(v) for v in p.get("resolutions",[])]]
                        require(len(matches)==1, f"{branch}/{embedding}: ambiguous or absent F1 resolution page")
                        cluster_pages[embedding] = matches[0]
                    elif len(view["cluster"])==1:
                        cluster_pages[embedding] = 0
                target["cluster_pages"] = cluster_pages
        targets.append(target)
    return targets


def evaluation_report(path, output, records, delivery=None):
    if delivery is None:
        delivery = DeliveryFiles(output)
    report = json.loads(path.read_text(encoding="utf-8"))
    require(isinstance(report, dict), "evaluation must be an object")
    coverage = text_field(report.get("coverage"), "evaluation coverage")
    notes = report.get("notes", [])
    require(isinstance(notes,list) and all(isinstance(n,str) for n in notes), "invalid evaluation notes")
    by_id = {record["id"]: record for record in records}
    tasks = []
    require(isinstance(report.get("tasks"),list) and report["tasks"], "empty evaluation tasks")
    for task in report["tasks"]:
        title = text_field(task.get("title"), "evaluation task")
        note = text_field(task.get("note"), "evaluation interpretation")
        require(isinstance(task.get("rows"),list), "invalid evaluation rows")
        rows = []
        for row in task["rows"]:
            result = {k:text_field(row.get(k),"evaluation "+k) for k in ("candidate","status","evidence")}
            details = row.get("details",[])
            require(isinstance(details,list) and all(isinstance(d,str) for d in details),"invalid evaluation detail")
            result["details"] = details
            if row.get("reference_id"):
                result["reference_id"] = text_field(row["reference_id"], "reference track ID")
            if row.get("reference_population"):
                result["reference_population"] = text_field(row["reference_population"], "reference population")
            params = row.get("params")
            require(isinstance(params,dict), "evaluation params must be an object")
            result["params"] = {k:scalar_key(v) for k,v in params.items()}
            branch = row.get("record")
            if branch is not None:
                rec = by_id.get(branch)
                require(rec and rec.get("status","completed")=="completed", f"unknown or failed evaluation target: {branch}")
                for k,v in result["params"].items():
                    if k in rec["params"]:
                        require(scalar_key(rec["params"][k])==v, f"{branch}: evaluation parameter mismatch for {k}")
                pages = {}
                if "resolution" in params and "resolution" not in rec["params"]:
                    for emb,view in rec["views"].items():
                        matched = [i for i,p in enumerate(view["cluster"]) if result["params"]["resolution"] in
                                   [scalar_key(v) for v in p.get("resolutions",[])]]
                        require(len(matched)==1, f"{branch}/{emb}: identify one cluster page for the evaluated resolution")
                        pages[emb] = matched[0]
                result.update(record=branch,pages=pages)
            rows.append(result)
        purpose = task.get("purpose","")
        require(purpose in ("","identity","resolution","state","effect"),"unknown evaluation purpose")
        tasks.append(dict(title=title,purpose=purpose,note=note,rows=rows))
    links = []
    for link in report.get("links",[]):
        rel = text_field(link.get("path"), "evaluation table path")
        require(not urlsplit(rel).scheme and not rel.startswith(("/","\\")) and not Path(rel).is_absolute(), "expected a relative evaluation table path")
        target = path.parent / rel
        require(target.name.lower().endswith((".tsv",".tsv.gz",".csv",".csv.gz",".json")) and target.is_file() and target.stat().st_size,
                f"missing or invalid evaluation table: {rel}")
        links.append({"label":text_field(link.get("label"),"evaluation link text"),
                      "path":delivery.url(target, download=True)})
    pairs=[]
    for row in report.get("pairs",[]):
        require(all(row.get(side+"_branch") in by_id and by_id[row[side+"_branch"]]["status"]=="completed"
                    for side in ("left","right")), "unknown comparison pair target")
        require(all(isinstance(row.get(k),(int,float)) and -1<=row[k]<=1.0000001 for k in ("ari","nmi")),
                "invalid pairwise agreement")
        for side in ("left","right"):
            res=scalar_key(row[side+"_resolution"])
            for view in by_id[row[side+"_branch"]]["views"].values():
                require(sum(res in [scalar_key(x) for x in p.get("resolutions",[])] for p in view["cluster"])==1,
                        "pair resolution missing from cluster view")
        pairs.append({key:row[key] for key in ("pair","left_branch","right_branch","left_resolution","right_resolution","ari","nmi")})
    return dict(coverage=coverage,tasks=tasks,links=links,notes=notes,pairs=pairs)


def prepare_manifest(source, output, evaluation=None, *, delivery=None):
    """Validate inputs and plan links rooted inside the HTML directory; read-only."""
    source, output = Path(source).absolute(), Path(output).absolute()
    if delivery is None:
        delivery = DeliveryFiles(output)
    data = json.loads(source.read_text(encoding="utf-8"))
    require(isinstance(data, dict), "manifest must be an object")
    title = text_field(data.get("title"), "title")
    six_panel = "signal_panels_per_page" in data
    if six_panel:
        require(type(data["signal_panels_per_page"]) is int and data["signal_panels_per_page"] == 6,
                "signal_panels_per_page: expected 6 for the 2 × 3 layout")
    celltypes = name_list(data["celltypes"], "celltypes", allow_empty=True) if "celltypes" in data else None
    expected = {}
    if celltypes is not None and (len(celltypes) > 1 or "by_celltype" in data):
        expected = expected_panels(data.get("by_celltype"), celltypes)
    description = data.get("description", "")
    require(isinstance(description, str), "description must be text")
    notes = data.get("notes", [])
    require(isinstance(notes, list) and all(isinstance(v, str) for v in notes), "notes must be a text list")
    axes = data.get("axes")
    records = data.get("records")
    require(isinstance(axes, list), "axes must be a list (may be empty for one fixed result)")
    require(isinstance(records, list) and len(records) > 0, "records must be a nonempty list")
    normalized_axes, seen_axes = [], set()
    for axis in axes:
        require(isinstance(axis, dict), "each axis must be an object")
        key = text_field(axis.get("key"), "axis.key")
        require(key not in seen_axes, f"duplicate axis: {key}")
        seen_axes.add(key)
        values = axis.get("values")
        require(isinstance(values, list) and len(values) > 0, f"{key}: values must be nonempty")
        values = [scalar_key(v) for v in values]
        require(len(set(values)) == len(values), f"{key}: ambiguous or duplicate values")
        normalized_axes.append({"key": key, "label": text_field(axis.get("label", key), "axis.label"), "values": values})

    file_count = 0
    identity_labels = {kind: {} for kind in IDENTITY_KINDS}

    def pages(value, kind, context):
        nonlocal file_count
        require(isinstance(value, list), f"{context}: use a list of page objects")
        result = []
        for page in value:
            require(isinstance(page, dict), f"{context}: page must be an object")
            caption = page.get("caption", "")
            require(isinstance(caption, str), f"{context}.caption must be text")
            item = {"caption": caption}
            if six_panel and kind in BIOLOGICAL_KINDS and "path" in page:
                ids_on_page = name_list(page.get("signals"), f"{context}.signals")
                require(len(ids_on_page) <= 6, f"{context}: more than six plotted signals on one page")
            if kind in IDENTITY_KINDS and ("signals" in page or "signal_labels" in page):
                signals = name_list(page.get("signals"), f"{context}.signals", allow_empty=True)
                labels = page.get("signal_labels", {})
                require(isinstance(labels, dict) and set(labels) <= set(signals),
                        f"{context}: signal_labels must refer to identity IDs on this page")
                for signal, label in labels.items():
                    label = text_field(label, f"{context}.{signal}")
                    require(identity_labels[kind].setdefault(signal, label) == label,
                            f"{kind}/{signal}: conflicting identity labels")
                item["signals"] = signals
            if celltypes is not None and "celltypes" in page:
                names = name_list(page["celltypes"], f"{context}.celltypes")
                require(set(names) <= set(celltypes), f"{context}: undeclared celltype")
                item["celltypes"] = names
            if celltypes is not None and kind in PANEL_FIELDS and ("path" in page or "signals" in page):
                name_list(page.get("signals"), f"{context}.signals")
            if kind in BIOLOGICAL_KINDS and "signals" in page:
                item["signals"]=name_list(page["signals"],f"{context}.signals",allow_empty="reason" in page)
            if kind=="cluster" and "resolutions" in page:
                item["resolutions"]=[scalar_key(v) for v in page["resolutions"]]
                for tile in page.get("focus",[]):
                    key=scalar_key(tile["resolution"])
                    focus=item.setdefault("focus",{})
                    require(key in item["resolutions"] and key not in focus,
                            f"{context}: invalid focused resolution")
                    local=text_field(tile["path"],"focused cluster path")
                    require(not urlsplit(local).scheme and not Path(local).is_absolute(),
                            f"{context}: non-local cluster view")
                    image=source.parent/local
                    require(image.suffix.lower() in IMAGE_SUFFIXES and image.is_file() and image.stat().st_size>0,
                            "invalid focused cluster image")
                    focus[key]=dict(path=delivery.url(image),caption=text_field(tile["caption"],"focused cluster title"))
                    file_count+=1
            if "reason" in page and (celltypes is not None or "path" not in page):
                require(kind in (*TYPE_PANELS, "cellclass_identity") and "path" not in page,
                        f"{context}: a missing panel has a reason instead of an image")
                item["reason"] = text_field(page["reason"], f"{context}.reason")
                result.append(item)
                continue
            rel = text_field(page.get("path"), f"{context}.path")
            require(not urlsplit(rel).scheme and not rel.startswith("//") and not Path(rel).is_absolute(),
                    f"{context}: image path must be local and relative, not a URL")
            target = source.parent / rel
            require(target.suffix.lower() in IMAGE_SUFFIXES, f"{context}: unsupported image type {target.suffix}")
            require(target.is_file() and target.stat().st_size > 0, f"{context}: missing or empty image: {target}")
            item["path"] = delivery.url(target)
            result.append(item)
            file_count += 1
        return result

    clean, ids, combinations = [], set(), set()
    for record in records:
        require(isinstance(record, dict), "each record must be an object")
        ident = text_field(record.get("id"), "record.id")
        require(ident not in ids, f"duplicate record id: {ident}")
        ids.add(ident)
        params = record.get("params")
        require(isinstance(params, dict) and set(params) == seen_axes, f"{ident}: params must match axis keys exactly")
        params = {a["key"]: scalar_key(params[a["key"]]) for a in normalized_axes}
        combination = tuple(params[a["key"]] for a in normalized_axes)
        require(combination not in combinations, f"{ident}: duplicate parameter combination; add the distinguishing axis")
        combinations.add(combination)
        for a in normalized_axes:
            require(params[a["key"]] in a["values"], f"{ident}: value not declared for {a['key']}")
        status = record.get("status", "completed")
        require(status in ("completed", "failed"), f"{ident}: status must be completed or failed")
        reason = record.get("reason", "")
        require(isinstance(reason, str), f"{ident}: reason must be text")
        if status == "failed":
            text_field(reason, f"{ident}.reason")
        views = record.get("views", {})
        require(isinstance(views, dict), f"{ident}: views must be an object")
        require(status != "failed" or not views, f"{ident}: failed branch must not expose stale figures")
        require(status != "completed" or len(views) > 0, f"{ident}: completed record requires views")
        cleaned_views = {}
        for embedding, view in views.items():
            text_field(embedding, "embedding name")
            require(isinstance(view, dict) and set(view) <= set(FIGURE_KINDS),
                    f"{ident}/{embedding}: unknown view kind, expected {', '.join(FIGURE_KINDS)}")
            converted = {kind: pages(view.get(kind, []), kind, f"{ident}/{embedding}/{kind}")
                         for kind in FIGURE_KINDS}
            if celltypes is not None:
                check_scope(view, celltypes, expected, f"{ident}/{embedding}")
            require(converted["cluster"], f"{ident}/{embedding}: cluster pages required")
            require(any(figures for kind, figures in converted.items() if kind != "cluster"),
                    f"{ident}/{embedding}: at least one signal or context figure required")
            cleaned_views[embedding] = converted
        clean.append({"id": ident, "params": params, "status": status, "reason": reason, "views": cleaned_views})
    payload = {"title": title, "description": description, "notes": notes,
               "axes": normalized_axes, "records": clean}
    if "gene_expression" in data:
        payload["gene_expression"] = read_expression(source, data["gene_expression"], clean, delivery)
    if "reference_panel" in data:
        from reference_assets import from_manifest
        payload["reference_panel"] = from_manifest(source, data["reference_panel"], clean, delivery)
        if "gene_expression" in payload:
            require(payload["reference_panel"]["n_cells"] == payload["gene_expression"]["n_cells"], "Reference and RNA cell counts differ")
    if any(identity_labels.values()):
        payload["identity_labels"] = identity_labels
    if celltypes is not None:
        payload["celltypes"] = celltypes
    for metric in ("f1", "knn"):
        key = metric + "_targets"
        if key in data:
            payload[key] = prepare_targets(data[key], records, metric, scoped=celltypes is not None)
    if evaluation is not None or "evaluation" in data:
        if evaluation is None:
            rel = text_field(data["evaluation"], "evaluation manifest path")
            require(not urlsplit(rel).scheme and not Path(rel).is_absolute() and not rel.startswith("//"), "expected a local relative evaluation manifest")
            evaluation = source.parent / rel
        payload["evaluation"] = evaluation_report(Path(evaluation).absolute(),output,records,delivery)
    return payload, file_count


def build(source, output, replace=False, evaluation=None):
    output = Path(output).absolute()
    require(Path(source).resolve() != output.resolve(), "output must differ from manifest")
    require(replace or not output.exists(), f"output exists: {output}; use --replace for an intentional update")
    delivery = DeliveryFiles(output)
    data, file_count = prepare_manifest(source, output, evaluation, delivery=delivery)
    return write_viewer(data, output, delivery, file_count)


def write_viewer(data, output, delivery, file_count):
    """Write a validated payload and its local data. Also accepts audited historical deliveries."""
    if "reference_panel" in data:
        identifiers = {r["id"] for r in data["reference_panel"]["tracks"]}
        for task in data.get("evaluation", {}).get("tasks", []):
            for row in task["rows"]:
                require(not row.get("reference_id") or row["reference_id"] in identifiers,
                        "Evaluation refers to a missing reference track")
    # JSON inside a script must not contain an HTML closing tag from user text.
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    payload = payload.replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")
    page = TEMPLATE.read_text(encoding="utf-8").replace("/*__SIGNAL_PICKER__*/", PICKER_SCRIPT.read_text(encoding="utf-8"))
    gene_script = TEMPLATE.with_name("gene_expression.js").read_text(encoding="utf-8") if "gene_expression" in data or "reference_panel" in data else ""
    page = page.replace("/*__GENE_EXPRESSION__*/", gene_script)
    reference_script = TEMPLATE.with_name("reference_panel.js").read_text(encoding="utf-8") if "reference_panel" in data else ""
    page = page.replace("/*__REFERENCE_PANEL__*/", reference_script)
    page = page.replace("__TITLE__", html.escape(data["title"]))
    page = page.replace("__DATA__", payload)
    output.parent.mkdir(parents=True, exist_ok=True)
    delivery.materialize()
    tmp_name = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=output.parent,
                                         prefix=f".{output.name}.", delete=False) as fh:
            tmp_name = fh.name
            fh.write(page)
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, output)
    finally:
        if tmp_name and os.path.exists(tmp_name):
            os.unlink(tmp_name)
    return {"status": "passed", "output": str(output), "records": len(data["records"]),
            "image_references": file_count, "external_assets_collected": len(delivery.copies),
            "gene_data_assets": len(delivery.gene_scripts),
            "image_mode": "relative_local_links", "bytes": output.stat().st_size}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--evaluation", type=Path, help="Attach a computed evaluation.json to an existing viewer manifest")
    parser.add_argument("--replace", action="store_true")
    parser.add_argument("--check", action="store_true", help="Validate input and paths without writing output")
    args = parser.parse_args()
    try:
        if args.check:
            data, n = prepare_manifest(args.manifest, args.output, args.evaluation)
            report = {"status": "passed", "records": len(data["records"]), "image_references": n, "wrote_output": False}
        else:
            report = build(args.manifest, args.output, args.replace, args.evaluation)
        print(json.dumps(report, ensure_ascii=False, indent=2))
    except (ValueError, OSError, KeyError, TypeError) as exc:
        print(json.dumps({"status": "failed", "error": str(exc)}, ensure_ascii=False), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
