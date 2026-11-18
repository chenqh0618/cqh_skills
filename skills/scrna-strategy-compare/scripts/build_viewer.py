#!/usr/bin/env python3
"""Build a local-image comparison viewer from a result manifest (stdlib only)."""
from __future__ import annotations

import argparse
import html
import json
import math
import os
from pathlib import Path
import sys
import tempfile
from urllib.parse import quote, urlsplit

TEMPLATE = Path(__file__).resolve().parents[1] / "assets/viewer.html"
IMAGE_SUFFIXES = {".png", ".jpg", ".jpeg", ".webp", ".svg"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def text_field(value, name):
    require(isinstance(value, str) and bool(value.strip()), f"{name}: expected nonempty text")
    return value


def scalar_key(value):
    require(type(value) in (str, int, float), "axis values must be text or finite numbers")
    if isinstance(value, str):
        return text_field(value, "axis value")
    require(math.isfinite(value), "axis values must be finite")
    return str(int(value)) if value == int(value) else str(value)


def prepare_manifest(source, output):
    """Validate identities, axes, and local files; rebase URLs to output.parent."""
    source, output = Path(source).absolute(), Path(output).absolute()
    data = json.loads(source.read_text(encoding="utf-8"))
    require(isinstance(data, dict), "manifest must be an object")
    title = text_field(data.get("title"), "title")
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

    def pages(value, context):
        nonlocal file_count
        require(isinstance(value, list), f"{context}: use a list of page objects")
        result = []
        for page in value:
            require(isinstance(page, dict), f"{context}: page must be an object")
            rel = text_field(page.get("path"), f"{context}.path")
            require(not urlsplit(rel).scheme and not rel.startswith("//") and not Path(rel).is_absolute(),
                    f"{context}: image path must be local and relative, not a URL")
            # Preserve the intended link route through symlinks; do not realpath images.
            target = Path(os.path.abspath(source.parent / rel))
            require(target.suffix.lower() in IMAGE_SUFFIXES, f"{context}: unsupported image type {target.suffix}")
            require(target.is_file() and target.stat().st_size > 0, f"{context}: missing or empty image: {target}")
            caption = page.get("caption", "")
            require(isinstance(caption, str), f"{context}.caption must be text")
            result.append({"path": quote(os.path.relpath(target, output.parent).replace(os.sep, "/"), safe="/"),
                           "caption": caption})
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
            require(isinstance(view, dict) and set(view) <= {"gene", "module", "cluster"},
                    f"{ident}/{embedding}: expected gene/module/cluster page lists")
            converted = {kind: pages(view.get(kind, []), f"{ident}/{embedding}/{kind}")
                         for kind in ("gene", "module", "cluster")}
            require(converted["cluster"], f"{ident}/{embedding}: cluster pages required")
            require(converted["gene"] or converted["module"], f"{ident}/{embedding}: at least one left panel required")
            cleaned_views[embedding] = converted
        clean.append({"id": ident, "params": params, "status": status, "reason": reason, "views": cleaned_views})
    return {"title": title, "description": description, "notes": notes,
            "axes": normalized_axes, "records": clean}, file_count


def build(source, output, replace=False):
    output = Path(output).absolute()
    require(Path(source).resolve() != output.resolve(), "output must differ from manifest")
    require(replace or not output.exists(), f"output exists: {output}; use --replace for an intentional update")
    data, file_count = prepare_manifest(source, output)
    # JSON inside a script must not contain an HTML closing tag from user text.
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    payload = payload.replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")
    page = TEMPLATE.read_text(encoding="utf-8").replace("__TITLE__", html.escape(data["title"]))
    page = page.replace("__DATA__", payload)
    output.parent.mkdir(parents=True, exist_ok=True)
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
            "image_references": file_count, "image_mode": "relative_local_links", "bytes": output.stat().st_size}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replace", action="store_true")
    parser.add_argument("--check", action="store_true", help="Validate input and paths without writing output")
    args = parser.parse_args()
    try:
        if args.check:
            data, n = prepare_manifest(args.manifest, args.output)
            report = {"status": "passed", "records": len(data["records"]), "image_references": n, "wrote_output": False}
        else:
            report = build(args.manifest, args.output, args.replace)
        print(json.dumps(report, ensure_ascii=False, indent=2))
    except (ValueError, OSError, KeyError, TypeError) as exc:
        print(json.dumps({"status": "failed", "error": str(exc)}, ensure_ascii=False), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
