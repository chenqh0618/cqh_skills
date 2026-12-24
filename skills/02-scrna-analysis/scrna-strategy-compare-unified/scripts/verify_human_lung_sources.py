#!/usr/bin/env python3
"""Recheck the frozen human panels against local atlas tables and/or Broad release files."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import urlsplit
from xml.etree import ElementTree
from zipfile import ZipFile

if __package__:
    from .select_human_lung_panels import PANELS, select_panels
else:
    from select_human_lung_panels import PANELS, select_panels


def require(test, detail):
    if not test:
        raise ValueError(detail)


def verified(path, sha256):
    with path.open("rb") as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1048576), b""):
            digest.update(block)
    require(digest.hexdigest() == sha256, f"SHA-256 mismatch: {path}")
    return path


def check_msigdb(folder, panel):
    release = panel["provenance"]["gene_set_release"]
    modules = {k: v for k, v in panel["modules"].items() if "collection" in v}
    checked = set()
    for group, files in release["verified_releases"].items():
        gmt = verified(folder / Path(urlsplit(files["url"]).path).name, files["sha256"])
        bundle = verified(folder / Path(urlsplit(files["json_url"]).path).name, files["json_sha256"])
        definitions = json.loads(bundle.read_text(encoding="utf-8"))
        n = 0
        with gmt.open(encoding="utf-8") as data:
            for line in data:
                key, url, *genes = line.rstrip("\r\n").split("\t")
                if key not in modules:
                    continue
                m, raw = modules[key], definitions[key]
                require(key not in checked and m["genes"] == genes == raw["geneSymbols"]
                        and m["url"] == url == raw["msigdbURL"]
                        and m["msigdb_id"] == raw["systematicName"]
                        and m["collection"] == raw["collection"] == group.upper().replace(".", ":")
                        and m.get("exact_source", "") == raw["exactSource"], f"Gene set mismatch: {key}")
                checked.add(key)
                n += 1
        require(n == files["n_verified"], f"Wrong number of modules for {group}")
    require(checked == modules.keys(), "Incomplete MSigDB source coverage")
    return len(checked)


def xlsx_rows(path, sheet, row_numbers):
    """Read just the pinned HLCA and LTRC worksheets. Do not extract files."""
    last_row = max(row_numbers)
    with ZipFile(path) as z:
        shared = ["".join(x.itertext()) for x in ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open(f"xl/worksheets/sheet{sheet}.xml") as f:
            for _, row in ElementTree.iterparse(f):
                if not row.tag.endswith("}row"):
                    continue
                i = int(row.attrib["r"])
                if i in row_numbers:
                    values = {}
                    for cell in row.findall("{*}c"):
                        value = cell.findtext("{*}v")
                        if cell.get("t") == "s":
                            value = shared[int(value)]
                        if cell.get("t") == "inlineStr":
                            value = "".join(cell.itertext())
                        values[cell.get("r")] = value
                    yield i, values
                row.clear()
                if i >= last_row:
                    break


def check_supplement(path, key, rows):
    expected = defaultdict(dict)
    for r in rows:
        for cell, gene in zip(r["addresses"], r["genes"], strict=True):
            i = int(re.search(r"\d+$", cell)[0])
            item = (gene, r["label"])
            require(expected[i].setdefault(cell, item) == item, f"Conflicting address: {key} {cell}")
    count = sum(map(len, expected.values()))
    sheet = {"HLCA_S6": 6, "LTRC_S1": 2}[key]
    for i, values in xlsx_rows(path, sheet, expected.keys()):
        for cell, (gene, label) in expected[i].items():
            if key == "HLCA_S6":
                # The next column names the annotation level characterized by this marker.
                columns = list(values)
                label_ok = values[columns[columns.index(cell) + 1]] == label
            else:
                label_ok = (values["G"+str(i)] == label and float(values["C"+str(i)]) >= 0.25
                            and float(values["D"+str(i)]) > float(values["E"+str(i)])
                            and float(values["F"+str(i)]) < 0.05)
            require(values[cell] == gene and label_ok, f"Marker mismatch: {key} {cell} {gene}")
        del expected[i]
        if not expected:
            break
    require(not expected, f"Missing worksheet rows: {key}")
    return count


def check_reference(folder, panel):
    prov = panel["provenance"]
    blocks = list(prov["by_component"].values())
    ref = blocks[0]["human_lung_reference"]
    require(all(b["human_lung_reference"] == ref for b in blocks), "Mixed reference builds")
    manifest = folder / "manifest.json"
    record = json.loads(manifest.read_text(encoding="utf-8"))
    if record.get("distribution") == "public-aggregate":
        verified(manifest, ref["public_manifest_sha256"])
        require(record["source_manifest_sha256"] == ref["manifest_sha256"], "Different source release")
    else:
        verified(manifest, ref["manifest_sha256"])
    registry = verified(folder / "registry.tsv.gz", ref["registry_sha256"])
    markers = verified(folder / "markers.tsv.gz", ref["markers_sha256"])
    with gzip.open(registry, "rt", encoding="utf-8") as f:
        records = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}
    requested, spreadsheets = set(), defaultdict(list)
    for block in blocks:
        for evidence in block["marker_evidence"].values():
            for r in evidence:
                if "addresses" in r:
                    spreadsheets[r["source"]].append(r)
                if "entry" not in r:
                    continue
                source = records[r["entry"]]
                require(source["stage"] == "adult" and source["grade"] in {"author", "atlas"}
                        and source["original"] == r["label"] and source["study"] == r["source"]
                        and all(source[k] == r[k] for k in ("dataset", "condition", "assay")),
                        f"Wrong reference context: {r['entry']}")
                for gene, rank in zip(r["genes"], r["ranks"], strict=True):
                    requested.add((r["entry"], gene, rank))
    remaining = requested.copy()
    with gzip.open(markers, "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["direction"] == "+" and row["evidence"] == "unit_balanced_label_difference":
                if float(row["stat"]) > 0:
                    remaining.discard((row["id"], row["gene"], int(row["rank"])))
    require(not remaining, f"Unverified positive markers: {sorted(remaining)[:3]}")
    report = {"reference_entries": len({r[0] for r in requested}), "entry_gene_pairs": len(requested)}
    literature = folder / "provenance" / "literature"
    for key, rows in spreadsheets.items():
        source = prov["sources"][key]
        if literature.is_dir():
            path = verified(literature / Path(source["table_url"]).name, source["sha256"])
            report[key] = check_supplement(path, key, rows)
        else:
            report[key] = "not checked (worksheets unavailable)"
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, help="human-lung-reference v1.0 folder, compact or full")
    parser.add_argument("--msigdb", type=Path, help="Folder with the pinned Broad symbol GMT and JSON bundles")
    args = parser.parse_args()
    if not args.reference and not args.msigdb:
        parser.error("Specify --reference, --msigdb, or both")
    types = [name for path in PANELS.values()
             for name in json.loads(path.read_text(encoding="utf-8"))["by_celltype"]]
    full = select_panels(types)
    report = {}
    if args.reference:
        report.update(check_reference(args.reference, full))
    if args.msigdb:
        report["human_msigdb_sets"] = check_msigdb(args.msigdb, full)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
