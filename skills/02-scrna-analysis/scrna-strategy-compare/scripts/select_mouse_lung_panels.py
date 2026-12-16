#!/usr/bin/env python3
"""Select mouse lung panels by ordered types or whole cell classes."""
import argparse
import json
from pathlib import Path


ASSETS = Path(__file__).resolve().parents[1] / "assets"
PRESET = EPITHELIAL_PRESET = ASSETS / "mouse_lung_epithelial.json"
IMMUNE_PRESET = ASSETS / "mouse_lung_immune.json"
STROMAL_PRESET = ASSETS / "mouse_lung_stromal.json"
ENDOTHELIAL_PRESET = ASSETS / "mouse_lung_endothelial.json"

PANELS = {
    "epithelial": EPITHELIAL_PRESET,
    "immune": IMMUNE_PRESET,
    "stromal": STROMAL_PRESET,
    "endothelial": ENDOTHELIAL_PRESET,
}


def _union(left, right):
    """Shared IDs must keep identical definitions irrespective of request order."""
    for key in left.keys() & right.keys():
        if left[key] != right[key]:
            raise ValueError(f"Conflicting mouse lung panel definition: {key}")
    return {**left, **right}


def _catalog():
    panels, owners, aliases = {}, {}, {}
    for group, path in PANELS.items():
        panel = json.loads(path.read_text(encoding="utf-8"))
        panels[group] = panel
        for name in [*panel["by_celltype"], *panel.get("subsets", {})]:
            if name in owners:
                raise ValueError(f"Ambiguous cell type {name}")
            owners[name] = group
        aliases = _union(aliases, panel.get("aliases", {}))
    for alias, name in aliases.items():
        if alias in owners or name not in owners:
            raise ValueError(f"Invalid alias {alias} for {name}")
    return panels, owners, aliases


def _entry(panel, name):
    if name in panel["by_celltype"]:
        return panel["by_celltype"][name]
    spec = panel["subsets"][name]
    parent = panel["by_celltype"][spec["parent"]]
    return {**spec, "gene_info": {g: parent["gene_info"][g] for g in spec["genes"]}}


def _merge_modules(left, right):
    # A shared official set can have different clinical or biological references.
    # Merge only that annotation. Definitions and scoring must still match.
    merged = left.copy()
    for key, spec in right.items():
        if key in left and left[key] != spec:
            first, second = left[key].copy(), spec.copy()
            context = first.pop("context_sources", []) + second.pop("context_sources", [])
            if first != second:
                raise ValueError(f"Conflicting mouse lung panel definition: {key}")
            spec = {**first, "context_sources": list(dict.fromkeys(context))}
        merged[key] = spec
    return merged


def _combine(panels):
    first = panels[0]
    fields = ("species", "feature_id_type", "cellclass_identity")
    merged = {k: first[k] for k in fields}
    merged.update(preset="mouse_lung", components=[p["preset"] for p in panels],
                  scope="Mixed mouse lung cell classes. RNA scores do not establish lineage.")
    release, files, components = {}, {}, {}
    sources, related_pmids, context = {}, {}, []
    for panel in panels:
        for key in fields:
            if first[key] != panel[key]:
                raise ValueError(f"Incompatible mouse lung panel {key}")
        prov = panel["provenance"]
        current = prov["gene_set_release"].copy()
        for name, item in current.pop("verified_releases", {}).items():
            # Counts are for the full component catalogues, before cell type selection.
            files = _union(files, {name: {k: v for k, v in item.items() if k != "n_verified"}})
        current.pop("attribution", None)
        release = _union(release, current)
        merged["modules"] = _merge_modules(merged.get("modules", {}), panel["modules"])
        merged["expression_only"] = _union(merged.get("expression_only", {}), panel["expression_only"])
        sources = _union(sources, prov["sources"])
        related_pmids = _union(related_pmids, prov.get("related_pmids", {}))
        context.extend(prov.get("context_sources", []))
        components[panel["preset"]] = {k: v for k, v in prov.items() if k != "sources"}
    release["attribution"] = " ".join(dict.fromkeys(
        p["provenance"]["gene_set_release"]["attribution"] for p in panels))
    for name, item in files.items():
        collection = name.upper().replace(".", ":")
        item["n_verified"] = sum(
            m.get("collection", "MH" if key.startswith("HALLMARK_") else "") == collection
            for key, m in merged["modules"].items())
    release["verified_releases"] = files
    merged["provenance"] = {
        "sources": sources, "gene_set_release": release, "related_pmids": related_pmids,
        "context_sources": list(dict.fromkeys(context)), "by_component": components,
    }
    # Keep previous epithelial + immune metadata at the top level when unambiguous.
    for key in ("review_date", "curation", "symbol_reference", "review_scope", "symbol_notes"):
        values = [c[key] for c in components.values() if key in c]
        if values and all(value == values[0] for value in values):
            merged["provenance"][key] = values[0]
    return merged


def select_panels(celltypes):
    panels, owners, aliases = _catalog()
    names = [aliases.get(name, name) for name in celltypes] if celltypes is not None else []
    if not names or len(set(names)) != len(names):
        raise ValueError("Specify one or more distinct cell types (after resolving aliases)")
    unknown = set(names) - owners.keys()
    if unknown:
        missing = ", ".join(sorted(unknown))
        raise ValueError(f"No mouse lung panel is defined for {missing}. Available cell types: {', '.join(owners)}.")
    requested = [panels[group] for group in dict.fromkeys(owners[n] for n in names)]
    preset = _combine(requested) if len(requested) > 1 else requested[0]
    result = {k: v for k, v in preset.items() if k not in ("subsets", "aliases")}
    subset = {n: _entry(panels[owners[n]], n) for n in names}
    result.update(celltypes=names, by_celltype=subset)
    for field in ("genes", "modules", "expression_only"):
        ids = dict.fromkeys(key for spec in subset.values() for key in spec[field])
        result[field] = list(ids) if field == "genes" else {key: preset[field][key] for key in ids}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("celltypes", nargs="*", help="Ordered types, e.g. AT2 AM Pericyte aCap")
    for group in PANELS:
        parser.add_argument("--" + group, action="append_const", dest="groups", const=group,
                            help=f"All broad {group} panels, including their subtype signals")
    parser.add_argument("--list", action="store_true", help="List types, subsets and aliases")
    parser.add_argument("--format", choices=("json", "modules", "gmt"), default="json",
                        help="Full definitions, modules_file JSON, or positive UCell sets in GMT format")
    args = parser.parse_args()
    if args.list or args.groups:
        if args.celltypes or (args.list and (args.groups or args.format != "json")):
            parser.error("Choose --list, whole cell classes, or explicit cell types")
        panels, _, aliases = _catalog()
        if args.list:
            lists = {k: list(v["by_celltype"]) for k, v in panels.items()}
            lists["subsets"] = {k: v["parent"] for p in panels.values() for k, v in p.get("subsets", {}).items()}
            lists["aliases"] = aliases
            print(json.dumps(lists, ensure_ascii=False, indent=2))
            return
        args.celltypes = [n for group in args.groups for n in panels[group]["by_celltype"]]
    try:
        result = select_panels(args.celltypes)
    except ValueError as exc:
        parser.error(str(exc))
    if args.format == "gmt":
        for name, spec in result["modules"].items():
            print("\t".join([name, spec["label"], *spec["genes"]]))
        return
    if args.format == "modules":
        result = {k: v["genes"] for k, v in result["modules"].items()}
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
