"""Common selection and export for species-specific lung presets."""
import argparse
import json
from pathlib import Path


ASSETS = Path(__file__).resolve().parents[1] / "assets"
ORGANISMS = {"Homo sapiens": "human", "Mus musculus": "mouse"}
GROUPS = ("epithelial", "immune", "stromal", "endothelial")


def _union(left, right):
    """Shared IDs must keep identical definitions irrespective of request order."""
    for key in left.keys() & right.keys():
        if left[key] != right[key]:
            raise ValueError(f"Conflicting lung panel definition: {key}")
    return {**left, **right}


def _catalog(paths, species):
    panels, owners, aliases = {}, {}, {}
    for group, path in paths.items():
        panel = json.loads(path.read_text(encoding="utf-8"))
        if (panel["species"] != species or panel["preset"] != path.stem
                or panel["feature_id_type"] != "gene_symbol"):
            raise ValueError(f"Unexpected species, preset or symbol type in {path.name}")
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
                raise ValueError(f"Conflicting lung panel definition: {key}")
            spec = {**first, "context_sources": list(dict.fromkeys(context))}
        merged[key] = spec
    return merged


def _combine(panels):
    first = panels[0]
    organism = ORGANISMS[first["species"]]
    fields = ("species", "feature_id_type", "cellclass_identity")
    merged = {k: first[k] for k in fields}
    scope = "adult human" if organism == "human" else organism
    merged.update(preset=f"{organism}_lung", components=[p["preset"] for p in panels],
                  scope=f"Mixed {scope} lung cell classes. RNA scores do not establish lineage.")
    release, files, components = {}, {}, {}
    sources, related_pmids, context = {}, {}, []
    for panel in panels:
        for key in fields:
            if first[key] != panel[key]:
                raise ValueError(f"Incompatible lung panel {key}")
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
    hallmark = "H" if organism == "human" else "MH"
    for name, item in files.items():
        collection = name.upper().replace(".", ":")
        item["n_verified"] = sum(
            m.get("collection", hallmark if key.startswith("HALLMARK_") else "") == collection
            for key, m in merged["modules"].items())
    release["verified_releases"] = files
    merged["provenance"] = {
        "sources": sources, "gene_set_release": release, "related_pmids": related_pmids,
        "context_sources": list(dict.fromkeys(context)), "by_component": components,
    }
    # Older mouse consumers read these unambiguous fields at the top level.
    # by_component remains authoritative when the sources disagree.
    if organism == "mouse":
        for key in ("review_date", "curation", "symbol_reference", "review_scope", "symbol_notes"):
            values = [c[key] for c in components.values() if key in c]
            if values and all(v == values[0] for v in values):
                merged["provenance"][key] = values[0]
    return merged


def _select(celltypes, catalog, organism):
    panels, owners, aliases = catalog
    names = [aliases.get(name, name) for name in celltypes] if celltypes is not None else []
    if not names or len(set(names)) != len(names):
        raise ValueError("Specify one or more distinct cell types (after resolving aliases)")
    unknown = set(names) - owners.keys()
    if unknown:
        missing = ", ".join(sorted(unknown))
        raise ValueError(f"No {organism} lung panel is defined for {missing}. Available cell types: {', '.join(owners)}.")
    requested = [panels[group] for group in dict.fromkeys(owners[n] for n in names)]
    preset = _combine(requested) if len(requested) > 1 else requested[0]
    result = {k: v for k, v in preset.items() if k not in ("subsets", "aliases")}
    subset = {n: _entry(panels[owners[n]], n) for n in names}
    result.update(celltypes=names, by_celltype=subset)
    for field in ("genes", "modules", "expression_only"):
        ids = dict.fromkeys(key for spec in subset.values() for key in spec[field])
        result[field] = list(ids) if field == "genes" else {key: preset[field][key] for key in ids}
    return result


class LungPanels:
    """Resolve all type names against one species. Never load the other species."""

    def __init__(self, species):
        self.species = species
        self.organism = ORGANISMS[species]
        self.paths = {g: ASSETS / f"{self.organism}_lung_{g}.json" for g in GROUPS}

    def select_panels(self, celltypes):
        return _select(celltypes, _catalog(self.paths, self.species), self.organism)

    def main(self):
        parser = argparse.ArgumentParser(
            description=f"Select {self.organism} lung panels by ordered types or whole cell classes.",
            allow_abbrev=False)
        parser.add_argument("celltypes", nargs="*", help="Ordered types, e.g. AT2 AM Pericyte aCap")
        for group in self.paths:
            parser.add_argument("--" + group, action="append_const", dest="groups", const=group,
                                help=f"All broad {group} panels, including their subtype signals")
        parser.add_argument("--list", action="store_true", help="List types, subsets and aliases")
        parser.add_argument("--format", choices=("json", "modules", "gmt"), default="json",
                            help="Full definitions, modules_file JSON, or positive UCell sets in GMT format")
        args = parser.parse_args()
        if (args.groups and args.celltypes) or (args.list and (args.celltypes or args.groups or args.format != "json")):
            parser.error("Choose --list, whole cell classes, or explicit cell types")
        try:
            catalog = _catalog(self.paths, self.species)
            panels, _, aliases = catalog
            if args.list:
                listing = {k: list(v["by_celltype"]) for k, v in panels.items()}
                listing["subsets"] = {k: v["parent"] for p in panels.values() for k, v in p.get("subsets", {}).items()}
                listing["aliases"] = aliases
                print(json.dumps(listing, ensure_ascii=False, indent=2))
                return
            names = args.celltypes
            if args.groups:
                names = [n for group in args.groups for n in panels[group]["by_celltype"]]
            result = _select(names, catalog, self.organism)
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
        if args.format == "gmt":
            for name, spec in result["modules"].items():
                print("\t".join([name, spec["label"], *spec["genes"]]))
            return
        if args.format == "modules":
            result = {k: v["genes"] for k, v in result["modules"].items()}
        print(json.dumps(result, ensure_ascii=False, indent=2))
