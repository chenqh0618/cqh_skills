#!/usr/bin/env python3
"""Select ordered panel definitions for jointly analyzed mouse lung epithelial cell types."""
import argparse
import json
from pathlib import Path


PRESET = Path(__file__).resolve().parents[1] / "assets/mouse_lung.json"


def select_panels(celltypes):
    preset = json.loads(PRESET.read_text(encoding="utf-8"))
    if not celltypes or len(set(celltypes)) != len(celltypes):
        raise ValueError("Specify one or more distinct base celltypes")
    unknown = set(celltypes) - preset["by_celltype"].keys()
    if unknown:
        missing = ", ".join(sorted(unknown))
        supported = ", ".join(preset["by_celltype"])
        raise ValueError(f"No mouse lung panel is defined for {missing}. Available cell types are {supported}.")
    subset = {name: preset["by_celltype"][name] for name in celltypes}
    result = {**preset, "celltypes": list(celltypes), "by_celltype": subset}
    for field in ("genes", "modules", "expression_only"):
        ids = dict.fromkeys(key for spec in subset.values() for key in spec[field])
        result[field] = list(ids) if field == "genes" else {key: preset[field][key] for key in ids}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("celltypes", nargs="+", help="Ordered base celltypes, e.g. AT2 Club")
    args = parser.parse_args()
    try:
        print(json.dumps(select_panels(args.celltypes), ensure_ascii=False, indent=2))
    except ValueError as exc:
        parser.error(str(exc))
