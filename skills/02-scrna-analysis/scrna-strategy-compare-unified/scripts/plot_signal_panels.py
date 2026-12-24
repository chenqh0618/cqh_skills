#!/usr/bin/env python3
"""Render measured Gene, UCell and continuous identity scores on one fixed embedding."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from plot_cell_context import align_cells, continuous_page, save_pair, scale_limits, screen_positions


KINDS = ("gene", "module", "cellclass_identity", "celltype_identity")
COLUMNS, ROWS = 3, 2
PER_PAGE = COLUMNS * ROWS


def render(coordinates, values, config, output, title, subtitle=""):
    values = align_cells(coordinates, values)
    pos = screen_positions(coordinates)
    if not values.columns.is_unique or set(config) - set(KINDS):
        raise ValueError("Expected unique value columns and known biological signal categories")
    output = Path(output)
    views = {}
    for kind, groups in config.items():
        pages = views[kind] = []
        styles = {}
        image_number = 0
        for group in groups:
            types = group.get("celltypes", [])
            if not isinstance(types, list) or not all(isinstance(t, str) and t.strip() for t in types) or len(set(types)) != len(types):
                raise ValueError("celltypes must list distinct type names")
            scope = {"celltypes": types} if types else {}
            available, gaps, seen = [], [], set()
            for spec in group["fields"]:
                signal = spec["id"]
                if not isinstance(signal, str) or not signal.strip() or signal in seen:
                    raise ValueError(f"{kind}: invalid or duplicate signal in group: {signal}")
                seen.add(signal)
                label = spec.get("label", signal)
                if "reason" in spec:
                    reason = spec["reason"]
                    if not isinstance(reason, str) or not reason.strip():
                        raise ValueError(f"{signal}: missing reason")
                    gap = {**scope, "signals": [signal], "caption": label, "reason": reason}
                    if kind.endswith("_identity"):
                        gap["signal_labels"] = {signal: label}
                    gaps.append(gap)
                    continue
                column = spec.get("column", signal)
                unit = spec.get("unit", group.get("unit"))
                if not unit or column not in values:
                    raise ValueError(f"{kind}/{signal}: supply a score unit and an existing column, or a reason")
                limits = spec.get("limits", group.get("limits"))
                if limits is None:
                    limits = [0., 1.] if kind == "module" else scale_limits(values[column], [.01, .99])
                limits = np.asarray(limits, dtype=float)
                if limits.shape != (2,) or not np.isfinite(limits).all() or limits[0] > limits[1]:
                    raise ValueError(f"{signal}: invalid color limits")
                field = {"id": signal, "column": column, "label": label, "unit": unit, "limits": limits.tolist()}
                if styles.setdefault(signal, field) != field:
                    raise ValueError(f"{kind}/{signal}: conflicting value columns, labels, units or scales")
                available.append(field)
            for start in range(0, len(available), PER_PAGE):
                chunk = available[start:start + PER_PAGE]
                image_number += 1
                stem = f"{kind}_{image_number:02d}"
                cols = 2 if len(chunk)==4 else min(COLUMNS,len(chunk))
                rows = (len(chunk) + cols - 1) // cols
                panel = continuous_page(chunk, values, pos, title, subtitle, cols, rows,
                                        label_size=34, scale_size=26)
                save_pair(panel, output / stem)
                page = {**scope, "path": stem + ".png", "signals": [f["id"] for f in chunk],
                        "caption": ", ".join(f["label"] for f in chunk), "fields": chunk}
                if kind.endswith("_identity"):
                    page["signal_labels"] = {f["id"]: f["label"] for f in chunk}
                pages.append(page)
            pages.extend(gaps)
    return views


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("coordinates", "values", "config", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--xy", nargs=2, required=True)
    parser.add_argument("--id", default="cell_id")
    parser.add_argument("--title", required=True)
    parser.add_argument("--subtitle", default="")
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    columns = {field.get("column", field["id"]) for groups in config.values() for group in groups
               for field in group["fields"] if "reason" not in field}
    def read(path, fields):
        return pd.read_csv(path, sep="\t", dtype={args.id: str}, keep_default_na=False,
                           usecols=[args.id, *fields]).set_index(args.id)
    result = render(read(args.coordinates, args.xy)[args.xy], read(args.values, columns),
                    config, args.output, args.title, args.subtitle)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
