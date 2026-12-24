#!/usr/bin/env python3
"""Draw continuous QC and categorical sample metadata on an existing cell embedding."""
import argparse
import json
import math
import os
import re
import tempfile
from functools import lru_cache
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from PIL import Image, ImageColor, ImageDraw, ImageFont
from scipy.ndimage import maximum_filter

SIDE = 532
PAD = 22
WIDTH = SIDE + 2 * PAD
HEADER = 100
PLOT_TOP = 47
VIRIDIS = np.rint(matplotlib.colormaps["viridis"](np.linspace(0.04, 0.96, 256))[:, :3] * 255).astype("uint8")
INK = "#172a39"


@lru_cache(maxsize=64)
def font(size, bold=False, cjk=False):
    if cjk:
        override = os.getenv("SCRNA_COMPARE_CJK_FONT")
        name = "NotoSansCJK-Bold.ttc" if bold else "NotoSansCJK-Regular.ttc"
        path = Path(override) if override else Path("/usr/share/fonts/opentype/noto") / name
        if not path.is_file():
            raise ValueError("Set SCRNA_COMPARE_CJK_FONT to a local CJK font for these labels")
        return ImageFont.truetype(str(path), size, index=0 if override else 2)
    name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    return ImageFont.truetype(str(Path(matplotlib.get_data_path()) / "fonts/ttf" / name), size)


def label(draw, pos, value, size, max_width, *, bold=False, anchor="ma", fill=INK):
    value = str(value)
    cjk = bool(re.search(r"[\u3000-\u9fff\uff00-\uffef]", value))
    while size > 12 and draw.textlength(value, font=font(size, bold, cjk)) > max_width:
        size -= 1
    if draw.textlength(value, font=font(size, bold, cjk)) > max_width:
        raise ValueError(f"Label exceeds the available width: {value}")
    draw.text(pos, value, font=font(size, bold, cjk), fill=fill, anchor=anchor)


def screen_positions(coords):
    xy = np.asarray(coords, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all():
        raise ValueError("Expected finite two-dimensional coordinates for all cells")
    middle = (xy.min(axis=0) + xy.max(axis=0)) / 2
    width = np.ptp(xy, axis=0).max() * 1.05
    if width <= 0:
        raise ValueError("The embedding has zero extent")
    px, py = np.clip(np.rint(((xy - middle) / width + .5) * (SIDE - 1)), 1, SIDE - 2).astype(int).T
    return px, SIDE - 1 - py


def dots(pos, order, colors):
    px, py = pos
    last = np.full((SIDE, SIDE), -1, dtype="int32")
    np.maximum.at(last, (py[order], px[order]), np.arange(len(order), dtype="int32"))
    last = maximum_filter(last, size=7 if len(order) < 1200 else (5 if len(order) < 6000 else 3), mode="constant", cval=-1)
    hit = last >= 0
    rgb = np.full((SIDE, SIDE, 3), 255, dtype="uint8")
    rgb[hit] = colors[order[last[hit]]]
    return Image.fromarray(rgb)


def new_page(cols, rows, row_height, title, subtitle):
    im = Image.new("RGB", (cols * WIDTH, HEADER + rows * row_height), "white")
    draw = ImageDraw.Draw(im)
    label(draw, (im.width / 2, 8), title, 34, im.width - 32, bold=True)
    label(draw, (im.width / 2, 55), subtitle, 24, im.width - 32)
    return im, draw


def location(i, cols, row_height):
    return PAD + (i % cols) * WIDTH, HEADER + (i // cols) * row_height


def save_pair(im, dest):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    for suffix, kind, settings in [(".png", "PNG", {"dpi": (300, 300), "compress_level": 3}),
                                    (".pdf", "PDF", {"resolution": 300, "quality": 94})]:
        with tempfile.NamedTemporaryFile(dir=dest.parent, suffix=suffix, delete=False) as fh:
            tmp = Path(fh.name)
        try:
            im.save(tmp, format=kind, **settings)
            tmp.chmod(0o644)
            tmp.replace(dest.with_suffix(suffix))
        finally:
            tmp.unlink(missing_ok=True)


def scale_limits(values, quantiles):
    arr = np.asarray(values, dtype=float)
    if not len(arr) or not np.isfinite(arr).all():
        raise ValueError("A technical field has missing or non-finite values")
    a, b = quantiles
    if not 0 <= a < b <= 1:
        raise ValueError("Expected increasing quantiles in [0,1]")
    lo, hi = np.quantile(arr, [a, b])
    if hi == lo:
        lo, hi = arr.min(), arr.max()
    return [float(lo), float(hi)]


def heading_lines(text, width=SIDE, size=26):
    """Wrap at a word boundary where possible, preserving long custom signal IDs."""
    family = font(size, True, bool(re.search(r"[\u3000-\u9fff\uff00-\uffef]", text)))
    remaining, lines = text, []
    while family.getlength(remaining) > width:
        stop = 1
        while stop < len(remaining) and family.getlength(remaining[:stop+1]) <= width:
            stop += 1
        boundary = max(remaining.rfind(c, 0, stop) for c in " _-/") + 1
        if boundary >= stop // 2:
            stop = boundary
        lines.append(remaining[:stop].rstrip())
        remaining = remaining[stop:].lstrip()
    return [*lines, remaining]


def continuous_page(fields, data, pos, title, subtitle, cols, rows, *, label_size=30, scale_size=21):
    titles = [heading_lines(f["label"]) for f in fields]
    top = PLOT_TOP + 33 * (max(map(len, titles)) - 1)
    height = top + SIDE + 83
    im, draw = new_page(cols, rows, height, title, subtitle)
    for i, field in enumerate(fields):
        x, y = location(i, cols, height)
        v = data[field["column"]].to_numpy(dtype=float)
        lo, hi = field["limits"]
        if not np.isfinite(v).all() or not np.isfinite([lo, hi]).all() or hi < lo:
            raise ValueError(f"Invalid continuous field or limits: {field['column']}")
        scaled = np.clip((v - lo) / (hi - lo), 0, 1) if hi > lo else np.full(len(v), .5)
        colors = VIRIDIS[np.rint(scaled * 255).astype(int)]
        im.paste(dots(pos, np.argsort(v, kind="stable"), colors), (x, y + top))
        lines = titles[i]
        for j, line in enumerate(lines):
            label(draw, (x + SIDE / 2, y + top - PLOT_TOP + 4 - 33 * (len(lines)-j-1)),
                  line, label_size if len(lines) == 1 else 26, SIDE, bold=True)
        left, bar_y = x + (SIDE - 256) // 2, y + top + SIDE + 9
        if hi > lo:
            im.paste(Image.fromarray(np.repeat(VIRIDIS[None, :, :], 15, axis=0)), (left, bar_y))
        else:
            draw.rectangle((left, bar_y, left + 255, bar_y + 14), fill=tuple(VIRIDIS[128]))
        label(draw, (left - 9, bar_y + 8), f"{lo:,.0f}" if abs(lo) >= 1000 else f"{lo:.3g}", scale_size, 120, anchor="rm")
        label(draw, (left + 265, bar_y + 8), f"{hi:,.0f}" if abs(hi) >= 1000 else f"{hi:.3g}", scale_size, 120, anchor="lm")
        label(draw, (x + SIDE / 2, bar_y + 22), field["unit"], scale_size, SIDE)
    return im


def technical_page(fields, data, pos, title, subtitle):
    cols = 3 if len(fields) > 4 else min(2, len(fields))
    return continuous_page(fields, data, pos, title, subtitle, cols, math.ceil(len(fields) / cols))


def legend(draw, x, y, entries, columns, row_height, size, width=SIDE):
    rows = math.ceil(len(entries) / columns)
    for i, (name, color) in enumerate(entries):
        col, row = divmod(i, rows)
        px, py = x + col * width / columns, y + row * row_height
        draw.ellipse((px, py + 5, px + 15, py + 20), fill=color)
        label(draw, (px + 23, py + 12), name, size, width / columns - 30, anchor="lm")


def metadata_page(fields, data, pos, order, title, subtitle, *, clusters=False):
    limit = 20 if clusters else 8
    long = [f for f in fields if len(f["palette"]) > limit]
    tiles = len(fields) + len(long)
    cols = min(3, tiles)
    height = max(PLOT_TOP + SIDE + 125, max((90 + 38 * math.ceil(len(f["palette"]) / 2) for f in long), default=0))
    if clusters:
        rows = max((math.ceil(len(f["palette"]) / 5) for f in fields if len(f["palette"]) <= limit), default=0)
        height = max(height, PLOT_TOP + SIDE + 20 + rows*37)
    im, draw = new_page(cols, math.ceil(tiles / cols), height, title, subtitle)
    for i, field in enumerate(fields):
        x, y = location(i, cols, height)
        palette = field["palette"]
        v = data[field["column"]]
        if v.isna().any() or not set(v.astype(str)).issubset(palette) or not palette:
            raise ValueError(f"Incomplete categorical palette: {field['column']}")
        levels = list(palette)
        codes = pd.Categorical(v.astype(str), categories=levels).codes
        colors = np.asarray([ImageColor.getrgb(palette[k]) for k in levels], dtype="uint8")
        im.paste(dots(pos, order, colors[codes]), (x, y + PLOT_TOP))
        label(draw, (x + SIDE / 2, y + 4), field["label"], 30, SIDE, bold=True)
        observed = set(v.astype(str))
        entries = [(k if k in observed else f"{k} (0)", color) for k, color in palette.items()]
        if len(entries) <= limit:
            legend(draw, x + 4, y + PLOT_TOP + SIDE + 6, entries, min(5 if clusters else 4, len(entries)), 37, 26 if clusters else 23)
        else:
            lx, ly = location(len(fields) + long.index(field), cols, height)
            label(draw, (lx + SIDE / 2, ly + 4), field["label"] + " legend", 28, SIDE, bold=True)
            legend(draw, lx + 10, ly + 63, entries, 2, 38, 25, SIDE - 20)
    return im


def align_cells(coordinates, attributes):
    if (not coordinates.index.is_unique or not attributes.index.is_unique or
            coordinates.index.hasnans or attributes.index.hasnans or
            "" in coordinates.index or "" in attributes.index or
            len(coordinates) != len(attributes) or not coordinates.index.isin(attributes.index).all()):
        raise ValueError("Coordinate and attribute cell IDs must match uniquely")
    return attributes if attributes.index.equals(coordinates.index) else attributes.loc[coordinates.index]


def render(coordinates, attributes, config, output_dir, title, subtitle):
    """Both data frames have unique cell IDs as index. Return relative page records."""
    attributes = align_cells(coordinates, attributes)
    pos = screen_positions(coordinates)
    order = np.random.default_rng(config.get("seed", 1234)).permutation(len(attributes))
    result = {}
    for kind, per_page in [("technical", 6), ("metadata", 5)]:
        fields = config.get(kind, [])
        pages = []
        for start in range(0, len(fields), per_page):
            group = fields[start:start + per_page]
            if kind == "technical":
                group = [dict(f, limits=f.get("limits") or scale_limits(attributes[f["column"]], config.get("quantiles", [.01, .99]))) for f in group]
                im = technical_page(group, attributes, pos, title, subtitle)
            else:
                im = metadata_page(group, attributes, pos, order, title, subtitle)
            filename = f"{kind}_{len(pages) + 1:02d}"
            save_pair(im, Path(output_dir) / filename)
            pages.append({"path": filename + ".png", "caption": ", ".join(f["label"] for f in group),
                          "fields": group})
        result[kind] = pages
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("coordinates", "attributes", "config", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--xy", nargs=2, required=True, metavar=("X", "Y"))
    parser.add_argument("--id", default="cell_id")
    parser.add_argument("--title", required=True)
    parser.add_argument("--subtitle", default="")
    args = parser.parse_args()
    def load_table(path):
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index(args.id)
    views = render(load_table(args.coordinates)[args.xy], load_table(args.attributes),
                   json.loads(args.config.read_text()), args.output, args.title, args.subtitle)
    print(json.dumps(views, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
