"""Validate a sparse gene-expression index and package local binary assets for file://."""
import base64
import hashlib
import json
import math
import os
from pathlib import Path
import re
import tempfile
from urllib.parse import urlsplit


def read_expression(source, relative, records, delivery):
    if not isinstance(relative, str) or not relative or urlsplit(relative).scheme or relative.startswith(("/", "\\")):
        raise ValueError("gene_expression must be a local, relative index path")
    path = source.parent / relative
    index = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(index, dict) or type(index.get("format")) is not int or index["format"] != 1:
        raise ValueError("Unsupported gene expression index format")
    genes = index.get("genes")
    if (not isinstance(genes, list) or not genes or not all(isinstance(g, str) and g.strip() for g in genes)
            or len(set(genes)) != len(genes)):
        raise ValueError("Expected unique expression gene names")
    n = index.get("n_cells")
    unit = index.get("unit")
    if type(n) is not int or n <= 0 or not isinstance(unit, str) or not unit.strip():
        raise ValueError("Invalid cell count or expression unit")

    def finite_pair(values):
        return (isinstance(values, list) and len(values) == 2
                and all(type(x) in (float, int) and math.isfinite(x) for x in values))

    q = index.get("quantiles")
    limits = index.get("limits", {})
    if not finite_pair(q) or not 0 <= q[0] < q[1] <= 1:
        raise ValueError("Invalid expression quantiles")
    if (not isinstance(limits, dict) or not set(limits) <= set(genes)
            or any(not finite_pair(pair) or pair[1] < pair[0] for pair in limits.values())):
        raise ValueError("Invalid fixed gene limits")

    def asset(filename, size):
        if not isinstance(filename, str) or not re.fullmatch(r"[0-9a-f]{64}\.bin", filename):
            raise ValueError("Expected a content-addressed expression asset")
        binary = path.parent / filename
        if not binary.is_file() or binary.stat().st_size != size:
            raise ValueError(f"Missing or wrong-sized expression asset: {binary}")
        return delivery.gene_script(binary)

    chunks = []
    rows = 0
    if not isinstance(index.get("chunks"), list):
        raise ValueError("Missing expression chunks")
    for chunk in index["chunks"]:
        offsets = chunk.get("offsets") if isinstance(chunk, dict) else None
        if (not isinstance(offsets, list) or len(offsets) < 2 or offsets[0] != 0
                or any(type(x) is not int for x in offsets)
                or any(not 0 <= b-a <= n for a, b in zip(offsets, offsets[1:]))):
            raise ValueError("Invalid expression row offsets")
        chunks.append({"url": asset(chunk.get("file"), 8 * offsets[-1]), "offsets": offsets})
        rows += len(offsets) - 1
    if rows != len(genes):
        raise ValueError("Expression chunks do not cover the gene index")

    expected = {r["id"]: {name for name, view in r["views"].items() if view["gene"]} for r in records}
    expected = {key: names for key, names in expected.items() if names}
    declared = index.get("coordinates")
    if not expected or not isinstance(declared, dict) or set(declared) != set(expected):
        raise ValueError("Expression coordinates must match records with Gene pages")
    coords = {}
    for key, names in expected.items():
        views = declared[key]
        if not isinstance(views, dict) or set(views) != names:
            raise ValueError(f"{key}: expression coordinates must match the Gene embeddings")
        coords[key] = {name: asset(filename, 16*n) for name, filename in views.items()}
    return dict(genes=genes, n_cells=n, unit=unit, quantiles=q, limits=limits,
                chunks=chunks, coordinates=coords)


def package_binary(source, destination, expected_hash):
    """Generate a data-only script; loading local binary data with fetch is unnecessary."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as out:
            tmp = Path(out.name)
            digest = hashlib.sha256()
            out.write(b'document.currentScript.geneBytes="')
            with source.open("rb") as binary:
                # A multiple of three avoids base64 padding between blocks.
                for block in iter(lambda: binary.read(3 * 256 * 1024), b""):
                    digest.update(block)
                    out.write(base64.b64encode(block))
            out.write(b'";\n')
            if digest.hexdigest() != expected_hash:
                raise ValueError(f"Expression asset changed during packaging: {source}")
        tmp.chmod(0o644)
        os.replace(tmp, destination)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
