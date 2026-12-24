"""Standalone barcode and input helpers."""
import csv
import gzip
import re


def safe_name(value, label):
    if (not isinstance(value, str) or value in (".", "..") or
            not re.fullmatch(r"[A-Za-z0-9_.-]+", value)):
        raise ValueError(f"Invalid {label} identifier for output paths: {value!r}")
    return value


def open_text(path, mode="rt"):
    return gzip.open(path, mode) if str(path).lower().endswith(".gz") else open(path, mode)


def reverse_complement(seq):
    return seq.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_fasta(path):
    records = {}
    name = None
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if not line[1:].split():
                    raise ValueError(f"Empty FASTA header: {path}")
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(f"Duplicate FASTA identifier: {name}")
                records[name] = ""
            elif name is None:
                raise ValueError(f"Sequence before FASTA header: {path}")
            else:
                records[name] += line.upper()
    if not records or any(not s or set(s) - set("ACGTN") for s in records.values()):
        raise ValueError(f"Expected nonempty DNA FASTA: {path}")
    return records


def load_whitelist(path, cell_length, known_samples):
    """Map (sample, forward barcode) to original cell_id and canonical cell_key."""
    with open_text(path) as handle:
        lines = [line.strip() for line in handle if line.strip()]
    if not lines:
        raise ValueError("Cell whitelist is empty")
    known_samples = set(known_samples)
    pattern = re.compile(r"^(?:(.*)_)?([ACGT]{%d})(-\d+)?$" % cell_length, re.I)
    tabular = "\t" in lines[0]
    if tabular:
        rows = list(csv.DictReader(lines, delimiter="\t"))
        if not rows or not {"sample", "cell_barcode"}.issubset(rows[0]):
            raise ValueError("TSV whitelist requires sample and cell_barcode headers")
    else:
        rows = []
        for line in lines:
            m = pattern.fullmatch(line)
            if not m:
                raise ValueError(f"Cannot parse whitelist cell ID: {line}")
            sample, barcode, suffix = m.groups()
            if sample is None:
                if len(known_samples) != 1:
                    raise ValueError("Bare cell barcodes require exactly one known sample")
                sample = next(iter(known_samples))
            rows.append({"sample": sample, "cell_barcode": barcode,
                         "cell_id": line, "suffix": suffix or ""})
    result, seen_ids = {}, set()
    for row in rows:
        if None in row or None in row.values():
            raise ValueError("Malformed cell whitelist row")
        sample = row["sample"].strip()
        barcode = re.sub(r"-\d+$", "", row["cell_barcode"].strip()).upper()
        safe_name(sample, "sample")
        if not re.fullmatch(r"[ACGT]{%d}" % cell_length, barcode):
            raise ValueError(f"Invalid cell barcode: {barcode!r}")
        key = (sample, barcode)
        cell_id = row.get("cell_id", "").strip() or f"{sample}_{row['cell_barcode']}"
        if any(ch.isspace() for ch in cell_id):
            raise ValueError(f"Whitespace in cell ID: {cell_id!r}")
        record = {"sample": sample, "cell_barcode": barcode,
                  "cell_id": cell_id, "cell_key": f"{sample}_{barcode}"}
        if key in result:
            if result[key] != record:
                raise ValueError(f"Different cell IDs share sample/barcode: {key}")
            continue
        if (sample, cell_id) in seen_ids:
            raise ValueError(f"One cell ID maps to multiple barcodes: {cell_id}")
        seen_ids.add((sample, cell_id))
        result[key] = record
    return result
