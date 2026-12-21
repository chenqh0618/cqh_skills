"""Identity normalization and quality-preserving CIGAR evidence.

Coordinates in evidence tables are 0-based half-open; variant positions use
1-based left anchors (SNVs use the affected position).
"""
import csv
import gzip
import re
import zlib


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


def fastq_records(path):
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            seq, plus, qual = (handle.readline().rstrip("\r\n") for _ in range(3))
            if (not header.startswith("@") or not header[1:].split() or not seq
                    or not plus.startswith("+") or len(seq) != len(qual)
                    or not re.fullmatch(r"[!-~]+", qual) or not re.fullmatch(r"[A-Za-z]+", seq)):
                raise ValueError(f"Malformed four-line FASTQ record: {header.strip()}")
            yield header[1:].split()[0], seq.upper(), qual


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
        if not {"sample", "cell_barcode"}.issubset(rows[0] if rows else {}):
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


def ranges_from_positions(positions):
    ranges = []
    for pos in sorted(set(positions)):
        if ranges and pos == ranges[-1][1]:
            ranges[-1][1] += 1
        else:
            ranges.append([pos, pos + 1])
    return ranges


def cigar_evidence(aln, reference, min_bq=20):
    """Evidence excludes low-quality/N bases; deletions need a usable anchor."""
    seq, quals = aln.query_sequence, aln.query_qualities
    if seq is None or quals is None:
        raise ValueError(f"Missing sequence/qualities: {aln.query_name}")
    q, r = 0, aln.reference_start
    covered, variants = set(), []
    # Store Q+1 at the actual reference coordinate. Zero means no measured
    # base, including the span of a deletion with a high-quality anchor.
    qualities = bytearray(len(reference))
    for op, length in aln.cigartuples or []:
        if op in (0, 7, 8):
            for offset in range(length):
                rp, qp = r + offset, q + offset
                if (0 <= rp < len(reference) and quals[qp] >= min_bq
                        and seq[qp] in "ACGT" and reference[rp] in "ACGT"):
                    if quals[qp] > 93:
                        raise ValueError(f"Invalid FASTQ quality: {aln.query_name}")
                    qualities[rp] = quals[qp] + 1
                    covered.add(rp)
                    if seq[qp] != reference[rp]:
                        variants.append((rp + 1, reference[rp], seq[qp], "SNV"))
            q, r = q + length, r + length
        elif op == 1:
            ins = seq[q:q + length]
            if (r - 1 in covered and len(ins) == length and set(ins) <= set("ACGT")
                    and sum(quals[q:q + length]) / length >= min_bq):
                anchor = reference[r - 1]
                variants.append((r, anchor, anchor + ins, "INS"))
            q += length
        elif op == 2:
            if r - 1 in covered and r + length <= len(reference):
                deleted = reference[r:r + length]
                if set(deleted) <= set("ACGT"):
                    covered.update(range(r, r + length))
                    variants.append((r, reference[r - 1] + deleted, reference[r - 1], "DEL"))
            r += length
        elif op == 3:
            r += length
        elif op == 4:
            q += length
        elif op not in (5, 6):
            raise ValueError(f"Unsupported CIGAR operation: {op}")
    return ranges_from_positions(covered), sorted(set(variants)), zlib.compress(qualities, 1)
