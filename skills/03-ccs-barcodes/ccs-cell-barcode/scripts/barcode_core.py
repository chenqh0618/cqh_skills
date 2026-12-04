"""Identity normalization, CIGAR evidence, and the project's two-level vote.

Coordinates in evidence tables are 0-based half-open; variant positions use
1-based left anchors (SNVs use the affected position).
"""
from collections import Counter
import csv
import gzip
import re


def open_text(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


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
            if not header.startswith("@") or not plus.startswith("+") or len(seq) != len(qual):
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
        if not sample or not re.fullmatch(r"[A-Za-z0-9_.-]+", sample):
            raise ValueError(f"Invalid sample name: {sample!r}")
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


def merge_ranges(ranges):
    merged = []
    for start, end in sorted(ranges):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return merged


def covers(ranges, pos0):
    return any(start <= pos0 < end for start, end in ranges)


def cigar_evidence(aln, reference, min_bq=20):
    """Evidence excludes low-quality/N bases; deletions need a usable anchor."""
    seq, quals = aln.query_sequence, aln.query_qualities
    if seq is None or quals is None:
        raise ValueError(f"Missing sequence/qualities: {aln.query_name}")
    q, r = 0, aln.reference_start
    covered, variants = set(), []
    for op, length in aln.cigartuples or []:
        if op in (0, 7, 8):
            for offset in range(length):
                rp, qp = r + offset, q + offset
                if (0 <= rp < len(reference) and quals[qp] >= min_bq
                        and seq[qp] in "ACGT" and reference[rp] in "ACGT"):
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
    return merge_ranges(ranges_from_positions(covered)), sorted(set(variants))


def is_lineage(variant):
    return variant[3] == "SNV" and (variant[1], variant[2]) in {("C", "T"), ("G", "A")}


def vote(evidence, params, cell_level=False):
    """One vote per read or UMI. Cell strong support uses UMI read group size.

    evidence items: variants, coverage, n_reads (for UMI items).
    Return accepted variants and support statistics for *all* candidates.
    """
    candidates = sorted({tuple(v) for item in evidence for v in item["variants"]})
    sets = [set(map(tuple, item["variants"])) for item in evidence]
    accepted, details = [], []
    for variant in candidates:
        weight = params["lineage_weight"] if is_lineage(variant) else 1.0
        threshold = params["lineage_min_frac"] if is_lineage(variant) else params["other_min_frac"]
        n_cover = n_support = strong = 0
        for item, var_set in zip(evidence, sets):
            if covers(item["coverage"], variant[0] - 1):
                n_cover += 1
                if variant in var_set:
                    n_support += 1
                    strong += item.get("n_reads", 1) >= params["strong_umi_min_reads"]
        denom = weight * n_support + n_cover - n_support
        fraction = weight * n_support / denom if denom else 0.0
        confidence = not cell_level or strong >= 1 or n_support >= params["weak_min_umis"]
        passed = fraction >= threshold and confidence
        if passed:
            accepted.append(variant)
        details.append({"variant": variant, "n_cover": n_cover, "n_support": n_support,
                        "strong_support": strong, "weighted_fraction": fraction,
                        "passes_vote": fraction >= threshold,
                        "passes_confidence": confidence, "accepted": passed})
    return accepted, details


def variant_affected(variant):
    pos, ref, alt, kind = variant
    start = pos - 1
    if kind == "DEL":
        return set(range(start + 1, start + len(ref)))
    return {start}


def conflicting_variants(variants):
    """Allow an SNV plus insertion on one anchor; flag incompatible events."""
    conflicts = set()
    for i, a in enumerate(variants):
        for j in range(i + 1, len(variants)):
            b = variants[j]
            same_allele_slot = a[0] == b[0] and a[3] == b[3] and a != b
            a_deleted = variant_affected(a) if a[3] == "DEL" else set()
            b_deleted = variant_affected(b) if b[3] == "DEL" else set()
            overlap = (a_deleted & variant_affected(b) or b_deleted & variant_affected(a)
                       or b[0] - 1 in a_deleted or a[0] - 1 in b_deleted)
            if same_allele_slot or overlap:
                conflicts.update((i, j))
    return conflicts


def build_consensus(reference, coverage, variants):
    """Return aligned sequence, molecule sequence, conflict indices and mask.

    Ambiguous insertions/deletions have no unique molecule length; callers must
    withhold such cells from the reliable FASTA (we withhold all conflict cells).
    """
    variants = sorted(set(map(tuple, variants)))
    conflict_ids = conflicting_variants(variants)
    uncertain = set()
    for i in conflict_ids:
        uncertain.update(variant_affected(variants[i]))
    seq = ["N"] * len(reference)
    for start, end in coverage:
        for pos in range(max(0, start), min(end, len(reference))):
            seq[pos] = reference[pos]
    insertions = {}
    for i, (pos, ref, alt, kind) in enumerate(variants):
        if i in conflict_ids:
            continue
        if kind == "SNV":
            seq[pos - 1] = alt
        elif kind == "DEL":
            for p in range(pos, pos - 1 + len(ref)):
                seq[p] = "-"
        elif kind == "INS":
            insertions[pos - 1] = alt[1:]
    for pos in uncertain:
        if 0 <= pos < len(seq):
            seq[pos] = "N"
    aligned = "".join(seq)
    molecule = "".join((base if base != "-" else "") + insertions.get(i, "")
                       for i, base in enumerate(seq))
    return aligned, molecule, conflict_ids, uncertain


def select_sample(hits, min_score):
    """Use the project score/leftmost ranking, but exclude tied sample labels."""
    if not hits:
        return None, "no_sample_tag"
    best = max(float(h["MapQual"]) for h in hits)
    top = [h for h in hits if float(h["MapQual"]) == best]
    left = min(int(h["RefStart"]) for h in top)
    top = [h for h in top if int(h["RefStart"]) == left]
    if best <= min_score:
        return None, "low_sample_score"
    if len({(h["Query"], h["Strand"]) for h in top}) != 1:
        return None, "ambiguous_sample"
    if top[0]["Strand"] != "+":
        return None, "reverse_sample_tag"
    return top[0]["Query"], "assigned"


def extract_identity(sequence, hits, layout, whitelist, sample, min_score):
    hits = [h for h in hits if h["Strand"] == "+" and float(h["MapQual"]) >= min_score]
    spans = {(int(h["RefStart"]), int(h["RefEnd"])) for h in hits}
    if not spans:
        return None, "no_tail_adapter"
    if len(spans) != 1:
        return None, "multiple_tail_adapters"
    start, _ = next(iter(spans))
    clen, ulen = layout["cell_length"], layout["umi_length"]
    if start < clen + ulen:
        return None, "short_barcode_region"
    raw = sequence[start - clen:start]
    umi = sequence[start - clen - ulen:start - clen]
    if set(raw + umi) - set("ACGT"):
        return None, "ambiguous_barcode_or_umi"
    barcode = reverse_complement(raw) if layout["cell_orientation"] == "reverse_complement" else raw
    cell = whitelist.get((sample, barcode))
    if cell is None:
        return None, "not_in_sample_whitelist"
    return {**cell, "cell_barcode_raw": raw, "umi": umi}, "matched"
