"""Split full alignments without changing their bases, qualities or coordinate system."""
from collections import Counter
from contextlib import ExitStack
import csv
import gzip
import heapq
import json
from pathlib import Path

import pysam

from alignment import HIT_FIELDS, filter_reason
from cell_matching import CellMatcher, MATCH_FIELDS, check_edit_distance
from records import sample_dir, table, temporary_db
from run_storage import check_space, write_json
from sample_assignment import SampleMatcher
from settings import inspect_inputs


# Keep the identity columns in their historical order for bytewise regression checks.
MAP_FIELDS = ("read_key input_id read_id sample cell_id cell_key cell_barcode cell_barcode_raw umi target "
              "ref_start ref_end mapq cell_match_grade cell_match_type cell_match_lengths sample_method tag_length "
              "tail_start_0based tag_min_q umi_min_q cell_min_q tail_prefix_exact cell_edit_distance library "
              "observed_tag tag_start_0based primer_start_0based primer_status tail_end_0based tail_mapq "
              "read_length strand cigar query_start query_end rq np").split()
META_FIELDS = MAP_FIELDS + ["umi_size", "used_for_reference", "callable_bases", "effective_covered_bases"]


def index_tails(db, path, min_score):
    """Keep only distinct, eligible forward tail spans, indexed by read."""
    db.execute("CREATE TABLE tails (read_key TEXT, start INTEGER, stop INTEGER, score REAL, "
               "PRIMARY KEY(read_key, start, stop)) WITHOUT ROWID")
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != HIT_FIELDS:
            raise ValueError(f"Unexpected seqkit fish output; inspect {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed seqkit fish row in {path}: {row}")
            if row["Strand"] == "+" and float(row["MapQual"]) >= min_score:
                name, start, end = row["Ref"], int(row["RefStart"]), int(row["RefEnd"])
                if name.startswith("~"):
                    _, offset, name = name.split("~", 2)
                    if int(offset) and not start and int(row["QueryStart"]):
                        # The missing adapter prefix could have been inside a gap. No reliable UMI boundary.
                        continue
                    start, end = start + int(offset), end + int(offset)
                db.execute("INSERT INTO tails VALUES (?,?,?,?) ON CONFLICT DO UPDATE SET "
                           "score=max(score,excluded.score)", (name, start, end, float(row["MapQual"])))
    db.commit()


def match_cell(db, matcher, key, seq, sample):
    spans = db.execute("SELECT start, stop, score FROM tails WHERE read_key=? LIMIT 2", (key,)).fetchall()
    if not spans:
        return None, "no_tail_adapter"
    if len(spans) > 1:
        return None, "multiple_tail_adapters"
    start, stop, score = spans[0]
    if not 0 <= start < stop <= len(seq):
        raise ValueError(f"Invalid tail coordinates for {key}")
    identity, reason = matcher.match(seq, start, sample)
    if identity:
        identity.update(tail_start_0based=start, tail_end_0based=stop, tail_mapq=score)
    return identity, reason


def window_quality(seq, qual, identity, call, adapter):
    """Audit the actual identity windows, including equivalent rescue lengths."""
    stop = identity["tail_start_0based"]
    umi = identity["umi"]
    barcode_min = []
    umi_min = []
    for length in map(int, identity["cell_match_lengths"].split(",")):
        end = stop - length
        left = end - len(umi)
        if left < 0 or seq[left:end] != umi or len(seq) != len(qual):
            raise ValueError("Inconsistent matched UMI or per-base quality")
        umi_min.append(ord(min(qual[left:end])) - 33)
        barcode_min.append(ord(min(qual[end:stop])) - 33)
    tag_min = ""
    if call.tag:
        start = call.tag_start
        if start is None or seq[start:start + len(call.tag)] != call.tag:
            raise ValueError("Sample tag and oriented sequence disagree")
        tag_min = ord(min(qual[start:start + len(call.tag)])) - 33
    prefix = adapter[:10]
    return dict(tag_min_q=tag_min, umi_min_q=min(umi_min), cell_min_q=min(barcode_min),
                tail_prefix_exact=int(seq.startswith(prefix, stop)))



def primer_position(seq, primer):
    """Diagnostic only. A complete tag never needs a primer for assignment."""
    if not primer:
        return None, "not_configured"
    start = seq.find(primer)
    if start < 0:
        return None, "absent"
    if seq.find(primer, start + 1) >= 0:
        return None, "multiple"
    return start, "unique"


def merged_header(sources):
    """Preserve read group IDs. Program IDs are local to each input header."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "PG": []}
    groups = {}
    for item, source in sources:
        raw = source.header.to_dict()
        if raw["SQ"] != header.setdefault("SQ", raw["SQ"]):
            raise ValueError("Alignment references differ across inputs")
        prefix = item["id"] + "." if len(sources) > 1 else ""
        for record in raw.get("PG", []):
            for field in ("ID", "PP"):
                if field in record:
                    record[field] = prefix + record[field]
            header["PG"].append(record)
        for group in raw.get("RG", []):
            name = group["ID"]
            if groups.setdefault(name, group) != group:
                raise ValueError(f"Conflicting read group definitions for {name}")
    header["RG"] = list(groups.values())
    header["CO"] = ["Original reference. zs: sample, zk: input_id::read_id, zg: cell match grade, "
                    "CB: whitelist barcode, UR: observed UMI. Original RG describes the library."]
    return header


def kept_records(item, source, filters):
    for aln in source:
        if not aln.is_secondary and not aln.is_supplementary and filter_reason(aln, filters) == "retained":
            yield item, aln


def tag_alignment(aln, row, multi_input):
    if multi_input and aln.has_tag("PG"):
        aln.set_tag("PG", row["input_id"] + "." + aln.get_tag("PG"))
    for tag, value in (("zk", row["read_key"]), ("zs", row["sample"]), ("zg", row["cell_match_grade"]),
                       ("CB", row["cell_barcode"]), ("UR", row["umi"])):
        if aln.has_tag(tag) and aln.get_tag(tag) != value:
            raise ValueError(f"Existing BAM tag {tag} conflicts at {row['read_key']}")
        aln.set_tag(tag, value, value_type="i" if tag == "zg" else "Z")


def match(cfg):
    out, work = Path(cfg["output_dir"]), Path(cfg["work_dir"])
    _, whitelist, tags = inspect_inputs(cfg)
    samples = sorted({s for s, _ in whitelist})
    sample_matcher = SampleMatcher(cfg, tags)
    cell_matcher = CellMatcher(cfg["layout"], whitelist, cfg["cell_rescue_max_edits"])
    assignments, matched, outcomes = Counter(), Counter(), Counter()
    audit = out / "audit/assignment.tsv.gz"
    summary = out / "qc/assignment.tsv"
    cell_summary = out / "qc/cell_matching.tsv"
    counts_path = out / "qc/matching.json"
    files = [audit, summary, cell_summary, counts_path]
    with ExitStack() as stack:
        hits = stack.enter_context(temporary_db(work / "tails.sqlite"))
        index_tails(hits, work / "tail_hits.tsv", cfg["filters"]["adapter_min_score"])
        sources = [(i, stack.enter_context(pysam.AlignmentFile(work / (i["id"] + ".aligned.bam"), "rb")))
                   for i in cfg["inputs"]]
        header = merged_header(sources)
        bams, mappings = {}, {}
        for sample in samples:
            dest = sample_dir(cfg, sample)
            dest.mkdir(parents=True, exist_ok=True)
            bam, provisional = dest / "matched.bam", work / (sample + ".mapping.tsv.gz")
            bams[sample] = stack.enter_context(pysam.AlignmentFile(bam, "wb", header=header))
            mappings[sample] = stack.enter_context(table(provisional, MAP_FIELDS))
            files.extend([bam, provisional])
        af = stack.enter_context(gzip.open(audit, "wt", compresslevel=3))
        aw = csv.writer(af, delimiter="\t", lineterminator="\n")
        aw.writerow(["read_key", "sample", "method", "sample_reason", "tag_length", "observed_tag",
                     "tag_start_0based", "primer_start_0based", "primer_status", "cell_result", *MATCH_FIELDS])
        streams = [kept_records(i, src, cfg["filters"]) for i, src in sources]
        merged = heapq.merge(*streams, key=lambda pair: pair[1].reference_start)
        for n, (item, aln) in enumerate(merged, 1):
            if n % 100000 == 0:
                check_space(cfg)
            key = item["id"] + "::" + aln.query_name
            seq = aln.query_sequence.upper()
            call = sample_matcher.assign(seq, item["sample"])
            sample = call.sample
            tag_length = len(call.tag) or ""
            group = (sample or "", call.method, call.reason, tag_length)
            assignments[group] += 1
            primer, status = primer_position(seq, sample_matcher.primer)
            identity, reason = None, ""
            if sample:
                identity, reason = match_cell(hits, cell_matcher, key, seq, sample)
            annotations = tuple(identity[k] for k in MATCH_FIELDS) if identity else ("", "", "")
            aw.writerow((key, *group, call.tag, call.tag_start, primer, status, reason, *annotations))
            if sample:
                outcomes[sample, call.method, tag_length, reason, *annotations] += 1
            if identity is None:
                continue
            matched[group] += 1
            row = dict(identity, read_key=key, input_id=item["id"], read_id=aln.query_name, library=cfg["library"],
                       target=cfg["reference"]["target"], ref_start=aln.reference_start, ref_end=aln.reference_end,
                       mapq=aln.mapping_quality, sample_method=call.method, tag_length=tag_length, observed_tag=call.tag,
                       tag_start_0based=call.tag_start, primer_start_0based=primer, primer_status=status,
                       read_length=aln.query_length, strand="-" if aln.is_reverse else "+", cigar=aln.cigarstring,
                       query_start=aln.query_alignment_start, query_end=aln.query_alignment_end,
                       rq=aln.get_tag("rq") if aln.has_tag("rq") else "", np=aln.get_tag("np") if aln.has_tag("np") else "")
            row.update(window_quality(seq, aln.qual, identity, call, cfg["layout"]["tail_adapter"]))
            row["cell_edit_distance"] = check_edit_distance(row, cfg["layout"], cfg["cell_rescue_max_edits"])
            tag_alignment(aln, row, len(sources) > 1)
            bams[sample].write(aln)
            mappings[sample].writerow(row)
    for sample in samples:
        path = sample_dir(cfg, sample) / "matched.bam"
        pysam.index(str(path))
        files.append(path.with_suffix(".bam.bai"))
    with summary.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "method", "reason", "tag_length", "reads", "matched_reads"])
        for group, total in sorted(assignments.items(), key=lambda pair: str(pair[0])):
            writer.writerow((*group, total, matched[group]))
    with cell_summary.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "sample_method", "tag_length", "reason", *MATCH_FIELDS, "reads"])
        for group, total in sorted(outcomes.items(), key=lambda pair: str(pair[0])):
            writer.writerow((*group, total))
    counts = dict(retained=assignments.total(), assigned=outcomes.total(), matched=matched.total())
    alignment = json.loads((out / "qc/alignment.json").read_text())
    if counts["retained"] != alignment.get("retained", 0) or counts["assigned"] != sum(
            n for (s, *rest), n in assignments.items() if s):
        raise ValueError("Read totals differ between alignment, sample and cell matching")
    write_json(counts_path, counts)
    return files
