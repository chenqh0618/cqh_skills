"""Raw CCS QC, original-reference alignment, normalization and tail search."""
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
import subprocess

import pysam

from parallel_fish import run_fish
from records import temporary_db
from run_storage import check_space, write_json


HIT_FIELDS = ["Ref", "RefStart", "RefEnd", "Query", "QueryStart", "QueryEnd",
              "Strand", "MapQual", "RawScore", "Acc", "ClipAcc", "QueryCov"]
QUALITY_CLASS = bytes(3 if q > 93 else 2 if q >= 30 else 1 if q >= 20 else 0 for q in range(256))


def read_fingerprint(read):
    """Summed over primary reads, independent of coordinate order and alignment strand."""
    seq, qual = read.get_forward_sequence(), read.get_forward_qualities()
    if not read.query_name or not seq or any(c.isspace() for c in read.query_name):
        raise ValueError(f"Missing sequence or invalid CCS identifier: {read.query_name!r}")
    payload = b"\0".join((read.query_name.encode(), seq.encode(), bytes(qual) if qual is not None else b""))
    return int.from_bytes(hashlib.blake2b(payload, digest_size=16).digest(), "big")


def raw_qc(path):
    counts, lengths, passes, qvs = (Counter() for _ in range(4))
    fingerprint = 0
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        for r in bam:
            if r.is_secondary or r.is_supplementary or not r.is_unmapped:
                raise ValueError(f"Expected raw unmapped primary CCS input: {path}, {r.query_name}")
            fingerprint += read_fingerprint(r)
            n = r.query_length
            counts["reads"] += 1
            counts["bases"] += n
            lengths[n] += 1
            rq = r.get_tag("rq") if r.has_tag("rq") else -1
            if 0 <= rq <= 1:
                counts["rq_reads"] += 1
                counts["reads_q20"] += rq >= 0.99
                counts["reads_q30"] += rq >= 0.999
                qvs["rq=1" if rq == 1 else str(math.floor(-10 * math.log10(1-rq)))] += 1
            if r.has_tag("np") and r.get_tag("np") >= 0:
                passes[r.get_tag("np")] += 1
                counts["np_reads"] += 1
            if r.query_qualities is not None:
                values = bytes(r.query_qualities).translate(QUALITY_CLASS)
                counts["qual_reads"] += 1
                counts["qual_bases"] += n - values.count(3)
                counts["bases_q20"] += values.count(1) + values.count(2)
                counts["bases_q30"] += values.count(2)
    if not counts["reads"]:
        raise ValueError(f"No raw CCS records: {path}")
    return dict(counts=counts, length=lengths, passes=passes, qv=qvs, fingerprint=hex(fingerprint))


def align(cfg):
    out, work = Path(cfg["output_dir"]), Path(cfg["work_dir"])
    files, stats = [], {}
    threads = cfg["threads"]
    for item in cfg["inputs"]:
        check_space(cfg)
        name = item["id"]
        stats[name] = raw_qc(item["path"])
    total = sum(x["counts"]["reads"] for x in stats.values())
    expected = cfg["execution"]["expected_primary_reads"]
    if expected is not None and total != expected:
        raise ValueError(f"Expected {expected} primary CCS records, found {total}")
    for item in cfg["inputs"]:
        check_space(cfg)
        name = item["id"]
        bam = work / (name + ".aligned.bam")
        log = out / "logs" / (name + ".pbmm2.log")
        unsorted = work / (name + ".unsorted.bam")
        args = [cfg["tools"]["pbmm2"], "align", str(work / "reference.fa"), item["path"],
                str(unsorted if threads == 1 else bam), "--preset", "CCS", "--unmapped"]
        if threads == 1:
            args += ["-j", "1"]
        else:
            sort_threads = max(1, threads // 4)
            args += ["--sort", "-j", str(threads - sort_threads), "-J", str(sort_threads)]
        with log.open("w") as stdout:
            subprocess.run(args, stdout=stdout, stderr=subprocess.STDOUT, check=True)
        if threads == 1:
            pysam.sort("-T", str(work / "sort-tmp"), "-o", str(bam), str(unsorted))
            unsorted.unlink()
        with log.open(errors="replace") as stream:
            if any(re.search(r"\bskipping (a )?chunk\b|\b(?:ERROR|FATAL):", line, re.I) for line in stream):
                raise ValueError(f"Alignment reported lost data or an error: {log}")
        pysam.quickcheck(str(bam))
        files.append(bam)
    qc = out / "qc/raw.json"
    write_json(qc, stats)
    return [qc, *files]


def filter_reason(aln, filters):
    if aln.is_unmapped:
        return "unmapped"
    if aln.mapping_quality < filters["min_mapq"]:
        return "low_mapq"
    if not aln.query_sequence or aln.query_qualities is None:
        return "missing_sequence_or_qualities"
    if filters["min_read_length"] is not None and aln.query_length < filters["min_read_length"]:
        return "short_read"
    if filters["max_read_length"] is not None and aln.query_length > filters["max_read_length"]:
        return "long_read"
    if filters["min_aligned_bases"] is not None and aln.query_alignment_length < filters["min_aligned_bases"]:
        return "short_alignment"
    return "retained"


def write_tail_input(fq, key, seq, qual):
    """SeqKit fish rejects ambiguous bases. Keep them in the BAM and never join across a gap."""
    if re.fullmatch("[ACGT]+", seq):
        fq.write(f"@{key}\n{seq}\n+\n{qual}\n")
        return 1
    count = 0
    for run in re.finditer("[ACGT]+", seq):
        start, end = run.span()
        # Input IDs never contain ~, so fragment names cannot collide with original read keys.
        fq.write(f"@~{start}~{key}\n{seq[start:end]}\n+\n{qual[start:end]}\n")
        count += 1
    return count


def normalize(cfg):
    out, work = Path(cfg["output_dir"]), Path(cfg["work_dir"])
    raw = json.loads((out / "qc/raw.json").read_text())
    fastq = work / "normalized.fastq.gz"
    audit = out / "audit/alignment.tsv.gz"
    counts = Counter()
    with gzip.open(fastq, "wt", compresslevel=2) as fq, gzip.open(audit, "wt", compresslevel=3) as af, \
            temporary_db(work / "primary.sqlite") as db:
        aw = csv.writer(af, delimiter="\t", lineterminator="\n")
        aw.writerow(["input_id", "read_id", "reason", "mapq", "length", "aligned_bases", "tail_search_fragments"])
        db.execute("CREATE TABLE seen (read_key TEXT)")
        for item in cfg["inputs"]:
            name = item["id"]
            fingerprint = total = 0
            with pysam.AlignmentFile(work / (name + ".aligned.bam"), "rb") as bam:
                for aln in bam:
                    if aln.is_secondary or aln.is_supplementary:
                        counts["nonprimary_alignment"] += 1
                        continue
                    key = name + "::" + aln.query_name
                    fingerprint += read_fingerprint(aln)
                    total += 1
                    if total % 100000 == 0:
                        check_space(cfg)
                    db.execute("INSERT INTO seen VALUES (?)", (key,))
                    reason = filter_reason(aln, cfg["filters"])
                    counts[reason] += 1
                    fragments = 0
                    if reason == "retained":
                        if max(aln.query_qualities) > 93:
                            raise ValueError(f"Invalid Phred score for retained read {key}")
                        fragments = write_tail_input(fq, key, aln.query_sequence.upper(), aln.qual)
                    aw.writerow((name, aln.query_name, reason, aln.mapping_quality, aln.query_length,
                                 aln.query_alignment_length if not aln.is_unmapped else 0, fragments))
            if total != raw[name]["counts"]["reads"] or hex(fingerprint) != raw[name]["fingerprint"]:
                raise ValueError(f"{name}: primary read ID, sequence or quality changed during alignment")
            counts["primary_reads"] += total
        try:
            db.execute("CREATE UNIQUE INDEX unique_id ON seen (read_key)")
        except sqlite3.IntegrityError:
            duplicate = db.execute("SELECT read_key FROM seen GROUP BY read_key HAVING count(*)>1 LIMIT 1").fetchone()
            raise ValueError(f"Duplicate primary read ID: {duplicate}") from None
    stats = out / "qc/alignment.json"
    write_json(stats, counts)
    return [fastq, audit, stats]


def fish(cfg):
    out, work = Path(cfg["output_dir"]), Path(cfg["work_dir"])
    hits = work / "tail_hits.tsv"
    if json.loads((out / "qc/alignment.json").read_text()).get("retained", 0):
        command = [cfg["tools"]["seqkit"], "fish", "-a", "-q", str(cfg["filters"]["adapter_min_score"]),
                   "-F", cfg["layout"]["tail_adapter"]]
        run_fish(cfg, command, work / "normalized.fastq.gz", out / "logs/tail_fish.log", hits)
    else:
        hits.write_text("\t".join(HIT_FIELDS) + "\n")
    return [hits]
