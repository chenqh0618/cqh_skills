"""Coordinate-sorted BAM -> indexed per-sample evidence -> replayable UMI families."""
from collections import Counter
from contextlib import contextmanager
from itertools import groupby, zip_longest
import json
import sqlite3
import tempfile
from pathlib import Path

import pysam

from ballots import Observation, Unit, masks, raw_umi, span
from inputs import methods
from storage import check, rows


class Projector:
    def __init__(self, raw, ref, min_q):
        self.valid = sum(masks(raw.encode()))
        self.ref = ref
        self.region = ref.region
        self.length = len(raw)
        self.width = (len(raw) + 7) // 8
        self.min_q = min_q
        self.quality = bytes(255 if min_q <= q <= 93 else 0 for q in range(256))

    def project(self, read, events=None, audit=None):
        """Keep upstream base counts unchanged. Optionally retain left-anchored events."""
        check(read.query_sequence is not None and read.query_qualities is not None,
              "Missing SEQ or QUAL", read.query_name)
        seq = read.query_sequence.encode()
        qual = bytes(read.query_qualities)
        filtered = (int.from_bytes(seq, "little") &
                    int.from_bytes(qual.translate(self.quality), "little")).to_bytes(len(seq), "little")
        result = bytearray(self.length)
        q, r = 0, read.reference_start
        ins = deletions = deleted = 0
        for op, n in read.cigartuples:
            if events is not None and op in (1, 2) and r > 0:
                # As in the event vote, a retained deletion also covers its deleted span.
                anchor = r - 1
                end = r if op == 1 else r + n
                if end > self.length or span(anchor, end) & ~self.region:
                    if audit is not None:
                        audit["indel_ops_outside_bed"] += 1
                elif result[anchor] in b"ACGT" or deleted >> anchor & 1:
                    ref = self.ref.seq[anchor:end]
                    if op == 2:
                        events.add((r, ref, ref[0], "DEL"))
                        deleted |= span(r, end)
                    else:
                        inserted = seq[q:q+n]
                        if (len(inserted) == n and not set(inserted) - set(b"ACGT")
                                and sum(qual[q:q+n]) >= self.min_q * n):
                            events.add((r, ref, ref + inserted.decode(), "INS"))
            if op in (0, 7, 8):
                result[r:r+n] = filtered[q:q+n]
                r += n
                q += n
            elif op in (1, 4):
                ins += int(op == 1)
                q += n
            elif op in (2, 3):
                deletions += int(op == 2)
                r += n
            elif op not in (5, 6):
                raise ValueError(f"Unsupported CIGAR operation {op} for {read.query_name}")
        check(q == len(seq) == len(qual) and r == read.reference_end and r <= self.length and
              len(result) == self.length, "Invalid CIGAR projection", read.query_name)
        full = tuple(x & self.valid for x in masks(result))
        obs = tuple(x & self.region for x in full)
        return obs, sum(full).bit_count(), ins, deletions

    def pack(self, bases, events=None):
        data = b"".join(m.to_bytes(self.width, "little") for m in bases)
        if events:
            data += json.dumps(sorted(events), separators=(",", ":")).encode()
        return data

    def unpack(self, data):
        n = self.width
        return tuple(int.from_bytes(data[j:j+n], "little") for j in range(0, 4*n, n))

    def observation(self, read_id, grade, data):
        suffix = data[4*self.width:]
        events = tuple(map(tuple, json.loads(suffix))) if suffix else ()
        return Observation(read_id, grade, self.unpack(data), events)


def validate_read(pair, cells, row, read):
    check(row is not None and read is not None, "BAM/metadata record count mismatch", pair.source)
    key, umi, grade = row["cell_key"], row["umi"], int(row["cell_match_grade"])
    check(key in cells and key == pair.sample + "_" + row["cell_barcode"] and
          cells[key]["cell_id"] == row["cell_id"] and row["sample"] == pair.sample and
          row["target"] == pair.target and row["library"] == pair.library and
          len(umi) == pair.umi_length and not set(umi) - set("ACGT") and grade in (1, 2),
          "Invalid metadata identity", row["read_key"])
    check(not (read.is_secondary or read.is_supplementary or read.is_unmapped) and
          read.get_tag("zk") == row["read_key"] and read.query_name == row["read_id"] and
          read.get_tag("zs") == pair.sample and read.get_tag("CB") == row["cell_barcode"] and
          read.get_tag("UR") == umi and read.get_tag("zg") == grade and read.reference_name == pair.target and
          read.cigarstring == row["cigar"] and read.reference_start == int(row["ref_start"]) and
          read.reference_end == int(row["ref_end"]) and read.query_length == int(row["read_length"]),
          "BAM/metadata mismatch", row["read_key"])
    return key, umi, grade


def ingest(db, pair, cells, projector, g1, keep_events=False):
    db.execute("""CREATE TABLE obs (
        cell TEXT, umi TEXT, id TEXT UNIQUE, grade INT, data BLOB, size INT, retained INT,
        PRIMARY KEY(cell,umi,id)) WITHOUT ROWID""")
    # Keep event fields stable even when a read contains several unordered indels.
    audit = Counter(eligible_INS=0, eligible_DEL=0, indel_ops_outside_bed=0) if keep_events else Counter()
    by_key = {}
    source = pair.source
    with pysam.AlignmentFile(source / "matched.bam", "rb", require_index=True) as bam:
        for row, read in zip_longest(rows(source / "read_metadata.tsv.gz"), bam):
            key, umi, grade = validate_read(pair, cells, row, read)
            include = grade == 1 or not g1
            events = set() if keep_events and include else None
            bases, measured, ins, dels = projector.project(read, events, audit)
            check(measured == int(row["callable_bases"]) and
                  sum(bases).bit_count() == int(row["effective_covered_bases"]),
                  "Projection coverage mismatch", row["read_key"])
            if events:
                for event in events:
                    audit["eligible_" + event[3]] += 1
            db.execute("INSERT INTO obs VALUES (?,?,?,?,?,?,?)",
                       (key, umi, row["read_key"], grade, projector.pack(bases, events) if include else None,
                        int(row["umi_size"]), int(row["used_for_reference"])))
            if key not in by_key:
                by_key[key] = Counter()
            counts = by_key[key]
            counts["reads"] += 1
            counts["exact"] += grade == 1
            counts["included"] += include
            if include:
                audit["insertion_ops"] += ins
                audit["deletion_ops"] += dels
                audit["indel_reads"] += int(ins + dels > 0)
                audit["reads_ignored_by_reference_estimation"] += row["used_for_reference"] == "0"
                audit["included_reads"] += 1
                audit["exact_reads"] += grade == 1
                audit["rescued_reads"] += grade == 2
            audit["input_reads"] += 1
    db.commit()
    for key, cell in cells.items():
        count = by_key.get(key, Counter())
        check(count["reads"] == int(cell["n_reads"]) and count["exact"] == int(cell["exact_reads"]) and
              count["reads"] - count["exact"] == int(cell["rescued_reads"]),
              "Cell totals disagree with matched.bam", key)
    return audit


def families(db, pair, cells, projector, limit, audit):
    """First pass is ordered by cell/UMI/read_key. Very deep groups are replayed from SQLite."""
    all_reads = db.execute("SELECT cell,umi,id,grade,data,size,retained FROM obs ORDER BY cell,umi,id")
    grouped = groupby(all_reads, key=lambda row: row[:2])
    by_cell, largest = Counter(), Counter()
    for current, expected in zip_longest(grouped, rows(pair.source / "umi_stats.tsv.gz")):
        check(current and expected, "UMI ledger length mismatch", pair.source)
        (key, umi), members = current
        check((pair.sample, pair.target, key, umi) ==
              (expected["sample"], expected["target"], expected["cell_key"], expected["umi"]),
              "UMI identity/order mismatch", key, umi)
        n = int(expected["n_reads"])
        retained = int(expected["used_for_reference"])
        check(retained in (0, 1), "Invalid reference-estimation flag", key, umi)
        by_cell[key] += 1
        largest[key] = max(largest[key], n)
        count = exact = included = 0

        def observations():
            nonlocal count, exact, included
            for _, _, read_id, grade, data, size, keep in members:
                check(size == n and keep == retained, "Read and UMI metadata disagree", read_id)
                count += 1
                exact += grade == 1
                if data is not None:
                    included += 1
                    yield projector.observation(read_id, grade, data)

        def replay_large(cell=key, molecule=umi):
            cursor = db.execute("SELECT id,grade,data FROM obs WHERE cell=? AND umi=? AND data IS NOT NULL ORDER BY id",
                                (cell, molecule))
            for read_id, grade, data in cursor:
                yield projector.observation(read_id, grade, data)

        if n <= limit:
            cache = list(observations())
            unit = raw_umi(umi, cache, projector.ref) if cache else None

            def replay(cache=cache):
                return iter(cache)
        else:
            unit = Unit(umi)
            for obs in observations():
                unit.add(obs, projector.ref)
            unit = unit.finish(projector.ref) if included else None
            replay = replay_large
            audit["disk_families"] += 1
        check(count == n and exact == int(expected["exact_reads"]) and
              count - exact == int(expected["rescued_reads"]), "Bad UMI ledger", key, umi)
        if unit is not None:
            audit["included_umis"] += 1
            yield key, unit, replay
    for key, cell in cells.items():
        check(int(cell["n_umis"]) == by_cell[key] and int(cell["max_umi_size"]) == largest[key],
              "Cell UMI total or largest UMI mismatch", key)


@contextmanager
def evidence(pair, raw, ref, cells, cfg):
    projector = Projector(raw, ref, pair.min_q)
    with tempfile.TemporaryDirectory(prefix="consensus-", dir=cfg["scratch_root"]) as work:
        db = sqlite3.connect(Path(work) / "families.sqlite")
        try:
            db.execute("PRAGMA journal_mode=OFF")
            db.execute("PRAGMA synchronous=OFF")
            db.execute("PRAGMA cache_size=-65536")
            audit = ingest(db, pair, cells, projector, cfg["match_grade"] == "G1", "previous" in methods(cfg))
            yield families(db, pair, cells, projector, cfg["family_memory_limit"], audit), audit
        finally:
            db.close()
