"""Shared single-reference and calibrated calling over graded SQLite evidence."""
from base64 import b64encode
from collections import Counter
from contextlib import ExitStack, closing
import csv
import gzip
from itertools import groupby
import json
import os
import sqlite3

from analysis_interval import compact, project
from haplotype import (Depth, Read, Reference, bits, call_cell, call_umi,
                       coverage_mask, ranges, validate)


PRODUCTS = ("read_evidence.tsv.gz", "umi_stats.tsv.gz", "umi_variants.tsv.gz",
            "cell_variants.tsv.gz", "cell_stats.tsv", "haplotypes.tsv.gz",
            "cell_consensus.aligned.tsv.gz", "cell_consensus.fasta.gz")
CACHE_READS = 4096


def check_schema(db):
    required = {"read_key", "cell_key", "umi", "coverage", "variants", "qualities", "grade"}
    if not required <= {r[1] for r in db.execute("PRAGMA table_info(evidence)")}:
        raise ValueError("Matched database lacks aligned qualities or grades. Rerun from CCS.")


class ReadGroup:
    """A replayable indexed group. Only small groups are kept in memory."""

    def __init__(self, db, key, umi, ref, recoder, source_interval):
        self.db, self.key, self.umi = db, key, umi
        self.ref, self.recoder, self.source_interval = ref, recoder, source_interval
        self.source_coverage = 0

    def __iter__(self):
        cursor = self.db.execute(
            "SELECT read_key,grade,coverage,variants,qualities FROM evidence "
            "INDEXED BY by_cell_umi WHERE cell_key=? AND umi=? ORDER BY read_key",
            (self.key, self.umi))
        for key, grade, cov, events, quality in cursor:
            if self.source_interval:
                self.source_coverage |= coverage_mask(project(cov, events, *self.source_interval)[0])
            cov, events = project(cov, events, self.ref.start + 1, self.ref.stop)
            if self.recoder:
                alleles, events = self.recoder.translate(self.recoder.covered_changes(cov), events)
            else:
                alleles = json.loads(events)
            yield Read.decode(self.ref, key, grade, cov, events, alleles, quality)


def positions(mask):
    if mask is None:
        return ""
    return compact([i + 1 for i in bits(mask)])


def fmt(value):
    return "" if value is None else format(value, ".10g")


def base(call, i, ref):
    if not (call.direct >> i) & 1:
        return "N"
    if (call.alt >> i) & 1:
        return "T" if ref.seq[i] == "C" else "A"
    return ref.seq[i]


class Outputs:
    def __init__(self, stack, out):
        def stream(name):
            path = out / (name + ".partial")
            if name.endswith(".gz"):
                return stack.enter_context(gzip.open(path, "wt", compresslevel=1, newline=""))
            return stack.enter_context(path.open("w", newline=""))

        def writer(name, fields):
            w = csv.writer(stream(name), delimiter="\t", lineterminator="\n")
            w.writerow(fields.split())
            return w.writerow

        self.raw = stream("read_evidence.tsv.gz")
        self.raw.write("read_key\tcell_key\tumi\tcoverage_0based\tvariants\tcell_match_grade\t"
                       "umi_cluster\tlineage_alt_positions\tmasked_0based\tquality_zlib_b64\n")
        self.us = writer("umi_stats.tsv.gz",
                         "cell_key umi n_reads grade1_reads grade2_reads is_singleton status "
                         "secondary_conflict n_clusters n_complete top_reads runner_reads "
                         "coverage_0based n_accepted_variants aligned_sequence cell_cluster "
                         "cell_witness_read rna_known_positions rna_high_positions")
        self.cs = writer("cell_stats.tsv",
                         "cell_key cell_id sample cell_barcode target n_reads n_umis n_singletons "
                         "n_eligible_umis n_conflicting_umis n_clusters n_complete best_umis runner_umis "
                         "multiple_supported rna_compatible_positions rna_resolved best_dna_alt_positions log_lr_gap "
                         "covered_bases covered_fraction resolved_bases resolved_fraction "
                         "n_accepted_variants status")
        self.haps = writer("haplotypes.tsv.gz",
                           "cell_key level umi cluster marker_positions rank support grade1_support "
                           "witness log_lr_vs_ref aligned_sequence")
        common = "cell_key umi pos ref alt n_cover n_support call "
        self.uv = writer("umi_variants.tsv.gz", common +
                         "top_cover top_support top_alt_weight top_total_weight")
        self.cv = writer("cell_variants.tsv.gz", common +
                         "joint_ref joint_alt high_ref high_alt unknown_background log_lr_alt")
        self.ca = writer("cell_consensus.aligned.tsv.gz",
                         "cell_key cell_id sample target status aligned_sequence")
        self.fa = stream("cell_consensus.fasta.gz")

    def read(self, key, umi, r, pattern):
        self.raw.write("\t".join((r.key, key, umi, r.coverage_text, r.variant_text,
                                  str(r.grade), positions(pattern),
                                  positions(r.alt), compact(list(ranges(r.covered & ~r.direct))),
                                  b64encode(r.quality).decode("ascii"))) + "\n")

    def details(self, key, call, ref, sites=None):
        level = "umi" if sites is None else "cell"
        umi = call.key if level == "umi" else ""
        panel = positions(call.markers)
        for rank, c in enumerate(call.clusters, 1):
            self.haps([key, level, umi, positions(c.pattern), panel, rank, c.n, c.exact,
                       c.witness, fmt(c.score) if level == "cell" else "",
                       ref.render(c.direct, c.alt)])
        for i in bits(call.tally.alt.any):
            fields = [key, umi, i + 1, ref.seq[i], "T" if ref.seq[i] == "C" else "A",
                      call.tally.direct.at(i), call.tally.alt.at(i), base(call, i, ref)]
            if level == "umi":
                top = call.best
                a, total = top.weights.get(i, (None, None)) if top else (None, None)
                self.uv([*fields, top.tally.direct.at(i) if top else 0,
                         top.tally.alt.at(i) if top else 0, fmt(a), fmt(total)])
            else:
                site = sites.get(i)
                data = [""] * 6
                if site:
                    background = [site.high_ref, site.high_alt, site.unknown]
                    if ref.seq[i] != "G" or not (call.tally.refs & (1 << i)):
                        background = [""] * 3
                    data = [site.n_ref, site.n_alt, *background, fmt(site.log_odds)]
                self.cv([*fields, *data])

    def cell(self, meta, target, ref, umis, cell, sites):
        key = meta["cell_key"]
        nr = sum(u.tally.n for u in umis)
        for u in umis:
            self.us([key, u.key, u.tally.n, u.exact, u.tally.n - u.exact,
                     int(u.tally.n == 1), u.status, int(u.conflict), len(u.clusters), u.complete,
                     u.best.n if u.best else 0, u.runner, compact(list(ranges(u.direct))),
                     u.alt.bit_count(), ref.render(u.direct, u.alt), positions(u.cell_pattern),
                     u.read_witness, positions(u.known), positions(u.high)])
        self.details(key, cell, ref, sites)
        covered, resolved = cell.covered.bit_count(), cell.direct.bit_count()
        self.cs([key, meta["cell_id"], meta["sample"], meta["cell_barcode"], target, nr,
                 len(umis), sum(u.tally.n == 1 for u in umis), sum(u.eligible for u in umis),
                 sum(u.conflict for u in umis), len(cell.clusters), cell.complete,
                 cell.best.n if cell.best else 0, cell.runner, int(cell.conflict), positions(cell.rna),
                 int(cell.rna_resolved), positions(cell.best.pattern if cell.best and cell.gap != 0 else None),
                 fmt(cell.gap),
                 covered, covered / ref.length, resolved, resolved / ref.length,
                 cell.alt.bit_count(), cell.status])
        if umis:
            seq = ref.render(cell.direct, cell.alt)
            self.ca([key, meta["cell_id"], meta["sample"], target, cell.status, seq])
            if cell.status == "pass":
                self.fa.write(f">{key} cell_id={meta['cell_id']} target={target} "
                              f"reads={nr} umis={len(umis)}\n{seq}\n")


def run_calls(out, database, cells, original, target, interval, params,
              recoders=None, source_interval=None, *, observe_umi=None):
    validate(params)
    refs = {}
    statuses = Counter()
    metrics = Counter(reads=0, grade1_reads=0, grade2_reads=0, umis=0,
                      joint_umis=0, secondary_conflicts=0, cells_with_rna_alternatives=0,
                      rna_resolved_pass=0)
    with ExitStack() as stack:
        db = stack.enter_context(closing(sqlite3.connect(
            database.as_uri() + "?mode=ro&immutable=1", uri=True)))
        check_schema(db)
        db.execute("PRAGMA cache_size=-131072")
        writer = Outputs(stack, out)
        cursor = db.execute("SELECT cell_key, umi, count(*) FROM evidence INDEXED BY by_cell_umi "
                            "GROUP BY cell_key, umi ORDER BY cell_key, umi")
        groups = groupby(cursor, key=lambda row: row[0])
        current = next(groups, None)
        empty = None
        for meta in cells:
            key, sample = meta["cell_key"], meta["sample"]
            recoder = recoders[sample] if recoders else None
            if sample not in refs:
                refs[sample] = Reference(original, recoder.new if recoder else original, interval)
            ref = refs[sample]
            sources, umis = {}, []
            budget = CACHE_READS
            original_mask = 0
            if current and current[0] == key:
                for _, umi, size in current[1]:
                    source = ReadGroup(db, key, umi, ref, recoder, source_interval)
                    if size <= budget:
                        sources[umi] = list(source)
                        budget -= size
                    else:
                        sources[umi] = source
                    depth = Depth()

                    def emit(r, h):
                        writer.read(key, umi, r, h)
                        if recoder:
                            depth.add(r.covered)

                    u = call_umi(umi, sources[umi], ref, params, emit)
                    if u.tally.n != size or u.complete > size:
                        raise ValueError(f"{key}/{umi}: inconsistent read count")
                    if observe_umi is not None:
                        observe_umi(sample, u)
                    if recoder:
                        original_mask |= source.source_coverage
                        recoder.observe(depth, u.tally)
                    writer.details(key, u, ref)
                    umis.append(u)
                    metrics["reads"] += size
                    metrics["grade1_reads"] += u.exact
                    metrics["grade2_reads"] += size - u.exact
                    metrics["umis"] += 1
                    metrics["umi_" + u.status] += 1
                    metrics["secondary_conflicts"] += u.conflict
                current = next(groups, None)
            if umis:
                cell, sites = call_cell(key, umis, sources.__getitem__, ref, params)
            else:
                # White lists can contain many cells without any aligned reads.
                if empty is None:
                    empty = call_cell("", [], sources.__getitem__, ref, params)
                cell, sites = empty
            if cell.complete != sum(u.cell_pattern is not None for u in umis):
                raise ValueError(f"{key}: duplicated or lost UMI support")
            if cell.status == "pass" and (cell.conflict or not cell.best
                    or cell.best.n < params["min_cell_umis"] or not cell.best.witness):
                raise ValueError(f"{key}: unsupported cell haplotype")
            if recoder:
                counts = (sum(u.tally.n for u in umis), len(umis),
                          sum(u.tally.n == 1 for u in umis), original_mask.bit_count())
                if counts != tuple(int(meta[k]) for k in
                                   ("n_reads", "n_umis", "n_singletons", "covered_bases")):
                    raise ValueError(f"{key}: source identity, depth or coverage drift")
                recoder.finish_cell()
            statuses[cell.status] += 1
            metrics["joint_umis"] += cell.complete
            metrics["cells_with_rna_alternatives"] += bool(cell.rna)
            metrics["rna_resolved_pass"] += cell.rna_resolved and cell.status == "pass"
            writer.cell(meta, target, ref, umis, cell, sites)
        if current is not None:
            raise ValueError(f"Unknown or out-of-order evidence cell: {current[0]}")
    for name in PRODUCTS:
        os.replace(out / (name + ".partial"), out / name)
    return statuses, metrics
