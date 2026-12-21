"""Lossless cluster membership, consensus, and post-call site annotations."""
from base64 import b64encode
from collections import Counter
from contextlib import ExitStack, closing
import csv
import gzip
from itertools import groupby
import os
import sqlite3

from analysis_interval import compact
from cluster_vote import ZERO, cluster_cell, cluster_umi, marker_string, validate
from consensus_io import CACHE_READS, ReadGroup, check_schema, positions
from haplotype import Reference, ranges
from molecular import DNA, bits, passes
from site_flags import SiteCounts, validate as validate_sites


PRODUCTS = ("read_evidence.tsv.gz", "umi_stats.tsv.gz", "umi_clusters.tsv.gz",
            "cell_clusters.tsv.gz", "cell_stats.tsv", "cell_consensus.aligned.tsv.gz",
            "cell_consensus.fasta.gz", "cell_consensus.supported.fasta.gz",
            "cell_variants.tsv.gz", "sample_sites.tsv.gz")


def snvs(ref, masks):
    return sum(a & ~b for a, b in zip(masks, ref.masks))


def directional(ref, masks):
    return (masks[0] & ref.masks[2]) | (masks[3] & ref.masks[1])


def fraction(n, denominator):
    return n / denominator if denominator else ""


class Outputs:
    def __init__(self, stack, out):
        def stream(name):
            path = out / (name + ".partial")
            if name.endswith(".gz"):
                return stack.enter_context(gzip.open(path, "wt", compresslevel=2, newline=""))
            return stack.enter_context(path.open("w", newline=""))

        def writer(name, header):
            w = csv.writer(stream(name), delimiter="\t", lineterminator="\n")
            w.writerow(header.split())
            return w.writerow

        self.evidence = stream("read_evidence.tsv.gz")
        self.evidence.write("read_key\tcell_key\tumi\tcoverage_0based\tvariants\tcell_match_grade\t"
                            "umi_cluster\tlineage_alt_positions\tmasked_0based\tquality_zlib_b64\ttag_length\n")
        self.umi = writer("umi_stats.tsv.gz",
                          "cell_key umi n_reads grade1_reads grade2_reads full_grade1_reads "
                          "n_clusters largest_reads runner_reads marker_positions")
        self.uc = writer("umi_clusters.tsv.gz",
                         "cell_key umi umi_cluster n_reads grade1_reads grade2_reads full_grade1_reads "
                         "marker_bases resolved_bases cell_cluster example_read aligned_sequence")
        self.cc = writer("cell_clusters.tsv.gz",
                         "cell_key cell_cluster n_consensuses n_reads n_umis grade1_reads full_grade1_reads "
                         "consensus_fraction raw_fraction marker_bases resolved_bases unique_largest selected "
                         "aligned_sequence")
        self.stats = writer("cell_stats.tsv",
                            "cell_key cell_id sample cell_barcode target n_reads n_umis n_singletons "
                            "grade1_reads grade2_reads full_grade1_reads n_multi_cluster_umis n_consensuses "
                            "n_clusters top_consensuses runner_consensuses top_reads top_umis top_grade1_reads "
                            "top_full_grade1_reads top_max_umi_reads top_max_umi_consensuses raw_fraction "
                            "consensus_fraction tied_largest marker_positions resolved_bases resolved_fraction "
                            "status coverage_pass supported_bases supported_pass n_accepted_variants "
                            "n_directional n_supported_variants n_supported_directional")
        self.aligned = writer("cell_consensus.aligned.tsv.gz",
                              "cell_key cell_id sample target status aligned_sequence supported_sequence")
        self.variants = writer("cell_variants.tsv.gz",
                               "cell_key sample target pos ref alt directional review n_cover n_support "
                               "n_distinct_umi_cover n_distinct_umi_support supported")
        self.fa = stream("cell_consensus.fasta.gz")
        self.strong = stream("cell_consensus.supported.fasta.gz")
        self.sites = stream("sample_sites.tsv.gz")

    def read(self, key, umi, r, cid):
        self.evidence.write("\t".join((r.key, key, umi, r.coverage_text, r.variant_text, str(r.grade),
                            str(cid), positions(r.alt), compact(list(ranges(r.covered & ~r.direct))),
                            b64encode(r.quality).decode("ascii"), str(r.tag_length))) + "\n")

    def cell(self, meta, target, ref, entries, call, params, review):
        key = meta["cell_key"]
        total = Counter()
        for umi, group in groupby(entries, key=lambda c: c.umi):
            clusters = list(group)
            sizes = sorted((c.raw for c in clusters), reverse=True)
            grade1 = sum(c.grade1 for c in clusters)
            trusted = sum(c.trusted for c in clusters)
            n = sum(sizes)
            total.update(umis=1, reads=n, grade1_reads=grade1, grade2_reads=n-grade1,
                         full_grade1_reads=trusted, singletons=int(n == 1),
                         multi_cluster_umis=int(len(sizes) > 1))
            self.umi([key, umi, n, grade1, n-grade1, trusted, len(sizes), sizes[0],
                      sizes[1] if len(sizes) > 1 else 0, positions(clusters[0].markers)])
            for c in clusters:
                self.uc([key, umi, c.index, c.raw, c.grade1, c.raw-c.grade1, c.trusted,
                         marker_string(c.pattern, c.markers), sum(c.bases).bit_count(), c.cell_cluster,
                         c.witness, ref.observed(c.bases)])
        if (total["reads"] != call.n_raw or sum(g.raw for g in call.clusters) != call.n_raw
                or sum(g.size for g in call.clusters) != call.n_consensuses
                or any(c.cell_cluster == 0 for c in entries)):
            raise ValueError(f"Lost members in {key}")
        accepted = call.status == "pass"
        winner = None if call.tie else call.top
        for index, g in enumerate(call.clusters, 1):
            self.cc([key, index, g.size, g.raw, g.distinct, g.grade1, g.trusted,
                     g.size/call.n_consensuses, g.raw/call.n_raw, marker_string(g.pattern, call.markers),
                     sum(g.bases).bit_count(), int(g is winner), int(accepted and g is winner),
                     ref.observed(g.bases)])
        sizes = Counter()
        multiplicity = Counter()
        if winner:
            for c in winner.members:
                sizes[c.umi] += c.raw
                multiplicity[c.umi] += 1
        strong = call.supported_pass
        covered = accepted and passes(call.resolved, ref.length, params["min_covered_frac"])
        n_supported = sum(call.supported).bit_count()
        top_size = call.top.size if call.top else 0
        runner_size = call.clusters[1].size if len(call.clusters) > 1 else 0
        usable = winner.bases if accepted else ZERO
        supported = call.supported if strong else ZERO
        variants = snvs(ref, usable)
        direct = directional(ref, usable)
        self.stats([key, meta["cell_id"], meta["sample"], meta["cell_barcode"], target,
                    call.n_raw, total["umis"], total["singletons"], total["grade1_reads"],
                    total["grade2_reads"], total["full_grade1_reads"], total["multi_cluster_umis"],
                    call.n_consensuses, len(call.clusters), top_size, runner_size,
                    winner.raw if winner else "", len(sizes) if winner else "",
                    winner.grade1 if winner else "", winner.trusted if winner else "",
                    max(sizes.values(), default=""), max(multiplicity.values(), default=""),
                    winner.raw/call.n_raw if winner else "", fraction(top_size, call.n_consensuses),
                    int(call.tie), positions(call.markers), call.resolved, call.resolved/ref.length,
                    call.status, int(covered), n_supported, int(strong), variants.bit_count(),
                    direct.bit_count(), snvs(ref, supported).bit_count(), directional(ref, supported).bit_count()])
        if entries:
            seq, strict = ref.observed(usable), ref.observed(supported)
            self.aligned([key, meta["cell_id"], meta["sample"], target, call.status, seq, strict])
            if accepted:
                header = (f">{key} cell_id={meta['cell_id']} target={target} "
                          f"raw={winner.raw}/{call.n_raw} consensus={winner.size}/{call.n_consensuses} "
                          f"distinct_umis={winner.distinct}\n")
                self.fa.write(header+seq+"\n")
                if strong:
                    self.strong.write(header+strict+"\n")
                for i in bits(variants):
                    j = DNA.index(seq[i])
                    self.variants([key, meta["sample"], target, i+1, ref.seq[i], seq[i],
                                   (direct >> i) & 1, int(i+1 in review), winner.votes.total.at(i),
                                   winner.votes.depths[j].at(i), call.independent.total.at(i),
                                   call.independent.depths[j].at(i), int(strict[i] != "N")])
        total.update(umi_clusters=call.n_consensuses, cell_clusters=len(call.clusters),
                     supported_pass=int(strong), coverage_pass=int(covered),
                     accepted_snvs=variants.bit_count(), directional_snvs=direct.bit_count(),
                     supported_snvs=snvs(ref, supported).bit_count(),
                     supported_directional_snvs=directional(ref, supported).bit_count())
        return total


def run_cluster_calls(out, database, cells, original, target, interval, params, flags, review, min_bq=20):
    """Process cells in whitelist order. Only small read groups are cached."""
    validate(params)
    validate_sites(flags)
    ref = Reference(original, original, interval, min_bq)
    counts, metrics = Counter(), Counter()
    site_counts = {}
    with ExitStack() as stack:
        db = stack.enter_context(closing(sqlite3.connect(
            database.as_uri() + "?mode=ro&immutable=1", uri=True)))
        if not check_schema(db):
            raise ValueError("Missing sample tag lengths in the matched read evidence")
        db.execute("PRAGMA cache_size=-262144")
        writer = Outputs(stack, out)
        cursor = db.execute("SELECT cell_key, umi, count(*) FROM evidence INDEXED BY by_cell_umi "
                            "GROUP BY cell_key, umi ORDER BY cell_key, umi")
        groups = groupby(cursor, key=lambda row: row[0])
        current = next(groups, None)
        previous = None
        for meta in cells:
            key, sample = meta["cell_key"], meta["sample"]
            if previous is not None and key <= previous:
                raise ValueError("Duplicate or unsorted whitelist cell")
            previous = key
            entries = []
            if current and current[0] == key:
                for _, umi, size in current[1]:
                    source = ReadGroup(db, key, umi, ref, None, None, has_tags=True)
                    reads = list(source) if size <= CACHE_READS else source
                    result = cluster_umi(umi, reads, ref, params,
                                         lambda r, cid: writer.read(key, umi, r, cid))
                    if sum(c.raw for c in result) != size:
                        raise ValueError(f"Unaccounted read at {key}/{umi}")
                    entries.extend(result)
                current = next(groups, None)
            call = cluster_cell(entries, ref, params)
            counts[call.status] += 1
            metrics.update(writer.cell(meta, target, ref, entries, call, params, review))
            if sample not in site_counts:
                site_counts[sample] = SiteCounts()
            site_counts[sample].observe(call)
        if current is not None:
            raise ValueError(f"Unrecognized evidence cell: {current[0]}")
        sw = None
        for sample in sorted(site_counts):
            for row in site_counts[sample].rows(sample, target, ref, flags, review):
                if sw is None:
                    sw = csv.DictWriter(writer.sites, list(row), delimiter="\t", lineterminator="\n")
                    sw.writeheader()
                sw.writerow(row)
                if row["local_flag"] == "background_alt":
                    metrics[row["tier"]+"_background_sites"] += 1
    for name in PRODUCTS:
        os.replace(out / (name + ".partial"), out / name)
    return counts, metrics


def verify_summary(out, cfg, groups, reference_length):
    """Check winner denominators, whitelist totals and the supported FASTA independently."""
    p = cfg["consensus"]
    minimum = p["min_covered_frac"]
    start, stop = cfg["analysis_interval"]
    length = stop - start + 1
    totals = Counter()
    if (out / "sample_reference").exists():
        raise ValueError("Cluster calls cannot have a sample reference")
    with (out/"cell_stats.tsv").open() as f, gzip.open(out/"cell_consensus.supported.fasta.gz", "rt") as fa:
        for row in csv.DictReader(f, delimiter="\t"):
            nr, nu, nc, top, runner, resolved, supported = (int(row[k]) for k in (
                "n_reads", "n_umis", "n_consensuses", "top_consensuses",
                "runner_consensuses", "resolved_bases", "supported_bases"))
            if not 0 <= runner <= top <= nc <= nr or not nu <= nc or not 0 <= supported <= resolved <= length:
                raise ValueError(f"Invalid cluster counts: {row['cell_key']}")
            if not nr:
                expected = "no_matched_reads"
            elif top == runner:
                expected = "tied_largest"
            elif not resolved:
                expected = "no_call"
            elif int(row["top_reads"]) < p["min_raw_reads"]:
                expected = "low_raw_reads"
            else:
                x = passes(int(row["top_reads"]), nr, p["min_raw_fraction"])
                y = passes(top, nc, p["min_consensus_fraction"])
                expected = {(True, True): "pass", (True, False): "low_consensus_fraction",
                            (False, True): "low_raw_fraction", (False, False): "low_both_fractions"}[x, y]
            strong = expected == "pass" and passes(supported, length, minimum)
            if row["status"] != expected or int(row["supported_pass"]) != strong:
                raise ValueError(f"Inconsistent largest-cluster decision: {row['cell_key']}")
            totals.update(umi_clusters=nc, cell_clusters=int(row["n_clusters"]),
                          multi_cluster_umis=int(row["n_multi_cluster_umis"]), supported_pass=int(strong),
                          accepted_snvs=int(row["n_accepted_variants"]), supported_snvs=int(row["n_supported_variants"]))
            if strong:
                header, seq = fa.readline().split(), fa.readline().strip()
                if (not header or header[0] != ">" + row["cell_key"] or len(seq) != reference_length
                        or set(seq)-set("ACGTN") or reference_length-seq.count("N") != supported
                        or int(row["top_umis"]) < p["min_distinct_umis"]):
                    raise ValueError("Supported FASTA disagrees with cell evidence")
        if fa.readline() or any(groups["consensus"].get(k, 0) != n for k, n in totals.items()):
            raise ValueError("Supported FASTA or all-cluster accounting mismatch")
