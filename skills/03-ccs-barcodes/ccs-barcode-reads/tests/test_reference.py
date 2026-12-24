"""Independent truth sets for the read-weighted reference and UMI audit."""
from collections import Counter, defaultdict
from pathlib import Path
import random
import sys
import tempfile
import unittest

import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from records import rows, sample_dir
from sample_reference import site_rows, write_sites
from settings import DEFAULTS
from site_evidence import Counts, DNA, Projector, trim_cutoff


def read(seq, start=0, cigar=None, qualities=None):
    record = pysam.AlignedSegment()
    record.query_name = "example"
    record.query_sequence = seq
    record.query_qualities = qualities if qualities is not None else [20] * len(seq)
    record.reference_start = start
    record.cigarstring = cigar or str(len(seq)) + "M"
    return record


def observe(ref, records):
    projector = Projector(ref, 20)
    counts = Counts()
    sizes = Counter(group for group, _ in records)
    for group, record in records:
        counts.observe(group, sizes[group], *projector.project(record, True))
    return counts, projector


def config(ref, **changes):
    return dict(analysis_interval=[1, len(ref)], exclude_intervals=[], reference={"target": "test"},
                reference_estimation={**DEFAULTS["reference_estimation"], **changes})


def independent_reads(seqs, cells=3):
    return [((i % cells, i), read(seq)) for i, seq in enumerate(seqs)]


class ReferenceTest(unittest.TestCase):
    def test_trim_depth_groups_and_floor(self):
        for sizes, removed in (([], []), ([1]*30, []), ([5000]+[1]*8, []), ([5000]+[1]*9, [5000]),
                               ([9, 9]+[1]*18, [9, 9]), ([9, 8, 8]+[1]*17, [9]),
                               ([9, 9, 9]+[1]*17, [])):
            with self.subTest(sizes=sizes):
                cut, limit = trim_cutoff(sizes, .1)
                self.assertEqual([n for n in sizes if n >= cut], removed)
                self.assertEqual(limit, len(sizes)//10)
        self.assertEqual(trim_cutoff(range(1, 101), 0.29), (72, 29))

    def test_80_percent_99_umis_2_cells_thresholds(self):
        for n, alt, cells, outcome in ((100, 80, 3, "no_dominant_alt"), (100, 81, 3, "replaced"),
                                       (99, 99, 3, "low_umi_support"), (100, 99, 2, "low_cell_support"),
                                       (100, 100, 3, "replaced")):
            with self.subTest(n=n, alt=alt, cells=cells):
                evidence = observe("C", independent_reads(["A"]*alt + ["C"]*(n-alt), cells))
                site, = site_rows(config("C"), "A", "C", *evidence)
                self.assertEqual(site["reason"], outcome)
                self.assertEqual(site["sample_ref"], "A" if outcome == "replaced" else "C")
        site, = site_rows(config("C"), "A", "C", *observe("C", independent_reads(["A"]*50 + ["T"]*50)))
        self.assertEqual(site["reason"], "no_dominant_alt")

    def test_callable_includes_voting_ties_and_support_requires_alt(self):
        reads = [((i % 2, i), read("T" if i < 90 else "A")) for i in range(99)]
        reads += [((2, 100), read("A")), ((2, 100), read("C"))]
        site, = site_rows(config("A"), "A", "A", *observe("A", reads))
        self.assertEqual((site["callable_umis"], site["voting_umis"], site["callable_cells"],
                          site["cell_support_T"], site["reason"]), (100, 99, 3, 2, "low_cell_support"))

    def test_exact_coverage_boundary_no_coverage_and_technical_masks(self):
        ref = "ACGCT"
        records = independent_reads(["AAAAA"]*49 + ["AANAA"] + ["NNNAA"]*50)
        cfg = config(ref, min_callable_umis=1)
        result = list(site_rows(cfg, "A", ref, *observe(ref, records)))
        self.assertEqual([r["depth"] for r in result], [50, 50, 49, 100, 100])
        self.assertEqual([r["effective"] for r in result], [1, 1, 0, 1, 1])
        cfg.update(analysis_interval=[2, 5], exclude_intervals=[[4, 4]])
        result = list(site_rows(cfg, "A", ref, *observe(ref, records)))
        self.assertEqual([r["effective"] for r in result], [0, 1, 0, 0, 1])
        self.assertEqual([r["sample_ref"] for r in result], list("AAGCA"))
        empty = list(site_rows(cfg, "A", ref, *observe(ref, [])))
        self.assertTrue(all(r["coverage"] == "NA" and not r["effective"] for r in empty))

    def test_reference_scopes_and_bed(self):
        ref = "CCAGGT"
        with tempfile.TemporaryDirectory() as tmp:
            cfg = config(ref)
            cfg["output_dir"] = tmp
            dest = sample_dir(cfg, "one")
            dest.mkdir(parents=True)
            mask, stats = write_sites(cfg, "one", ref, *observe(ref, independent_reads(["TCNCAG"]*101)))
            self.assertEqual(mask, 0b110111)
            self.assertEqual((dest / "sample_reference.fasta").read_text(), ">test\nTCACAG\n")
            self.assertEqual((dest / "raw_reference.fasta").read_text(), ">test\nCCAGGT\n")
            self.assertEqual((dest / "effective_regions.bed").read_text(), "test\t0\t2\ntest\t3\t6\n")
            self.assertEqual([(r["pos"], r["lineage_direction"]) for r in rows(dest / "lineage_sites.tsv")],
                             [("2", "C>T"), ("4", "C>T"), ("6", "G>A")])
            self.assertEqual(stats["substitutions"], 4)

    def test_projection_indels_n_and_low_quality(self):
        # Alignment starts at reference position 2. C is a left anchor for an insertion,
        # G at position 3 has Q19. Position 4 (T) anchors a deletion of positions 5-6.
        aln = read("ACGGTNA", 1, "1S1=1I1X1M2D1M1S", [20, 20, 20, 19, 20, 20, 20])
        ref = "ACGTACGT"
        counts, projector = observe(ref, [(("x", "one"), aln)])
        sites = list(site_rows(config(ref), "x", ref, counts, projector))
        self.assertEqual([s["depth"] for s in sites], [0, 1, 0, 1, 0, 0, 0, 0])
        self.assertEqual([s["pos"] for s in sites if s["deleted_reads"]], [5, 6])
        self.assertEqual([s["pos"] for s in sites if s["ins_anchor_reads"]], [2])
        self.assertEqual(Projector("NCA", 20).project(read("ACT"), True)[0], 0b011)
        self.assertEqual(Projector("ACA", 20).project(read("AT", 0, "1M1N1M"), True)[0], 0b101)

    def test_discordance_is_audit_only(self):
        records = [(("X", 0), read("G"))]*100 + [(("Y", 1), read("T")), (("Z", 2), read("T"))]
        cfg = config("A", min_callable_umis=3, min_alt_cells=1)
        site, = site_rows(cfg, "A", "A", *observe("A", records))
        self.assertEqual((site["sample_ref"], site["umi_alt"], site["discordant"]), ("G", "", 1))
        self.assertEqual(site["umi_fraction_G"], 1/3)

    def test_binary_counts_against_scalar_votes_with_interleaved_groups(self):
        rng = random.Random(412)
        ref = "ACTG" * 19
        sequences = []
        for n in range(60):
            for _ in range(rng.choice([1, 2, 3, 7, 8, 9, 33])):
                sequences.append(((n % 10, n // 10), "".join(rng.choices("ACGTN", k=len(ref)))))
        rng.shuffle(sequences)
        counts, _ = observe(ref, [(key, read(seq)) for key, seq in sequences])
        columns = dict(counts.columns(len(ref)))
        for i in range(len(ref)):
            by_umi, by_cell = defaultdict(Counter), defaultdict(set)
            for key, sequence in sequences:
                b = sequence[i]
                if b in DNA:
                    by_umi[key][b] += 1
                    by_cell[key[0]].add(b)
            self.assertEqual(columns["callable_umis"][i], len(by_umi))
            self.assertEqual(columns["callable_cells"][i], len(by_cell))
            for b in DNA:
                self.assertEqual(columns["reads_" + b][i], sum(v[b] for v in by_umi.values()))
                self.assertEqual(columns["umi_support_" + b][i], sum(b in v for v in by_umi.values()))
                self.assertEqual(columns["cell_support_" + b][i], sum(b in v for v in by_cell.values()))
                self.assertEqual(columns["umi_votes_" + b][i], sum(v[b]*2 > v.total() for v in by_umi.values()))
