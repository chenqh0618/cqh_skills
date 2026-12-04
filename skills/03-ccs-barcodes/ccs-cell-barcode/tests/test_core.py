import copy
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from barcode_core import (build_consensus, cigar_evidence, extract_identity, load_whitelist,
                          reverse_complement, select_sample, vote)
from ccs_cell_barcode import DEFAULTS


class IdentityTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "whitelist.tsv"
        self.bc = "ACCCTCACAGGTGTTT"

    def test_sample_scope_and_original_id(self):
        self.path.write_text(f"Ctrl6_{self.bc}-1\nCS6_{self.bc}-1\n")
        whitelist = load_whitelist(self.path, 16, {"Ctrl6", "CS6"})
        self.assertEqual(len(whitelist), 2)
        self.assertEqual(whitelist[("Ctrl6", self.bc)]["cell_id"], f"Ctrl6_{self.bc}-1")

    def test_bare_barcode_needs_sample(self):
        self.path.write_text(self.bc + "-1\n")
        with self.assertRaises(ValueError):
            load_whitelist(self.path, 16, {"A", "B"})
        self.assertIn(("A", self.bc), load_whitelist(self.path, 16, {"A"}))

    def test_different_gem_suffix_not_silently_merged(self):
        self.path.write_text(f"A_{self.bc}-1\nA_{self.bc}-2\n")
        with self.assertRaises(ValueError):
            load_whitelist(self.path, 16, {"A"})

    def test_sample_name_with_underscore(self):
        self.path.write_text(f"my_sample_6_{self.bc}-1\n")
        self.assertIn(("my_sample_6", self.bc), load_whitelist(self.path, 16, {"my_sample_6"}))

    def test_exact_match_rc_and_wrong_sample(self):
        self.path.write_text(f"A_{self.bc}-1\n")
        whitelist = load_whitelist(self.path, 16, {"A", "B"})
        layout = DEFAULTS["layout"]
        seq = "C" * 30 + "ACGTACGTACGT" + reverse_complement(self.bc) + layout["tail_adapter"]
        hit = {"RefStart": 58, "RefEnd": len(seq), "Strand": "+", "MapQual": 60}
        identity, reason = extract_identity(seq, [hit], layout, whitelist, "A", 5)
        self.assertEqual(reason, "matched")
        self.assertEqual(identity["cell_barcode"], self.bc)
        self.assertEqual(identity["umi"], "ACGTACGTACGT")
        self.assertEqual(extract_identity(seq, [hit], layout, whitelist, "B", 5)[1], "not_in_sample_whitelist")
        changed = seq[:42] + ("A" if seq[42] != "A" else "T") + seq[43:]
        self.assertEqual(extract_identity(changed, [hit], layout, whitelist, "A", 5)[1], "not_in_sample_whitelist")
        extra = {**hit, "RefStart": 80, "RefEnd": 113}
        self.assertEqual(extract_identity(seq, [hit, extra], layout, whitelist, "A", 5)[1], "multiple_tail_adapters")

    def test_sample_tie_and_strict_threshold(self):
        a = {"Query": "A", "MapQual": 60, "RefStart": 0, "Strand": "+"}
        b = {**a, "Query": "B"}
        self.assertEqual(select_sample([a, b], 50)[1], "ambiguous_sample")
        self.assertEqual(select_sample([{**a, "MapQual": 50}], 50)[1], "low_sample_score")
        self.assertEqual(select_sample([{**a, "Strand": "-"}], 50)[1], "reverse_sample_tag")
        self.assertEqual(select_sample([a, {**b, "RefStart": 1}], 50)[0], "A")


class ConsensusTests(unittest.TestCase):
    def setUp(self):
        self.params = copy.deepcopy(DEFAULTS["consensus"])
        self.v = (2, "C", "T", "SNV")

    def item(self, variants=(), n_reads=1, coverage=None):
        return {"variants": list(variants), "n_reads": n_reads,
                "coverage": [[0, 10]] if coverage is None else coverage}

    def test_weighted_not_raw_fraction(self):
        evidence = [self.item([self.v])] + [self.item()] * 20
        accepted, details = vote(evidence, self.params)
        self.assertIn(self.v, accepted)
        self.assertAlmostEqual(details[0]["weighted_fraction"], 1 / 3)
        self.params["lineage_weight"] = 1
        self.assertNotIn(self.v, vote(evidence, self.params)[0])

    def test_cell_strong_boundary(self):
        self.assertFalse(vote([self.item([self.v], 3)], self.params, True)[0])
        self.assertEqual(vote([self.item([self.v], 4)], self.params, True)[0], [self.v])

    def test_three_singletons_and_uncovered_excluded(self):
        evidence = [self.item([self.v])] * 3 + [self.item(coverage=[])] * 100
        accepted, details = vote(evidence, self.params, True)
        self.assertEqual(accepted, [self.v])
        self.assertEqual(details[0]["n_cover"], 3)
        self.assertFalse(vote(evidence[:2], self.params, True)[0])

    def test_other_variant_threshold_boundary(self):
        v = (3, "G", "C", "SNV")
        self.assertEqual(vote([self.item([v])] * 7 + [self.item()] * 3, self.params)[0], [v])
        self.assertFalse(vote([self.item([v])] * 6 + [self.item()] * 4, self.params)[0])

    def test_insertion_deletion_and_uncovered(self):
        reference = "ACGTTACG"
        variants = [(2, "C", "CTT", "INS"), (5, "TAC", "T", "DEL")]
        aligned, molecule, conflicts, _ = build_consensus(reference, [[1, 8]], variants)
        self.assertEqual(aligned, "NCGTT--G")
        self.assertEqual(molecule, "NCTTGTTG")
        self.assertFalse(conflicts)

    def test_conflicting_alleles_not_last_writer(self):
        variants = [(2, "C", "T", "SNV"), (2, "C", "A", "SNV")]
        aligned, molecule, conflicts, _ = build_consensus("ACGT", [[0, 4]], variants)
        self.assertEqual(aligned, "ANGT")
        self.assertEqual(len(conflicts), 2)
        self.assertEqual(build_consensus("ACGT", [[0, 4]], list(reversed(variants)))[0], aligned)

    def test_overlapping_indel_conflict(self):
        variants = [(2, "CGT", "C", "DEL"), (3, "G", "GA", "INS")]
        self.assertEqual(len(build_consensus("ACGT", [[0, 4]], variants)[2]), 2)

    def test_same_anchor_snv_and_insertion_compatible(self):
        variants = [(2, "C", "T", "SNV"), (2, "C", "CAA", "INS")]
        _, molecule, conflicts, _ = build_consensus("ACGT", [[0, 4]], variants)
        self.assertEqual(molecule, "ATAAGT")
        self.assertFalse(conflicts)

    def test_cigar_quality_and_indel_evidence(self):
        try:
            import pysam
        except ImportError:
            self.skipTest("pysam unavailable")
        aln = pysam.AlignedSegment()
        aln.query_name = "read1"
        aln.query_sequence = "ACTTGTG"
        aln.query_qualities = [40, 40, 40, 40, 5, 40, 40]
        aln.reference_start = 0
        aln.cigartuples = [(0, 2), (1, 2), (0, 2), (2, 2), (0, 1)]
        coverage, variants = cigar_evidence(aln, "ACGTAAG", 20)
        self.assertEqual(coverage, [[0, 2], [3, 7]])
        self.assertIn((2, "C", "CTT", "INS"), variants)
        self.assertIn((4, "TAA", "T", "DEL"), variants)


if __name__ == "__main__":
    unittest.main()
