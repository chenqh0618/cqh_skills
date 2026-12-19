import zlib
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from barcode_core import cigar_evidence, load_whitelist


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


class EvidenceTests(unittest.TestCase):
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
        coverage, variants, quality = cigar_evidence(aln, "ACGTAAG", 20)
        self.assertEqual(coverage, [[0, 2], [3, 7]])
        self.assertEqual(list(zlib.decompress(quality)), [41, 41, 0, 41, 0, 0, 41])
        self.assertIn((2, "C", "CTT", "INS"), variants)
        self.assertIn((4, "TAA", "T", "DEL"), variants)


if __name__ == "__main__":
    unittest.main()
