"""Regression cases for the cell evidence adapter and the executable workflow."""
import csv
import gzip
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ENTRY = Path(__file__).resolve().parents[1] / "scripts/run_phylogeny.py"


def tsv(path, fields, rows):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


class CellEvidence(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.base = Path(self.scratch.name)
        self.inputs = self.base / "in"
        self.inputs.mkdir()
        self.cfg = {"format": "ccs-cell-barcode", "input_dir": "in", "reference": "ref.fa",
                    "target": "HMF", "sample": "S", "output_dir": "out"}

    def data(self, reference, cells, events):
        (self.base / "ref.fa").write_text(f">HMF\n{reference}\n")
        tsv(self.inputs / "cell_stats.tsv", "cell_key sample status",
            [(cell, sample, status) for cell, sample, status, _ in cells])
        tsv(self.inputs / "cell_consensus.aligned.tsv.gz", "cell_key sample target status aligned_sequence",
            [(cell, sample, "HMF", status, seq) for cell, sample, status, seq in cells if seq])
        tsv(self.inputs / "cell_variants.tsv.gz", "cell_key pos ref alt type accepted conflict", events)

    def small(self):
        cells = [("S_a", "S", "pass", "TACCCC"), ("S_b", "S", "pass", "TNTCCC"),
                 ("S_c", "S", "pass", "T-CCCC"), ("S_d", "S", "pass", "TGCTCC"),
                 ("S_e", "S", "pass", "CGCCCC"), ("S_f", "S", "pass", "NGCCCC"),
                 ("S_conflict", "S", "ambiguous", "CGCCNC"), ("S_low", "S", "low_coverage", "NGCNNN"),
                 ("S_no", "S", "no_matched_reads", ""), ("X_a", "X", "pass", "CGCCTC")]
        events = [(c, 1, "C", "T", "SNV", True, False) for c in ("S_a", "S_b", "S_c", "S_d")]
        events += [("S_a", 2, "G", "A", "SNV", True, False), ("S_b", 3, "C", "T", "SNV", True, False),
                   ("S_a", 3, "C", "T", "SNV", False, False), ("S_d", 4, "C", "T", "SNV", True, False),
                   ("S_conflict", 5, "C", "T", "SNV", True, True), ("X_a", 5, "C", "T", "SNV", True, False)]
        self.data("CGCCCC", cells, events)

    def invoke(self, *args, expect=0):
        path = self.base / "run.json"
        path.write_text(json.dumps(self.cfg))
        proc = subprocess.run([sys.executable, "-B", ENTRY, "--config", path, *args],
                              capture_output=True, text=True)
        self.assertEqual(proc.returncode, expect, proc.stdout + proc.stderr)
        out = self.base / self.cfg["output_dir"]
        return out, json.loads((out / "run.json").read_text())

    def test_native_evidence_and_frequency_boundary(self):
        self.small()
        out, result = self.invoke("--prepare-only")
        self.assertEqual(result["cells"]["eligible"], 6)
        self.assertEqual(result["sites"]["sample_matrix"], 4)
        self.assertEqual((out / "filtered_matrix_for_tree.tsv").read_text().splitlines(), [
            "cell\t2:G>A\t3:C>T\t4:C>T", "S_a\t1\t0\t0", "S_b\tNA\t1\t0",
            "S_c\tNA\t0\t0", "S_d\t0\t0\t1", "S_e\t0\t0\t0", "S_f\t0\t0\t0"])
        self.assertIn(">S_b\n?10\n", (out / "alignment.fasta").read_text())

    def test_subset_before_frequency_and_zero_matches(self):
        self.small()
        self.cfg["cells"] = "cells.txt"
        (self.base / "cells.txt").write_text("S_a\nS_b\nS_e\nX_a\n")
        out, result = self.invoke("--prepare-only")
        self.assertEqual(result["cells"]["selected"], 3)
        self.assertEqual((out / "unmatched_cells.txt").read_text(), "X_a\n")
        self.assertEqual((out / "filtered_matrix_for_tree.tsv").read_text().splitlines()[0],
                         "cell\t1:C>T\t2:G>A\t3:C>T")
        (self.base / "cells.txt").write_text("X_a\n")
        self.cfg["output_dir"] = "empty"
        out, result = self.invoke()
        self.assertEqual(result["status"], "skipped")
        self.assertEqual(result["methods"]["ml"]["reason"], "No eligible cells matched")
        self.assertFalse(list(out.rglob("*.nwk")))

    def test_empty_sites_and_insufficient_cells(self):
        self.small()
        self.cfg.update(cells="cells.txt")
        (self.base / "cells.txt").write_text("S_e\nS_f\n")
        _, result = self.invoke()
        self.assertEqual(result["methods"]["nj"]["reason"], "No sites retained")
        self.cfg["output_dir"] = "two"
        (self.base / "cells.txt").write_text("S_a\nS_b\n")
        _, result = self.invoke()
        self.assertIn("three cells", result["methods"]["ml"]["reason"])

    def test_legacy_coverage_and_deletion(self):
        self.cfg["format"] = "archive-v3"
        (self.base / "ref.fa").write_text(">HMF\nCGCCCC\n")
        cells = [("a", "TACCCC", 0, 6), ("b", "-GCCCC", 0, 6), ("c", ".GCCCC", 1, 6),
                 ("d", ".G....", 0, 6), ("e", "TGCCCC", 0, 2)]
        tsv(self.inputs / "cell_stats.tsv", "cell status cov_start cov_end",
            [(cell, "flag", start, end) for cell, _, start, end in cells])
        tsv(self.inputs / "cell_consensus.tsv.gz", "cell seq", [(c, s) for c, s, _, _ in cells])
        tsv(self.inputs / "cell_variants.tsv.gz", "cell pos ref alt type",
            [("a", 1, "C", "T", "SNV"), ("a", 2, "G", "A", "SNV")])
        out, result = self.invoke("--prepare-only")
        self.assertEqual(result["cells"]["eligible"], 3)
        self.assertEqual((out / "filtered_matrix_for_tree.tsv").read_text().splitlines(), [
            "cell\t1:C>T\t2:G>A", "a\t1\t1", "b\t0\t0", "c\tNA\t0"])

    def test_inconsistent_reference_records_failure(self):
        self.small()
        (self.base / "ref.fa").write_text(">HMF\nGGCCCC\n")
        out, result = self.invoke(expect=1)
        self.assertIn("reference", result["error"])
        self.assertFalse((out / "alignment.fasta").exists())

    @unittest.skipUnless(os.environ.get("CCS_PHYLO_TEST_TREES") == "1", "requires R and IQ-TREE")
    def test_three_engines(self):
        randomizer = random.Random(17)
        names = ["REF", "cell_tip_1", "cell with space"] + [f"S_{i}" for i in range(13)]
        cells, events = [], []
        n_sites = 120
        reference = "CG" * (n_sites // 2)
        groups = [set(randomizer.sample(range(len(names)), randomizer.randrange(2, 10)))
                  for _ in range(n_sites)]
        for i, cell in enumerate(names):
            seq = list(reference)
            for j, group in enumerate(groups):
                if i in group:
                    seq[j] = "T" if reference[j] == "C" else "A"
                    events.append((cell, j + 1, reference[j], seq[j], "SNV", True, False))
            cells.append((cell, "S", "pass", "".join(seq)))
        self.data(reference, cells, events)
        self.cfg.update(methods=["nj", "ml", "mp"], n_bootstrap=5)
        out, result = self.invoke()
        self.assertEqual(result["status"], "complete", result)
        with (out / "tips.tsv").open() as handle:
            tips = {r["cell"]: r["tip"] for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(set(tips), set(names))
        expected = set(tips.values()) | {"REF"}
        self.assertEqual(len(expected), len(names) + 1)
        for method in self.cfg["methods"]:
            self.assertTrue((out / method / f"tree_{method}.pdf").is_file())
            nwk = (out / method / f"tree_{method}.nwk").read_text()
            leaves = re.findall(r"[(,]([A-Za-z0-9_.-]+)(?=[:,)])", nwk)
            self.assertCountEqual(leaves, expected)
            self.assertTrue(result["methods"][method]["versions"])
        self.assertTrue((out / "ml/tree_ml.treefile").is_file())


if __name__ == "__main__":
    unittest.main()
