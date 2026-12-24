"""Built-in HMF read structures, original coordinates and tag-to-sample bindings."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from hmf import BUNDLE, design_summary, profile
from sample_assignment import SampleMatcher
from settings import load_config, inspect_inputs, signature


EXPECTED = {
    "hmf9": (70, "CATCGGCGATCGTGCCAAGGC", "e19b657d21e33a131b9d7000cf14d2662554619cda44d81820d35ff23d82c2da"),
    "hmf10": (71, "ATCGCCGCCCAGACTGTTGC", "32f0bd68e67594e4d2e14458a8eb4bc3862c8809e1070830ac1c26750600431c"),
}


class HMFDesignTests(unittest.TestCase):
    def test_show_preset_needs_only_python_and_original_fasta(self):
        for name, (start, primer, sha) in EXPECTED.items():
            with self.subTest(name=name):
                info = json.loads(subprocess.check_output(
                    [sys.executable, "-S", "-B", ROOT / "scripts/ccs_barcode_reads.py", "--show-builtin", name.upper()]))
                raw = info["raw_reference_5to3"]
                self.assertEqual((len(raw), hashlib.sha256(raw.encode()).hexdigest()), (1170, sha))
                self.assertEqual(raw[start-1:90], primer)
                self.assertEqual(info["sample_primer_interval"], [start, 90])
                self.assertEqual(info["cdna_analysis_interval"], [91, 1170])
                self.assertEqual(info["layout"], dict(cell_length=16, umi_length=12,
                                 tail_adapter="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", cell_orientation="reverse_complement"))
                self.assertEqual(info["tail_adapter_reverse_complement"], "ACACTCTTTCCCTACACGACGCTCTTCCGATCT")
                self.assertEqual(len(info["downstream_buffr_5to3"]), 55)
                self.assertFalse(info["require_downstream_or_polyA"])
                for idx, tag in enumerate(("CCACAGACTCC", "CCTATGCCAAC", "CGACTAACCTG",
                                           "ACTAAGACTAG", "ATACTGCACCT", "ACCTGAAGCTG"), 1):
                    self.assertEqual(info["full_primers_5to3"][f"Fi{idx}"], tag + primer)

    def test_reference_or_interval_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            copy = Path(temp) / "references"
            shutil.copytree(BUNDLE, copy)
            manifest = copy / "manifest.json"
            data = json.loads(manifest.read_text())
            data["references"]["hmf9"]["sample_primer_interval"] = [69, 90]
            manifest.write_text(json.dumps(data))
            with patch("hmf.BUNDLE", copy):
                with self.assertRaisesRegex(ValueError, "primer"):
                    profile("hmf9")
                with (copy / "hmf10.fa").open("a") as handle:
                    handle.write("A")
                with self.assertRaisesRegex(ValueError, "checksum"):
                    profile("hmf10")


class HMFLibraryTests(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.config = self.root / "library.json"
        with pysam.AlignmentFile(self.root / "raw.bam", "wb", header={"HD": {"VN": "1.6"}}) as bam:
            record = pysam.AlignedSegment(bam.header)
            record.query_name = "movie/1/ccs"
            record.flag = 4
            record.query_sequence = "ACGT"
            record.query_qualities = [35]*4
            bam.write(record)
        (self.root / "cells.tsv").write_text("sample\tcell_barcode\nA\tACCCTCACAGGTGTTT\nB\tACCCTCACAGGTGTTT\n")
        self.data = dict(inputs=[{"id": "one", "path": "raw.bam"}], reference={"builtin": "hmf9"},
                         sample_tags={"Fi3": "B", "Fi4": "A"}, whitelist="cells.tsv", output_dir="run")

    def resolve(self):
        self.config.write_text(json.dumps(self.data))
        cfg = load_config(self.config)
        _, _, tags = inspect_inputs(cfg, require_tools=False)
        return cfg, tags

    def test_per_library_panel_and_explicit_overrides(self):
        for name, (_, primer, _) in EXPECTED.items():
            self.data["reference"] = {"builtin": name}
            cfg, tags = self.resolve()
            self.assertEqual(cfg["sample_assignment"]["primer"], primer)
            self.assertEqual(cfg["layout"]["umi_length"], 12)
            self.assertEqual(cfg["analysis_interval"], [91, 1170])
            self.assertEqual(design_summary(cfg)["overrides"], [])
            self.assertEqual(tags, {"B": "CGACTAACCTG", "A": "ACTAAGACTAG"})
            matcher = SampleMatcher(cfg, tags)
            self.assertEqual(matcher.assign("CGACTAACCTG" + primer).sample, "B")
            self.assertEqual(matcher.assign("ACTAG" + primer).sample, "A")
            self.assertEqual(matcher.assign("CCACAGACTCC" + primer).sample, None)
        self.data["layout"] = {"umi_length": 10}
        self.data["analysis_interval"] = [101, 1159]
        cfg, _ = self.resolve()
        self.assertEqual(cfg["layout"]["umi_length"], 10)
        self.assertEqual(design_summary(cfg)["overrides"], ["layout.umi_length", "analysis_interval"])

    def test_legacy_fasta_and_library_specific_assignments(self):
        cfg, tags = self.resolve()
        (self.root / "tags.fa").write_text(">A\nACTAAGACTAG\n>B\nCGACTAACCTG\n")
        self.data["sample_tags"] = "tags.fa"
        old, expected = self.resolve()
        self.assertEqual(tags, expected)
        self.assertEqual((cfg["layout"], cfg["sample_assignment"]), (old["layout"], old["sample_assignment"]))
        self.data["sample_tags"] = {"Fi3": "A", "Fi4": "B"}
        swapped, new = self.resolve()
        self.assertNotEqual(signature(swapped)[0], signature(cfg)[0])
        self.assertEqual(new, {"A": "CGACTAACCTG", "B": "ACTAAGACTAG"})

    def test_unknown_repeated_or_unassigned_panel_rejected(self):
        for value in (None, {}, {"Fi1": "A", "Fi7": "B"}, {"Fi1": "A", "Fi2": "A"}):
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.data["sample_tags"] = value
                self.resolve()
        self.config.write_text('{"sample_tags":{"Fi1":"A","Fi1":"B"}}')
        with self.assertRaisesRegex(ValueError, "Duplicate JSON key"):
            load_config(self.config)
