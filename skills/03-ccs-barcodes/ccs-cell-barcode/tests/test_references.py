"""Bundled reference selection, portability, provenance and integrity checks."""
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ccs_cell_barcode as pipeline
from barcode_core import read_fasta


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.path = self.work / "config.json"
        self.cfg = {"inputs": [{"id": "input", "path": "input.fastq", "sample": "S1"}],
                    "reference": {"builtin": "hmf10"}, "whitelist": "cells.txt", "output_dir": "out"}

    def load(self):
        self.path.write_text(json.dumps(self.cfg))
        return pipeline.load_config(self.path)

    def test_both_bundles_have_pinned_sequences_and_source_boundaries(self):
        expected = {
            "hmf9": ("e19b657d21e33a131b9d7000cf14d2662554619cda44d81820d35ff23d82c2da", 8324, 9494),
            "hmf10": ("32f0bd68e67594e4d2e14458a8eb4bc3862c8809e1070830ac1c26750600431c", 11106, 12276),
        }
        manifest = json.loads((ROOT / "assets/references/manifest.json").read_text())
        for name, (expected_sha, start, end) in expected.items():
            with self.subTest(reference=name):
                self.cfg["reference"] = {"builtin": name.upper()}
                cfg = self.load()
                self.assertEqual(cfg["reference"]["target"], name.upper())
                seq = read_fasta(cfg["reference"]["fasta"])[name.upper()]
                self.assertEqual(len(seq), 1170)
                self.assertEqual(hashlib.sha256(seq.encode()).hexdigest(), expected_sha)
                entry = manifest["references"][name]
                self.assertEqual((entry["source"]["start_0based"], entry["source"]["end_0based_exclusive"]), (start, end))
                self.assertEqual(entry["source"]["feature_part_index_0based"], 2)
                self.assertTrue(entry["cross_checks"])
                self.assertEqual(cfg["filters"]["max_read_length"], None)

    def test_external_reference_is_still_relative_to_config(self):
        self.cfg["reference"] = {"fasta": "data/other.fa", "target": "custom"}
        cfg = self.load()
        self.assertEqual(cfg["reference"], {"fasta": str(self.work / "data/other.fa"), "target": "custom"})

    def test_unsupported_keys_and_invalid_lengths_are_rejected(self):
        base = self.cfg.copy()
        for section, values, message in (
                ("sample_assignment", {"mode": "fish"}, "mode"),
                ("sample_assignment", {"mode": "two_step"}, "mode"),
                ("cell_matching", {"mode": "exact"}, "cell_matching"),
                ("cell_matching", {"mode": "one_edit"}, "cell_matching"),
                ("cell_matching", {}, "cell_matching"),
                ("filters", {"sample_min_score": 50}, "sample_min_score"),
                ("filters", {"min_base_quality": 0}, "min_base_quality"),
                ("consensus", {"lineage_weight": 10}, "lineage_weight"),
                ("consensus", {"strong_umi_min_reads": 4}, "strong_umi_min_reads"),
                ("layout", {"cell_length": 1}, "cell_length"),
                ("layout", {"umi_length": 0}, "umi_length")):
            self.cfg = {**base, section: values}
            with self.subTest(section=section, values=values), self.assertRaisesRegex(ValueError, message):
                self.load()
        self.assertFalse((self.work / "out").exists())

    def test_consensus_template_matches_defaults(self):
        example = pipeline.load_config(ROOT / "assets/config.example.json")
        self.assertEqual(example["consensus"], pipeline.DEFAULTS["consensus"])

    def test_current_config_can_be_read_again_without_algorithm_switches(self):
        (self.work / "input.fastq").touch()
        (self.work / "cells.txt").write_text("S1_ACCCTCACAGGTGTTT-1\n")
        cfg = self.load()
        pipeline.inspect_inputs(cfg, require_tools=False)
        self.assertNotIn("mode", cfg["sample_assignment"])
        self.assertNotIn("cell_matching", cfg)
        self.assertNotIn("sample_min_score", cfg["filters"])
        self.cfg = cfg
        again = self.load()
        pipeline.inspect_inputs(again, require_tools=False)
        self.assertEqual(again, cfg)

    def test_unknown_or_conflicting_choices_fail(self):
        for ref in ({}, {"builtin": "hmf11"}, {"builtin": "hmf9", "fasta": "x.fa"},
                    {"builtin": "hmf9", "target": "HMF10"}):
            with self.subTest(reference=ref):
                self.cfg["reference"] = ref
                with self.assertRaises(ValueError):
                    self.load()

    def test_relocated_bundle_and_resolved_config_work(self):
        copied_root = self.work / "moved-skill"
        shutil.copytree(ROOT / "assets/references", copied_root / "assets/references")
        with patch.object(pipeline, "ROOT", copied_root):
            cfg = self.load()
            self.assertEqual(cfg["reference"]["fasta"], str(copied_root / "assets/references/hmf10.fa"))
            self.cfg = cfg
            self.assertEqual(self.load()["reference"], cfg["reference"])

    def test_corrupted_bundle_is_rejected(self):
        copied_root = self.work / "broken-skill"
        shutil.copytree(ROOT / "assets/references", copied_root / "assets/references")
        fasta = copied_root / "assets/references/hmf10.fa"
        fasta.write_text(fasta.read_text().replace("CGCC", "CGAC", 1))
        with patch.object(pipeline, "ROOT", copied_root):
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                self.load()


if __name__ == "__main__":
    unittest.main()
