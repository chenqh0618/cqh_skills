"""Replay, identity, linkage and output checks independent of the aligner."""
import base64
import csv
import gzip
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from unittest.mock import patch
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from consensus_io import PRODUCTS, run_calls
from haplotype import DEFAULTS
from sample_recall import Recoder


def rows(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Tables(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.path = self.out / "matched.sqlite"
        self.seq = "CGC" + "T" * 60 + "A" * 20
        self.cells = [{"cell_key": key, "sample": "S", "cell_barcode": key, "cell_id": key}
                      for key in "ABC"]
        self.db = sqlite3.connect(self.path)
        self.addCleanup(self.db.close)
        self.db.executescript("""
            CREATE TABLE evidence(read_key TEXT PRIMARY KEY, cell_key, umi, coverage, variants, qualities, grade);
            CREATE INDEX by_cell_umi ON evidence(cell_key,umi,read_key);
        """)

    def add(self, cell, umi, events, n=1, grade=1):
        for i in range(n):
            key = f"{cell}/{umi}/{i}"
            q = zlib.compress(bytes([41] * len(self.seq)))
            self.db.execute("INSERT INTO evidence VALUES(?,?,?,?,?,?,?)",
                            (key, cell, umi, "[[0,83]]", json.dumps(events), q, grade))

    def call(self, *args):
        self.db.commit()
        return run_calls(self.out, self.path, self.cells, self.seq, "test", [1, 83], DEFAULTS, *args)

    def products(self):
        return {name: (gzip.decompress((self.out/name).read_bytes()) if name.endswith(".gz")
                       else (self.out/name).read_bytes()) for name in PRODUCTS}

    def test_replayable_cell_witnesses_and_raw_evidence(self):
        ga = [(2, "G", "A", "SNV")]
        ag = [(64, "A", "G", "SNV"), (65, "A", "G", "SNV")]
        self.add("A", "u4", ag, 9, grade=2)
        for i in range(3):
            self.add("A", f"u{i}", ga)
            self.add("B", f"u{i}", ga, 2)
            self.add("B", f"u{i+3}", ag, 3)
        counts, metrics = self.call()
        self.assertEqual(counts, {"pass": 1, "multiple_haplotypes": 1, "no_matched_reads": 1})
        self.assertEqual((metrics["joint_umis"], metrics["reads"], metrics["grade2_reads"]), (10, 27, 9))
        self.assertEqual(metrics["rna_resolved_pass"], 1)
        a, b, empty = rows(self.out / "cell_stats.tsv")
        self.assertEqual((a["best_umis"], a["runner_umis"], a["rna_resolved"]), ("3", "1", "1"))
        self.assertEqual(b["multiple_supported"], "1")
        self.assertEqual(empty["n_reads"], "0")
        raw = {r["read_key"]: r for r in rows(self.out / "read_evidence.tsv.gz")}
        self.assertEqual(json.loads(raw["A/u4/0"]["masked_0based"]), [[63, 65]])
        self.assertEqual(raw["A/u4/0"]["lineage_alt_positions"], "[]")
        self.assertEqual(zlib.decompress(base64.b64decode(raw["A/u4/0"]["quality_zlib_b64"]))[1], 41)
        for u in rows(self.out / "umi_stats.tsv.gz"):
            r = raw[u["cell_witness_read"]]
            self.assertEqual((r["cell_key"], r["umi"]), (u["cell_key"], u["umi"]))
            self.assertEqual(r["lineage_alt_positions"], u["cell_cluster"])
        cl = [r for r in rows(self.out / "haplotypes.tsv.gz") if r["level"] == "cell"]
        self.assertEqual(len(cl), 4)
        with gzip.open(self.out / "cell_consensus.fasta.gz", "rt") as f:
            ident, seq = f.read().splitlines()
        self.assertEqual((ident.split()[0], seq[1]), (">A", "A"))
        before = self.products()
        with patch("consensus_io.CACHE_READS", 0):
            self.call()
        self.assertEqual(before, self.products())

    def test_calibration_uses_direct_bases_including_off_axis_snv(self):
        for i in range(4):
            self.add("A", str(i), [(2, "G", "T", "SNV")], grade=2)
        self.call()
        self.cells = rows(self.out / "cell_stats.tsv")
        new = self.seq[:1] + "T" + self.seq[2:]
        recoder = Recoder(self.seq, new)
        self.call({"S": recoder}, [1, 83])
        self.assertEqual(recoder.diagnostics[1], [4, 4, 4, 4, 1, 1, 1, 1])
        self.assertEqual(rows(self.out / "cell_consensus.aligned.tsv.gz")[0]["aligned_sequence"], new)

    def test_reject_ungraded_input_and_unknown_cells(self):
        self.add("Z", "u", [])
        with self.assertRaisesRegex(ValueError, "Unknown"):
            self.call()
        self.db.execute("DROP TABLE evidence")
        self.db.execute("CREATE TABLE evidence(read_key,cell_key,umi,coverage,variants)")
        with self.assertRaisesRegex(ValueError, "Rerun from CCS"):
            self.call()


if __name__ == "__main__":
    unittest.main()
