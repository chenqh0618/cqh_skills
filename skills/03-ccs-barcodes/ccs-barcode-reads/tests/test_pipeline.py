"""Small end-to-end, with raw BAMs, custom reference and a non-HMF layout."""
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import reverse_complement
from export_fastq import export
from records import rows
from settings import load_config, inspect_inputs
from library_batch import read_batch


def tools():
    folder = Path(os.environ.get("CCS_TEST_TOOL_DIR", Path(sys.executable).parent))
    found = {k: str(folder / k) if (folder / k).exists() else shutil.which(k) for k in ("pbmm2", "seqkit")}
    if not all(found.values()):
        raise unittest.SkipTest("Set CCS_TEST_TOOL_DIR to a folder containing pbmm2 and seqkit")
    return found


class Fixture(unittest.TestCase):
    def setUp(self):
        ctx = tempfile.TemporaryDirectory()
        self.addCleanup(ctx.cleanup)
        self.root = Path(ctx.name)
        (self.root / "ssd").mkdir()
        random_source = random.Random(1267)
        self.reference = "".join(random_source.choices("ACGT", k=900))
        self.cell = "ACCCTCACAGGT"
        self.umi = "CAGTCGTA"
        self.adapter = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
        self.primer = self.reference[:20]
        self.tag = "CGACTAAC"
        self.mut = "G" if self.reference[180] != "G" else "A"
        self.molecule = self.reference[:180] + self.mut + self.reference[181:]
        self.insert = self.molecule[:362] + "GCT" + self.molecule[362:]
        self.suffix = self.umi + self.cell + self.adapter
        self.first = [(self.tag + self.insert + self.suffix, False),
                      (self.tag[-5:] + self.molecule + self.suffix, True),
                      ("N" * 9 + self.reference + self.suffix, False),
                      (self.tag + self.reference + self.umi + "T" * 12 + self.adapter, False)]
        self.write_bam("test", self.first)
        (self.root / "custom.fa").write_text(">second\nTTT\n>Construct\n" + self.reference + "\n")
        (self.root / "whitelist.tsv").write_text("sample\tcell_barcode\tcell_id\n"
                                               f"A\t{self.cell}-1\ta_1\nB\t{self.cell}\tb_1\nA\tTGTGTGTGTGTG\ta_2\n")
        (self.root / "tags.fa").write_text(f">A\n{self.tag}\n>B\nGTGCCTGT\n")
        self.cfg = dict(library="test", inputs=[dict(id="x1", path="test.bam")],
                        reference={"fasta": "custom.fa", "target": "Construct"}, analysis_interval=[21, 900],
                        exclude_intervals=[[381, 400]], whitelist="whitelist.tsv", sample_tags="tags.fa",
                        sample_assignment={"primer": self.primer, "tag_length": 8},
                        layout={"cell_orientation": "forward", "cell_length": 12, "umi_length": 8},
                        execution={"chunk_records": 2, "expected_primary_reads": 4, "ssd_reserve_bytes": 0},
                        output_dir="output", scratch_root="ssd", threads=2,
                        reference_estimation={"min_callable_umis": 1, "min_alt_cells": 1})
        self.config = self.root / "test.json"
        self.out = self.root / "output"
        self.a = self.out / "samples/A/Construct"
        self.b = self.out / "samples/B/Construct"
        self.save()

    def save(self):
        self.config.write_text(json.dumps(self.cfg))

    def write_bam(self, name, sequences, duplicate=False, conflict=False):
        header = {"HD": {"VN": "1.6", "SO": "unknown", "pb": "5.0.0"},
                  "RG": [{"ID": "01234567", "PL": "PACBIO", "DS": "READTYPE=CCS", "PU": "movie", "SM": "pooled"}]}
        with pysam.AlignmentFile(self.root / (name + ".bam"), "wb", header=header) as bam:
            for i, (seq, reverse) in enumerate(sequences):
                record = pysam.AlignedSegment(bam.header)
                record.flag = 4
                record.query_name = f"movie/{101 if duplicate else i + 101}/ccs"
                record.query_sequence = reverse_complement(seq) if reverse else seq
                record.query_qualities = [20 + (j % 20) for j in range(len(seq))]
                record.set_tag("RG", "01234567")
                record.set_tag("zm", i+101)
                record.set_tag("np", i+2)
                record.set_tag("rq", 0.9995)
                record.set_tag("xy", "preserve")
                if conflict:
                    record.set_tag("CB", "CONFLICT")
                bam.write(record)


class ConfigTests(Fixture):
    def test_custom_configuration(self):
        cfg = load_config(self.config)
        reference, cells, tags = inspect_inputs(cfg, require_tools=False)
        self.assertEqual((reference, len(cells), tags["A"]), (self.reference, 3, self.tag))

    def test_reject_bad_params_and_reference(self):
        original = self.cfg
        for changes in ({"reference": {"fasta": "custom.fa"}}, {"reference_estimation": {"min_coverage": 0}},
                        {"inputs": [*original["inputs"], dict(id="y", path="test.bam")]},
                        {"sample_assignment": {"primer": self.primer}}, {"sample_assignment": {"tag_length": 8}},
                        {"exclude_intervals": [[1, 901]]}, {"output_dir": "."}, {"sample_reference": False},
                        {"reference_estimation": {"alt_frequency": 0.49}}, {"cell_rescue_max_edits": 2}):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                self.cfg = {**original, **changes}
                self.save()
                inspect_inputs(load_config(self.config), require_tools=False)

    def test_duplicate_pairs_rejected_in_batch(self):
        self.cfg["tools"] = tools()
        self.save()
        (self.root / "test2.json").write_text(json.dumps({**self.cfg, "output_dir": "out2", "library": "two"}))
        batch = self.root / "batch.json"
        batch.write_text(json.dumps({"configs": ["test.json", "test2.json"]}))
        with self.assertRaisesRegex(ValueError, "Duplicate sample/target"):
            read_batch(batch)


class PipelineTests(Fixture):
    def run_cli(self, *args, error=None):
        self.cfg["tools"] = tools()
        self.save()
        p = subprocess.run([sys.executable, "-B", ROOT / "scripts/ccs_barcode_reads.py", "--config", self.config,
                            *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, cwd=self.root)
        if error:
            self.assertNotEqual(p.returncode, 0, p.stdout)
            self.assertIn(error, p.stdout)
        else:
            self.assertEqual(p.returncode, 0, p.stdout)
        return p.stdout

    def test_metadata_fastq_and_zero_sample(self):
        self.assertEqual(json.loads(self.run_cli("--dry-run"))["reference_length"], 900)
        self.assertFalse(self.out.exists())
        self.run_cli()
        meta = list(rows(self.a / "read_metadata.tsv.gz"))
        self.assertEqual(len(meta), 2)
        self.assertEqual({(r["sample_method"], r["tag_length"], r["strand"]) for r in meta},
                         {("exact", "8", "+"), ("primer_suffix", "5", "-")})
        with pysam.AlignmentFile(self.a / "matched.bam", require_index=True) as bam:
            self.assertEqual(bam.mapped, 2)
            for row, read in zip(meta, bam.fetch("Construct", 100, 150), strict=True):
                seq, reverse = self.first[int(row["read_id"].split("/")[1])-101]
                self.assertEqual(read.query_sequence, seq)
                quality = [20 + j % 20 for j in range(len(seq))]
                self.assertEqual(list(read.query_qualities), quality[::-1] if reverse else quality)
                self.assertEqual(read.get_tag("xy"), "preserve")
                self.assertEqual((read.get_tag("CB"), read.get_tag("UR"), read.get_tag("zs"), read.get_tag("zk")),
                                 (self.cell, self.umi, "A", row["read_key"]))
                self.assertEqual((row["cell_id"], row["umi_size"], row["used_for_reference"]), ("a_1", "2", "1"))
                self.assertEqual(int(row["effective_covered_bases"]), 860)
        fq = self.root / "segments.fastq.gz"
        self.assertEqual(export(self.a / "matched.bam", fq), 2)
        with self.assertRaises(FileExistsError):
            export(self.a / "matched.bam", fq)
        with gzip.open(fq, "rt") as f:
            lines = f.read().splitlines()
        self.assertEqual(set(lines[1::4]), {self.insert, self.molecule})
        self.assertEqual(lines[::4], ["@" + r["read_key"] for r in meta])
        self.assertEqual((self.a / "effective_regions.bed").read_text(),
                         "Construct\t20\t380\nConstruct\t400\t900\n")
        self.assertEqual(next(rows(self.a / "background_mutations.tsv"))["pos"], "181")
        self.assertEqual(len(list(rows(self.b / "read_metadata.tsv.gz"))), 0)
        self.assertEqual(next(rows(self.b / "cell_stats.tsv.gz"))["n_reads"], "0")
        self.assertEqual(json.loads((self.b / "summary.json").read_text())["reference_status"], "no_matched_reads")
        self.assertEqual((self.b / "sample_reference.fasta").read_bytes(), (self.b / "raw_reference.fasta").read_bytes())
        self.assertTrue((self.out / "report.html").is_file())
        self.assertFalse(any((self.root / "ssd").iterdir()))

    def test_resume_hash_repair_and_provenance(self):
        self.run_cli()
        self.assertIn("Validated completed delivery", self.run_cli("--resume"))
        path = self.a / "sample_reference.fasta"
        original = path.read_text()
        stat = path.stat()
        path.write_text("N"*len(original))
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        self.run_cli("--resume")
        self.assertEqual(path.read_text(), original)
        self.cfg["filters"] = {"min_mapq": 42}
        self.run_cli("--resume", error="changed")

    def test_preassigned_and_pooled_multiple_inputs_and_threads(self):
        self.write_bam("second", [(self.reference + self.suffix, True)])
        self.cfg["inputs"].append({"id": "x2", "path": "second.bam", "sample": "B"})
        self.cfg["execution"]["expected_primary_reads"] = 5
        self.run_cli()
        extra, = rows(self.b / "read_metadata.tsv.gz")
        self.assertEqual((extra["sample_method"], extra["read_key"], extra["tag_min_q"]),
                         ("provided", "x2::movie/101/ccs", ""))
        self.cfg.update(output_dir="single", threads=1)
        self.run_cli()
        for p in (self.a, self.b):
            for name in ("read_metadata.tsv.gz", "site_statistics.tsv.gz", "umi_stats.tsv.gz"):
                left, right = p / name, self.root / "single" / p.relative_to(self.out) / name
                self.assertEqual(sorted(map(str, rows(left))), sorted(map(str, rows(right))))

    def test_n_in_target_retains_coordinates_and_n_in_umi_is_rejected(self):
        molecule = self.molecule[:100] + "N" + self.molecule[101:]
        self.write_bam("test", [(self.tag + molecule + self.suffix, True),
                                (self.tag + self.reference + self.suffix[:3] + "N" + self.suffix[4:], False)])
        self.cfg["execution"]["expected_primary_reads"] = 2
        self.run_cli()
        row, = rows(self.a / "read_metadata.tsv.gz")
        self.assertEqual(int(row["tail_start_0based"]), 8+900+8+12)
        self.assertEqual(row["umi"], self.umi)
        self.assertEqual(list(rows(self.a / "site_statistics.tsv.gz"))[100]["depth"], "0")
        self.assertIn("ambiguous_barcode_or_umi", {r["cell_result"] for r in rows(self.out / "audit/assignment.tsv.gz")})

    def test_excluded_umi_retained_and_reference_unchanged_in_bam(self):
        sample = [(self.tag + self.reference + self.suffix, False)] * 28
        for i in range(9):
            umi = "A"*6 + "ACGT"[i//4] + "ACGT"[i%4]
            sample.append((self.tag + self.molecule + umi + self.cell + self.adapter, False))
        self.write_bam("test", sample)
        self.cfg["execution"]["expected_primary_reads"] = len(sample)
        self.run_cli()
        meta = list(rows(self.a / "read_metadata.tsv.gz"))
        self.assertEqual(len(meta), 37)
        self.assertEqual(sum(int(row["used_for_reference"]) for row in meta), 9)
        self.assertTrue(all(row["used_for_reference"] == "0" for row in meta if row["umi"] == self.umi))
        self.assertEqual((self.a / "sample_reference.fasta").read_text().splitlines()[1], self.molecule)
        self.assertEqual((self.a / "raw_reference.fasta").read_text().splitlines()[1], self.reference)
        with pysam.AlignmentFile(self.a / "matched.bam", require_index=True) as bam:
            self.assertEqual(bam.mapped, 37)
            self.assertEqual(sum(r.query_alignment_sequence == self.reference for r in bam), 28)
        row = list(rows(self.a / "site_statistics.tsv.gz"))[180]
        self.assertEqual((row["depth"], row["read_alt"], row["reason"]), ("9", self.mut, "replaced"))

    def test_no_retained_reads(self):
        self.cfg["filters"] = {"min_read_length": 5000}
        self.run_cli()
        self.assertEqual(json.loads((self.out / "qc/matching.json").read_text())["matched"], 0)
        self.assertEqual((self.a / "effective_regions.bed").read_bytes(), b"")
        self.assertFalse(any(rows(self.a / "lineage_sites.tsv")))
        self.assertTrue(all(r["coverage"] == "NA" for r in rows(self.a / "site_statistics.tsv.gz")))

    def test_duplicate_ids_and_tag_conflicts_fail(self):
        self.write_bam("test", self.first, duplicate=True)
        self.run_cli(error="Duplicate primary read ID")
        self.assertFalse((self.out / "run_manifest.json").exists())
        self.write_bam("test", self.first, conflict=True)
        self.cfg["output_dir"] = "conflict"
        self.run_cli(error="Existing BAM tag CB conflicts")
