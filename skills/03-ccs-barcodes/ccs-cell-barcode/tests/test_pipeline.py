"""Real executables, synthetic CCS. Set CCS_TEST_TOOL_DIR to an env's bin dir."""
import csv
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
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import fastq_records, read_fasta, reverse_complement
import ccs_cell_barcode as pipeline
from ccs_cell_barcode import DEFAULTS


def executable(name):
    directory = os.environ.get("CCS_TEST_TOOL_DIR")
    return str(Path(directory) / name) if directory else shutil.which(name)


@unittest.skipUnless(executable("pbmm2") and executable("seqkit"), "pbmm2/seqkit unavailable")
class PipelineTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="ccs-cell-barcode-test-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        rng = random.Random(381)
        self.reference = "".join(rng.choice("ACGT") for _ in range(1000))
        (self.root / "ref.fa").write_text(">HMF_TEST\n" + self.reference + "\n")
        self.bc = "ACCCTCACAGGTGTTT"
        (self.root / "cells.txt").write_text(f"A_{self.bc}-1\nB_{self.bc}-1\nA_CCCCCCCCCCCCCCCC-1\n")
        (self.root / "tags.fa").write_text(">A\nCGACTAACCTG\n>B\nCCTATGCCAAC\n")
        self.umi = "TGGTGCACACCT"
        adapter = DEFAULTS["layout"]["tail_adapter"]
        # One insertion and one deletion, with exact flanking sequence.
        self.molecule = self.reference[:300] + "TCA" + self.reference[300:700] + self.reference[702:]
        self.read = "CGACTAACCTG" + self.molecule + "A" * 20 + self.umi + reverse_complement(self.bc) + adapter
        fq = self.root / "input.fastq"
        with fq.open("w") as handle:
            for i in range(4):
                seq = self.read if i % 2 == 0 else reverse_complement(self.read)
                handle.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
        self.cfg = {
            "inputs": [{"id": "in1", "path": "input.fastq", "sample": None}],
            "reference": {"fasta": "ref.fa", "target": "HMF_TEST"},
            "whitelist": "cells.txt", "sample_tags": "tags.fa", "output_dir": "out", "threads": 2,
            "tools": {name: executable(name) for name in ("pbmm2", "seqkit")},
        }
        (self.root / "ssd").mkdir()
        self.cfg["scratch_root"] = "ssd"
        self.config_path = self.root / "config.json"
        self.config_path.write_text(json.dumps(self.cfg))

    def run_cli(self, *args):
        result = subprocess.run([sys.executable, "-B", str(ROOT / "scripts/ccs_cell_barcode.py"),
                                 "--config", str(self.config_path), *args], text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def test_pooled_reverse_strands_full_sequence_and_resume(self):
        self.run_cli("--dry-run")
        self.assertFalse((self.root / "out").exists())
        self.run_cli()
        out = self.root / "out"
        with gzip.open(out / "read_cell_map.tsv.gz", "rt") as handle:
            mapping = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(mapping), 4)
        self.assertEqual({r["cell_key"] for r in mapping}, {f"A_{self.bc}"})
        self.assertEqual({r["umi"] for r in mapping}, {self.umi})
        seqs = read_fasta(out / "cell_consensus.fasta.gz")
        self.assertEqual(seqs, {f"A_{self.bc}": self.molecule})
        self.assertEqual({seq for _, seq, _ in fastq_records(out / "matched_reads.fastq.gz")}, {self.molecule})
        with open(out / "cell_stats.tsv") as handle:
            stats = {r["cell_key"]: r for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(stats[f"B_{self.bc}"]["status"], "no_matched_reads")
        manifest = json.loads((out / "run_manifest.json").read_text())
        self.assertEqual(manifest["qc"]["matching"], {"matched": 4})
        self.assertFalse((self.root / "ref.fa.fai").exists())
        old_mtime = (out / "cell_consensus.fasta.gz").stat().st_mtime_ns
        result = self.run_cli("--resume")
        self.assertIn("Reusing completed stage: report", result.stdout)
        self.assertEqual(old_mtime, (out / "cell_consensus.fasta.gz").stat().st_mtime_ns)
        self.cfg["consensus"] = {"lineage_weight": 1}
        self.config_path.write_text(json.dumps(self.cfg))
        result = subprocess.run([sys.executable, str(ROOT / "scripts/ccs_cell_barcode.py"),
                                 "--config", str(self.config_path), "--resume"], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(old_mtime, (out / "cell_consensus.fasta.gz").stat().st_mtime_ns)

    def test_sample_reference_before_cleanup_and_resume(self):
        self.cfg['sample_reference']=True
        self.config_path.write_text(json.dumps(self.cfg))
        self.run_cli()
        dest=self.root/'out'/'sample_reference'
        with (dest/'references/index.tsv').open() as stream:
            index=list(csv.DictReader(stream,delimiter='\t'))
        self.assertEqual({r['sample'] for r in index},{'A','B'})
        done=dest/'calls/recall.done.json'
        initial=done.stat().st_mtime_ns
        self.assertEqual(json.loads(done.read_text())['reads'],4)
        self.run_cli('--resume')
        self.assertEqual(initial,done.stat().st_mtime_ns)

    def test_split_input_and_empty_matching(self):
        self.cfg["inputs"][0]["sample"] = "B"
        self.cfg["sample_tags"] = None
        # Only a different barcode is present for B: all reads must remain unmatched.
        (self.root / "cells.txt").write_text("B_CCCCCCCCCCCCCCCC-1\n")
        self.config_path.write_text(json.dumps(self.cfg))
        self.run_cli()
        out = self.root / "out"
        self.assertEqual(list(fastq_records(out / "matched_reads.fastq.gz")), [])
        with open(out / "cell_stats.tsv") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(rows[0]["status"], "no_matched_reads")
        self.assertEqual(json.loads((out / "run_manifest.json").read_text())["qc"]["matching"],
                         {"not_in_sample_whitelist": 4})

    def test_both_bundled_references_end_to_end(self):
        for name in ("hmf9", "hmf10"):
            with self.subTest(reference=name):
                reference = read_fasta(ROOT / f"assets/references/{name}.fa")[name.upper()]
                seq = "CGACTAACCTG" + reference + "A" * 20 + self.umi + reverse_complement(self.bc) + DEFAULTS["layout"]["tail_adapter"]
                with open(self.root / "input.fastq", "w") as handle:
                    for i in range(4):
                        read = seq if i % 2 == 0 else reverse_complement(seq)
                        handle.write(f"@read{i}\n{read}\n+\n{'I' * len(read)}\n")
                self.cfg["reference"] = {"builtin": name}
                self.cfg["output_dir"] = f"out_{name}"
                self.config_path.write_text(json.dumps(self.cfg))
                self.run_cli()
                out = self.root / f"out_{name}"
                self.assertEqual(read_fasta(out / "cell_consensus.fasta.gz"), {f"A_{self.bc}": "N"*90+reference[90:]})
                manifest = json.loads((out / "run_manifest.json").read_text())
                self.assertEqual(manifest["config"]["reference"]["target"], name.upper())
                self.assertEqual(manifest["qc"]["matching"], {"matched": 4})
                self.assertTrue(any(r["path"].endswith(f"/{name}.fa") and r.get("sha256")
                                    for r in manifest["reference_and_whitelist"]))

    def test_coverage_gate_uses_declared_interval(self):
        self.cfg['reference']={'builtin':'hmf9'}
        ref=read_fasta(ROOT/'assets/references/hmf9.fa')['HMF9']
        for bases,expected in ((539,'low_coverage'),(540,'pass')):
            # The read starts precisely at reference position 91.
            read='CGACTAACCTG'+ref[90:90+bases]+'A'*20+self.umi+reverse_complement(self.bc)+DEFAULTS['layout']['tail_adapter']
            (self.root/'input.fastq').write_text(f'@boundary\n{read}\n+\n{"I"*len(read)}\n')
            self.cfg['output_dir']=f'out_{bases}'
            self.config_path.write_text(json.dumps(self.cfg))
            self.run_cli()
            with (self.root/self.cfg['output_dir']/'cell_stats.tsv').open() as f:
                row=next(r for r in csv.DictReader(f,delimiter='\t') if r['cell_key']==f'A_{self.bc}')
            self.assertEqual((int(row['covered_bases']),row['status']),(bases,expected))
            self.assertAlmostEqual(float(row['covered_fraction']),bases/1080)

    def test_one_cpu_and_parallel_produce_identical_evidence(self):
        products = ("matched_reads.fastq.gz", "read_cell_map.tsv.gz", "cell_consensus.fasta.gz",
                    "matching_audit.tsv.gz", "alignment_audit.tsv.gz", "cell_consensus.aligned.tsv.gz",
                    "umi_stats.tsv.gz", "umi_variants.tsv.gz", "cell_variants.tsv.gz")
        self.cfg["execution"] = {"chunk_records": 1}
        outputs = []
        for threads in (1, 2):
            self.cfg.update(threads=threads, output_dir=f"out-{threads}")
            self.config_path.write_text(json.dumps(self.cfg))
            self.run_cli()
            out = self.root / self.cfg["output_dir"]
            outputs.append([gzip.decompress((out / f).read_bytes()) for f in products] +
                           [(out / f).read_bytes() for f in ("cell_stats.tsv", "qc_summary.tsv")])
            self.assertFalse(list((self.root / "ssd").iterdir()))
        self.assertEqual(*outputs)

    def test_verification_failure_keeps_scratch_and_resume_repairs(self):
        cfg = pipeline.load_config(self.config_path)
        pipeline.inspect_inputs(cfg)
        out = Path(cfg["output_dir"])
        original_report = pipeline.report

        def corrupt_fasta_then_verify(config):
            with gzip.open(out / "cell_consensus.fasta.gz", "wt") as fasta:
                fasta.write(">wrong\nACGT\n")
            return original_report(config)

        with patch.dict(os.environ), patch.object(pipeline, "report", corrupt_fasta_then_verify):
            with self.assertRaisesRegex(ValueError, "passing cell"):
                pipeline.run_library(cfg, False)
        self.assertFalse((out / "run_manifest.json").exists())
        bam = Path(cfg["work_dir"]) / "in1.aligned.bam"
        self.assertTrue(bam.is_file())
        align_time = (out / "state/align_bam.done.json").stat().st_mtime_ns
        self.run_cli("--resume")
        self.assertEqual((out / "state/align_bam.done.json").stat().st_mtime_ns, align_time)
        self.assertFalse(bam.parent.exists())
        final = out / "cell_consensus.fasta.gz"
        expected = gzip.decompress(final.read_bytes())
        final.unlink()
        self.run_cli("--resume")
        self.assertEqual(gzip.decompress(final.read_bytes()), expected)
        self.assertFalse(bam.parent.exists())

    def test_batch_insufficient_ssd_preserves_existing_files(self):
        self.cfg["execution"] = {"ssd_reserve_bytes": 2**61}
        self.config_path.write_text(json.dumps(self.cfg))
        batch = self.root / "batch.json"
        batch.write_text(json.dumps({"configs": [self.config_path.name]}))
        sentinel = self.root / "ssd/other_run"
        sentinel.write_text("keep")
        cmd = [sys.executable, "-B", str(ROOT / "scripts/ccs_cell_barcode.py"), "--batch", str(batch)]
        result = subprocess.run(cmd, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Insufficient SSD space", result.stderr)
        status = json.loads((self.root / "batch.json.status.json").read_text())
        self.assertEqual(status["libraries"][0]["status"], "blocked")
        self.assertFalse((self.root / "out").exists())
        self.assertEqual(sentinel.read_text(), "keep")

    def test_batch_budget_preflight_and_cleanup(self):
        second = self.root / "second.json"
        second.write_text(json.dumps({**self.cfg, "output_dir": "second"}))
        batch = self.root / "batch.json"
        settings = {"configs": [self.config_path.name, second.name], "max_parallel_libraries": 2, "cpu_budget": 2}
        batch.write_text(json.dumps(settings))
        cmd = [sys.executable, "-B", str(ROOT / "scripts/ccs_cell_barcode.py"), "--batch", str(batch)]
        plan = json.loads(subprocess.check_output(cmd + ["--dry-run"], text=True))
        self.assertEqual(plan["cpu_feasible_libraries"], 1)
        self.assertFalse((self.root / "out").exists())
        self.assertFalse((self.root / "batch.json.status.json").exists())
        subprocess.run(cmd, check=True, capture_output=True)
        status = json.loads((self.root / "batch.json.status.json").read_text())
        self.assertEqual([job["status"] for job in status["libraries"]], ["complete", "complete"])
        self.assertFalse(list((self.root / "ssd").iterdir()))
        batch.write_text(json.dumps({**settings, "configs": [self.config_path.name] * 2}))
        self.assertNotEqual(subprocess.run(cmd + ["--dry-run"], capture_output=True).returncode, 0)

    @unittest.skipUnless(os.environ.get("CCS_TEST_SNAKEMAKE"), "Optional Snakemake executable not specified")
    def test_snakemake_dag(self):
        command = [os.environ["CCS_TEST_SNAKEMAKE"], "--snakefile", str(ROOT / "workflow/Snakefile"),
                   "--config", f"run_config={self.config_path}", "--cores", "2"]
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        out = self.root / "out"
        self.assertEqual(read_fasta(out / "cell_consensus.fasta.gz"), {f"A_{self.bc}": self.molecule})
        # A missing deliverable must cause the owning rule to run again.
        (out / "cell_consensus.fasta.gz").unlink()
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(read_fasta(out / "cell_consensus.fasta.gz"), {f"A_{self.bc}": self.molecule})
        self.cfg["consensus"] = {"lineage_weight": 1}
        self.config_path.write_text(json.dumps(self.cfg))
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue((out / "run_manifest.json").exists())


if __name__ == "__main__":
    unittest.main()
