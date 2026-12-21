"""Real executables, synthetic CCS. Set CCS_TEST_TOOL_DIR to an env's bin dir."""
import base64
import csv
import zlib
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
        self.umis = [self.umi[:-1] + suffix for suffix in "ACGT"]
        adapter = DEFAULTS["layout"]["tail_adapter"]
        # One insertion and one deletion, with exact flanking sequence.
        self.molecule = self.reference[:300] + "TCA" + self.reference[300:700] + self.reference[702:]
        self.read = "CGACTAACCTG" + self.molecule + "A" * 20 + self.umi + reverse_complement(self.bc) + adapter
        fq = self.root / "input.fastq"
        with fq.open("w") as handle:
            for i in range(4):
                seq = self.read.replace(self.umi, self.umis[i])
                if i % 2:
                    seq = reverse_complement(seq)
                handle.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
        self.cfg = {
            "consensus_method": "legacy_haplotype",
            "inputs": [{"id": "in1", "path": "input.fastq", "sample": None}],
            "reference": {"fasta": "ref.fa", "target": "HMF_TEST"},
            "sample_assignment": {"primer": self.reference[:20]},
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
        self.assertEqual({r["umi"] for r in mapping}, set(self.umis))
        seqs = read_fasta(out / "cell_consensus.fasta.gz")
        seq = seqs[f"A_{self.bc}"]
        self.assertEqual(len(seq), len(self.reference))
        self.assertEqual(seq.count("N"), 2)
        self.assertEqual(seq.replace("N", ""), self.reference[:700] + self.reference[702:])
        self.assertEqual({seq for _, seq, _ in fastq_records(out / "matched_reads.fastq.gz")}, {self.molecule})
        with open(out / "cell_stats.tsv") as handle:
            stats = {r["cell_key"]: r for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(stats[f"B_{self.bc}"]["status"], "no_matched_reads")
        manifest = json.loads((out / "run_manifest.json").read_text())
        self.assertEqual(manifest["qc"]["matching"], {"matched": 4})
        self.assertEqual(manifest["qc"]["identity_windows"]["exact_tail_prefix_umi_cell_q20"],4)
        self.assertTrue(all(r["umi_min_q"] == r["cell_min_q"] == r["tag_min_q"] == "40"
                            and r["tail_prefix_exact"] == "1" for r in mapping))
        self.assertTrue(all(any(row["path"].endswith(name) for row in manifest["code"])
                            for name in ("manifest.json","Snakefile","library_batch.py",
                                         "recurrence.py","molecular.py","lineage.py")))
        self.assertEqual(manifest["qc"]["sample_assignment"], {"exact": 4})
        self.assertFalse((out / "logs/sample_fish.stdout.log").exists())
        self.assertFalse((self.root / "ref.fa.fai").exists())
        old_mtime = (out / "cell_consensus.fasta.gz").stat().st_mtime_ns
        result = self.run_cli("--resume")
        self.assertIn("Reusing completed stage: report", result.stdout)
        self.assertEqual(old_mtime, (out / "cell_consensus.fasta.gz").stat().st_mtime_ns)
        self.cfg["consensus"] = {"min_covered_frac": 0.9}
        self.config_path.write_text(json.dumps(self.cfg))
        result = subprocess.run([sys.executable, str(ROOT / "scripts/ccs_cell_barcode.py"),
                                 "--config", str(self.config_path), "--resume"], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(old_mtime, (out / "cell_consensus.fasta.gz").stat().st_mtime_ns)

    def test_sample_reference_before_cleanup_and_resume(self):
        self.cfg['sample_reference']=True
        self.config_path.write_text(json.dumps(self.cfg))
        dry = json.loads(self.run_cli("--dry-run").stdout)
        self.assertEqual(dry["algorithms"]["sample_reference"], "acgt_one_vote_per_umi_v2")
        self.assertEqual(dry["effective_config"]["sample_reference_config"],
                         {"min_valid_umis":100,"min_valid_fraction":0.5,"alt_frequency":0.9,
                          "min_trusted_umis":3,"min_support_cells":3})
        self.run_cli()
        dest=self.root/'out'/'sample_reference'
        with (dest/'references/index.tsv').open() as stream:
            index=list(csv.DictReader(stream,delimiter='\t'))
        self.assertEqual({r['sample'] for r in index},{'A','B'})
        self.assertTrue(all(r["n_changes"] == "0" for r in index))
        with gzip.open(dest/"calls/reference_counts.tsv.gz", "rt") as stream:
            records = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(records), 2000)
        self.assertTrue(all(r["valid_umis"] == "0" for r in records if r["sample"] == "B"))
        self.assertEqual(sum(r["covered_umis"] == "4" and r["valid_umis"] == "0"
                             for r in records if r["sample"] == "A"), 2)
        done=dest/'calls/recall.done.json'
        initial=done.stat().st_mtime_ns
        self.assertEqual(json.loads(done.read_text())['reads'],4)
        self.run_cli('--resume')
        self.assertEqual(initial,done.stat().st_mtime_ns)
        self.cfg["sample_reference_config"] = {"min_valid_umis": 1}
        self.config_path.write_text(json.dumps(self.cfg))
        cfg = pipeline.load_config(self.config_path)
        pipeline.inspect_inputs(cfg)
        with self.assertRaisesRegex(ValueError, "new output_dir"):
            pipeline.run_library(cfg, True)

    def test_calibration_native_and_independent_agree_without_changing_primary_calls(self):
        i = self.reference.index("G", 450)
        offset = i + 3  # fixture has an upstream three-base insertion
        mutant = self.molecule[:offset] + "A" + self.molecule[offset + 1:]
        with (self.root/"input.fastq").open("w") as f:
            for j, umi in enumerate(self.umis):
                seq = self.read.replace(self.umi, umi).replace(self.molecule, mutant)
                f.write(f"@r{j}\n{seq}\n+\n{'I' * len(seq)}\n")
        self.run_cli()
        primary = self.root/"out"
        self.cfg.update(sample_reference=True, output_dir="adapted",
                        sample_reference_config={"min_valid_umis":4,"min_support_cells":1})
        self.config_path.write_text(json.dumps(self.cfg))
        cfg = pipeline.load_config(self.config_path)
        pipeline.inspect_inputs(cfg)
        db = self.root / "saved.sqlite"
        cleanup = pipeline.clean_scratch

        def save_before_cleanup(config, run):
            shutil.copyfile(Path(config["work_dir"]) / "matched.sqlite", db)
            cleanup(config, run)

        with patch.dict(os.environ), patch.object(pipeline, "clean_scratch", save_before_cleanup):
            pipeline.run_library(cfg, False)
        out = self.root/"adapted"
        def payload(p):
            return gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes()

        for name in pipeline.PRODUCTS:
            self.assertEqual(payload(primary/name), payload(out/name), name)
        calls = out/"sample_reference/calls"
        with (calls/"change_support.tsv").open() as stream:
            support = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual([(r["pos"], r["old_ref"],r["new_ref"],r["valid_umis"]) for r in support],
                         [(str(i + 1), "G", "A", "4")])
        job = {"library": "adapted", "target":"HMF_TEST", "source_run":"adapted",
               "matched_database":str(db), "database_sha256":pipeline.digest(db),
               "reference_fasta":"ref.fa", "output_dir":"recalled"}
        batch = self.root/"recalc.json"
        batch.write_text(json.dumps({"reference_dir":"refs", "libraries":[job],
                                     "sample_reference_config":{"min_valid_umis":4,"min_support_cells":1}}))
        cmd = [sys.executable, "-B", str(ROOT/"scripts/ccs_cell_barcode.py"), "--sample-reference", str(batch)]
        self.assertIn('"min_valid_umis": 4', subprocess.check_output(cmd+["--dry-run"], text=True))
        subprocess.run(cmd, check=True, capture_output=True)
        for name in ["reference_counts.tsv.gz", "change_support.tsv", *pipeline.PRODUCTS]:
            self.assertEqual(payload(calls/name), payload(self.root/"recalled"/name), name)
        self.run_cli("--resume")
        self.assertFalse(Path(cfg["work_dir"]).exists())
        self.assertTrue(db.exists())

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
        self.assertEqual(json.loads((out / "run_manifest.json").read_text())["qc"]["sample_assignment"],
                         {"provided": 4})
        self.assertFalse((out / "logs/sample_fish.stdout.log").exists())

    def test_mixed_two_step_whole_suffix_and_audit(self):
        ref = read_fasta(ROOT / "assets/references/hmf10.fa")["HMF10"]
        self.cfg.pop("sample_assignment")
        self.cfg["reference"] = {"builtin": "hmf10"}
        self.cfg["execution"] = {"chunk_records": 2}
        self.cfg["inputs"].append({"id": "split", "path": "known.fastq", "sample": "B"})
        a, b = "CGACTAACCTG", "CCTATGCCAAC"
        tail = "A"*20 + self.umi + reverse_complement(self.bc) + DEFAULTS["layout"]["tail_adapter"]
        insert = ref[70:] + tail
        reads = {"full": a+insert, "short": a[-4:]+insert, "rc": reverse_complement(a[-10:]+insert),
                 "wrong_prefix": "TCCTG"+insert, "full_mismatch": "AGACTAACCTG"+insert,
                 "too_short": a[-3:]+insert, "reverse": reverse_complement(a)+insert,
                 "missing": a[-4:]+ref[90:]+tail, "multiple": a[-4:]+ref[70:]+ref[70:90]+tail,
                 "wrong_cell": b[-4:]+ref[70:]+tail.replace(reverse_complement(self.bc), "G"*16)}
        with (self.root / "input.fastq").open("w") as handle:
            for name, seq in reads.items():
                handle.write(f"@{name}\n{seq}\n+\n{'I'*len(seq)}\n")
        seq = a+insert
        (self.root / "known.fastq").write_text(f"@given\n{seq}\n+\n{'I'*len(seq)}\n")
        self.config_path.write_text(json.dumps(self.cfg))
        plan = json.loads(self.run_cli("--dry-run").stdout)
        setting = plan["effective_config"]["sample_assignment"]
        self.assertEqual(setting, {"primer":ref[70:90],"min_suffix_length":4})
        self.assertEqual(plan["algorithms"]["sample_assignment"], {"in1": "two_step", "split": "provided"})
        self.run_cli()
        out = self.root / "out"
        self.assertFalse((out / "logs/sample_fish.stdout.log").exists())
        self.assertTrue((out / "logs/tail_fish.stdout.log").exists())
        for stage in ("extract", "match"):
            files = json.loads((out / f"state/{stage}.done.json").read_text())["files"]
            self.assertFalse(any(Path(f["path"]).name in {"heads.fastq.gz","sample_hits.tsv"} for f in files))
        with gzip.open(out / "sample_assignment.tsv.gz","rt") as f:
            calls = {r["read_key"]:r for r in csv.DictReader(f,delimiter="\t")}
        self.assertEqual(len(calls), len(reads)+1)
        self.assertEqual(calls["split::given"]["sample"],"B")
        self.assertEqual(calls["split::given"]["method"],"provided")
        self.assertEqual(calls["in1::full"]["method"],"exact")
        for name,k in (("short",4),("rc",10)):
            call = calls["in1::"+name]
            self.assertEqual((call["sample"],call["method"],call["tag_length"],call["observed_tag"],
                              call["primer_start_0based"]),("A","primer_suffix",str(k),a[-k:],str(k)))
        for name,why in [("wrong_prefix","sample_suffix_mismatch"),("full_mismatch","sample_tag_not_truncated"),
                         ("too_short","sample_suffix_too_short"),("reverse","reverse_sample_tag"),
                         ("missing","no_front_primer"),("multiple","multiple_sample_primers")]:
            call=calls["in1::"+name]
            self.assertEqual((call["sample"],call["reason"],call["cell_result"]),("",why,""))
        self.assertEqual(calls["in1::wrong_cell"]["sample"],"B")
        self.assertEqual(calls["in1::wrong_cell"]["cell_result"],"not_in_sample_whitelist")
        with (out / "sample_assignment_summary.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        self.assertEqual(sum(int(r["reads"]) for r in rows),len(calls))
        self.assertEqual(sum(int(r["matched_reads"]) for r in rows),4)
        manifest=json.loads((out / "run_manifest.json").read_text())
        self.assertEqual(manifest["qc"]["sample_assignment"],
                         dict(exact=1,primer_suffix=3,provided=1,unassigned=6))
        self.assertEqual(manifest["config"]["sample_assignment"],setting)
        self.assertEqual(manifest["algorithms"], plan["algorithms"])
        self.assertIn("sample_assignment.py", [Path(r["path"]).name for r in manifest["code"]])
        with gzip.open(out / "read_cell_map.tsv.gz","rt") as f:
            mapped={r["read_key"]:r for r in csv.DictReader(f,delimiter="\t")}
        self.assertEqual(set(mapped),{k for k,c in calls.items() if c["cell_result"]=="matched"})
        self.assertTrue(all(row["sample"]==calls[k]["sample"] and row["umi"]==self.umi
                            for k,row in mapped.items()))
        with (out / "cell_stats.tsv").open() as f:
            cells={r["cell_key"]:r for r in csv.DictReader(f,delimiter="\t")}
        self.assertEqual(cells["A_"+self.bc]["n_reads"],"3")
        self.assertEqual(cells["A_"+self.bc]["n_umis"],"1")
        self.assertFalse(list((self.root / "ssd").iterdir()))
        self.assertIn("Reusing completed stage",self.run_cli("--resume").stdout)
        self.cfg["sample_assignment"]={"min_suffix_length":7}
        self.config_path.write_text(json.dumps(self.cfg))
        result=subprocess.run([sys.executable,"-B",str(ROOT/"scripts/ccs_cell_barcode.py"),
                               "--config",str(self.config_path),"--resume"],capture_output=True,text=True)
        self.assertNotEqual(result.returncode,0)
        self.assertIn("new output_dir",result.stderr)

    def test_two_grades_join_one_umi_and_preserve_read_identifiers(self):
        ref = read_fasta(ROOT / "assets/references/hmf10.fa")["HMF10"]
        self.cfg.pop("sample_assignment")
        self.cfg.update(reference={"builtin": "hmf10"}, sample_reference=True)
        tag = "CGACTAACCTG"
        tail = DEFAULTS["layout"]["tail_adapter"]
        bc = self.bc
        reads = [
            ("suffix", tag[-4:], self.umi, bc),
            ("del", tag, self.umi, bc[:5]+bc[6:]),
            ("sub", tag, self.umi, bc[:5]+"A"+bc[6:]),
            ("ins", tag[-8:], self.umi, bc[:5]+"A"+bc[5:]),
            ("same", tag, "G"*12, bc[:-1]+"C"),
            ("conflict", tag, self.umi, bc[:-1]+"A"),
        ]
        with (self.root / "input.fastq").open("w") as f:
            for name, head, umi, observed in reads:
                seq = head + ref[70:] + "A"*20 + umi + reverse_complement(observed) + tail
                if name == "ins":
                    seq = reverse_complement(seq)
                f.write(f"@{name}\n{seq}\n+\n{'I'*len(seq)}\n")
        self.config_path.write_text(json.dumps(self.cfg))
        dry = json.loads(self.run_cli("--dry-run").stdout)
        self.assertNotIn("cell_matching", dry["effective_config"])
        self.assertNotIn("mode", dry["effective_config"]["sample_assignment"])
        self.assertEqual(dry["algorithms"]["cell_matching"], "exact_then_one_edit")
        self.run_cli()
        out = self.root / "out"

        def keyed(filename):
            with gzip.open(out / filename, "rt") as f:
                return {r["read_key"]: r for r in csv.DictReader(f, delimiter="\t")}

        mapped = keyed("read_cell_map.tsv.gz")
        audited = keyed("matching_audit.tsv.gz")
        assigned = keyed("sample_assignment.tsv.gz")
        self.assertEqual(len(mapped), 5)
        self.assertEqual(len(audited), 6)
        self.assertEqual(audited["in1::conflict"]["reason"], "ambiguous_umi")
        self.assertEqual(audited["in1::conflict"]["cell_match_grade"], "")
        self.assertEqual(assigned["in1::suffix"]["method"], "primer_suffix")
        self.assertEqual(assigned["in1::ins"]["method"], "primer_suffix")
        self.assertEqual(mapped["in1::suffix"]["cell_match_grade"], "1")
        for key, kind, length in (("del","deletion","15"), ("sub","substitution","16"),
                                  ("ins","insertion","17"), ("same","deletion,substitution","15,16")):
            row = mapped["in1::"+key]
            self.assertEqual((row["cell_match_grade"],row["cell_match_type"],row["cell_match_lengths"]),
                             ("2",kind,length))
            self.assertEqual(row["umi"], "G"*12 if key=="same" else self.umi)
        with gzip.open(out / "matched_reads.fastq.gz", "rt") as f:
            for key, row in mapped.items():
                self.assertEqual(next(f), "@"+key+"\n")
                seq, plus, quality = next(f).strip(), next(f), next(f).strip()
                self.assertEqual((plus,quality), ("+\n","I"*len(seq)))
                for field in pipeline.MATCH_FIELDS:
                    self.assertEqual(row[field], audited[key][field])
            self.assertFalse(f.readline())
        for base in (Path("."), Path("sample_reference/calls")):
            evidence = keyed(base / "read_evidence.tsv.gz")
            self.assertEqual(set(evidence), set(mapped))
            for key, row in evidence.items():
                self.assertEqual(row["cell_match_grade"], mapped[key]["cell_match_grade"])
                q = zlib.decompress(base64.b64decode(row["quality_zlib_b64"]))
                self.assertEqual((len(q), q[500]), (len(ref), 41))
                self.assertEqual(row["umi_cluster"], "[]")
                self.assertEqual((row["cell_key"],row["umi"]), ("A_"+bc,mapped[key]["umi"]))
            with gzip.open(out / base / "umi_stats.tsv.gz", "rt") as f:
                counts = {r["umi"]:int(r["n_reads"]) for r in csv.DictReader(f, delimiter="\t")}
            self.assertEqual(counts, {self.umi:4, "G"*12:1})
        manifest = json.loads((out / "run_manifest.json").read_text())
        self.assertEqual(manifest["qc"]["cell_match_grade"], {"1":1, "2":4})
        self.assertEqual(manifest["qc"]["matching"], {"matched":5,"ambiguous_umi":1})
        self.assertIn("cell_matching.py", [Path(r["path"]).name for r in manifest["code"]])
        self.assertIn("Reusing completed stage", self.run_cli("--resume").stdout)
        self.cfg["layout"] = {"umi_length": 11}
        self.config_path.write_text(json.dumps(self.cfg))
        with self.assertRaisesRegex(ValueError, "new output_dir"):
            cfg = pipeline.load_config(self.config_path)
            pipeline.inspect_inputs(cfg)
            pipeline.run_library(cfg, True)

    def test_rescue_is_one_molecule_and_transversions_are_masked(self):
        # One exact reference read and three rescued reads with a transversion.
        self.cfg["inputs"][0]["sample"] = "A"
        self.cfg["sample_tags"] = None
        self.config_path.write_text(json.dumps(self.cfg))
        base = self.reference[499]
        alt = "A" if base != "A" else "C"
        if base == "G":
            alt = "T"
        mutated = self.reference[:499] + alt + self.reference[500:]
        bc = self.bc
        barcodes = (bc, bc[:5]+bc[6:], bc[:5]+"A"+bc[6:], bc[:5]+"A"+bc[5:])
        with (self.root / "input.fastq").open("w") as f:
            for j, word in enumerate(barcodes):
                seq = (self.reference if j == 0 else mutated) + "A"*20 + self.umi
                seq += reverse_complement(word) + DEFAULTS["layout"]["tail_adapter"]
                f.write(f"@vote{j}\n{seq}\n+\n{'I'*len(seq)}\n")
        self.run_cli()
        out = self.root / "out"
        with gzip.open(out / "cell_consensus.fasta.gz", "rt") as f:
            self.assertEqual(f.read(), "")
        with gzip.open(out / "umi_variants.tsv.gz", "rt") as f:
            self.assertEqual(list(csv.DictReader(f, delimiter="\t")), [])
        with gzip.open(out / "umi_stats.tsv.gz", "rt") as f:
            row, = csv.DictReader(f, delimiter="\t")
        self.assertEqual((row["grade1_reads"], row["grade2_reads"]), ("1", "3"))
        self.assertEqual(row["aligned_sequence"], self.reference[:499] + "N" + self.reference[500:])
        self.assertEqual(row["blocked_positions"], "[500]")
        # 3 rescued vs 1 exact gives 90 / 130 weighted support, below 70%.
        self.assertEqual(row["observed_sequence"][499], "N")
        with (out / "cell_stats.tsv").open() as f:
            cell, = (r for r in csv.DictReader(f, delimiter="\t") if r["n_reads"] != "0")
        self.assertEqual((cell["status"], cell["n_umis"]), ("low_umi_depth", "1"))
        qc = json.loads((out / "run_manifest.json").read_text())["qc"]
        self.assertEqual(qc["cell_match_grade"], {"1": 1, "2": 3})

    def test_cell_match_audit_mismatch_fails_before_cleanup(self):
        cfg = pipeline.load_config(self.config_path)
        pipeline.inspect_inputs(cfg)
        report = pipeline.report
        out = self.root / "out"
        def corrupt(config):
            audit = out / "matching_audit.tsv.gz"
            text = gzip.decompress(audit.read_bytes())
            audit.write_bytes(gzip.compress(text.replace(b"\t1\texact\t", b"\t2\texact\t", 1)))
            return report(config)
        with patch.object(pipeline, "report", corrupt):
            with self.assertRaisesRegex(ValueError, "annotation differs"):
                pipeline.run_library(cfg, False)
        self.assertFalse((out / "run_manifest.json").exists())
        self.assertTrue(Path(cfg["work_dir"]).is_dir())
        self.run_cli("--resume")
        self.assertFalse(Path(cfg["work_dir"]).exists())

    def test_both_bundled_references_end_to_end(self):
        self.cfg.pop("sample_assignment")
        for name in ("hmf9", "hmf10"):
            with self.subTest(reference=name):
                reference = read_fasta(ROOT / f"assets/references/{name}.fa")[name.upper()]
                seq = "CGACTAACCTG" + reference + "A" * 20 + self.umi + reverse_complement(self.bc) + DEFAULTS["layout"]["tail_adapter"]
                with open(self.root / "input.fastq", "w") as handle:
                    for i in range(4):
                        read = seq.replace(self.umi, self.umis[i])
                        if i % 2:
                            read = reverse_complement(read)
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

    def test_empty_two_step_input_keeps_audit_headers(self):
        self.cfg["filters"] = {"min_read_length": 5000}
        self.config_path.write_text(json.dumps(self.cfg))
        self.run_cli()
        out = self.root / "out"
        with gzip.open(out / "sample_assignment.tsv.gz", "rt") as audit:
            self.assertTrue(next(audit).startswith("read_key\tsample\tmethod\t"))
            self.assertEqual(list(audit), [])
        rows = (out / "sample_assignment_summary.tsv").read_text().splitlines()
        self.assertEqual(rows, ["sample\tmethod\treason\ttag_length\treads\tmatched_reads"])
        self.assertEqual(json.loads((out / "run_manifest.json").read_text())["qc"]["sample_assignment"], {})
        self.assertEqual(json.loads((out / "run_manifest.json").read_text())["qc"]["cell_match_grade"],
                         {"1": 0, "2": 0})
        self.assertEqual(len((out / "cell_matching_summary.tsv").read_text().splitlines()), 1)
        self.assertFalse(list((self.root / "ssd").iterdir()))

    def test_summary_sample_mismatch_fails_before_cleanup(self):
        self.config_path.write_text(json.dumps(self.cfg))
        cfg = pipeline.load_config(self.config_path)
        pipeline.inspect_inputs(cfg)
        out = self.root / "out"
        report = pipeline.report

        def swapped_summary(config):
            summary = out / "sample_assignment_summary.tsv"
            summary.write_text(summary.read_text().replace("A\texact", "B\texact"))
            return report(config)

        with patch.object(pipeline, "report", swapped_summary):
            with self.assertRaisesRegex(ValueError, "per-sample matches"):
                pipeline.run_library(cfg, False)
        self.assertFalse((out / "run_manifest.json").exists())
        self.assertTrue(Path(cfg["work_dir"]).is_dir())
        self.run_cli("--resume")
        self.assertFalse(Path(cfg["work_dir"]).exists())

    def test_coverage_gate_uses_declared_interval(self):
        self.cfg.pop('sample_assignment')
        self.cfg['reference']={'builtin':'hmf9'}
        ref=read_fasta(ROOT/'assets/references/hmf9.fa')['HMF9']
        for bases,expected in ((863,'low_coverage'),(864,'pass')):
            # The read starts precisely at reference position 91.
            read='CGACTAACCTG'+ref[90:90+bases]+'A'*20+self.umi+reverse_complement(self.bc)+DEFAULTS['layout']['tail_adapter']
            # The first A in the spacer can align as one additional REF.
            # Give the spacer Q0 so only the intended target bases qualify.
            quality = "I" * (11 + bases) + "!" * 20 + "I" * (len(read) - 31 - bases)
            with (self.root/'input.fastq').open('w') as f:
                for j, umi in enumerate(self.umis):
                    f.write(f'@boundary{j}\n{read.replace(self.umi, umi)}\n+\n{quality}\n')
            self.cfg['output_dir']=f'out_{bases}'
            self.config_path.write_text(json.dumps(self.cfg))
            self.run_cli()
            with (self.root/self.cfg['output_dir']/'cell_stats.tsv').open() as f:
                row=next(r for r in csv.DictReader(f,delimiter='\t') if r['cell_key']==f'A_{self.bc}')
            self.assertEqual((int(row['covered_bases']),row['status']),(bases,expected))
            self.assertAlmostEqual(float(row['covered_fraction']),bases/1080)

    def test_one_cpu_and_parallel_produce_identical_evidence(self):
        products = ("matched_reads.fastq.gz", "read_cell_map.tsv.gz", "cell_consensus.fasta.gz",
                    "sample_assignment.tsv.gz",
                    "matching_audit.tsv.gz", "alignment_audit.tsv.gz", "cell_consensus.aligned.tsv.gz",
                    "umi_stats.tsv.gz", "umi_variants.tsv.gz", "cell_variants.tsv.gz",
                    "haplotypes.tsv.gz", "read_evidence.tsv.gz")
        self.cfg["execution"] = {"chunk_records": 1}
        outputs = []
        for threads in (1, 2):
            self.cfg.update(threads=threads, output_dir=f"out-{threads}")
            self.config_path.write_text(json.dumps(self.cfg))
            self.run_cli()
            out = self.root / self.cfg["output_dir"]
            outputs.append([gzip.decompress((out / f).read_bytes()) for f in products] +
                           [(out / f).read_bytes() for f in ("cell_stats.tsv", "qc_summary.tsv", "cell_matching_summary.tsv",
                                                            "sample_assignment_summary.tsv")])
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
        second.write_text(json.dumps({**self.cfg, "output_dir": "second", "sample_reference":True,
                                      "sample_reference_config":{"min_valid_umis":75},
                                      "inputs": [{**self.cfg["inputs"][0], "sample": "A"}], "sample_tags": None}))
        batch = self.root / "batch.json"
        settings = {"configs": [self.config_path.name, second.name], "max_parallel_libraries": 2, "cpu_budget": 2}
        batch.write_text(json.dumps(settings))
        cmd = [sys.executable, "-B", str(ROOT / "scripts/ccs_cell_barcode.py"), "--batch", str(batch)]
        plan = json.loads(subprocess.check_output(cmd + ["--dry-run"], text=True))
        self.assertEqual(plan["cpu_feasible_libraries"], 1)
        self.assertEqual(plan["libraries"][1]["sample_reference_config"]["min_valid_umis"], 75)
        self.assertEqual([lib["algorithms"]["sample_assignment"]["in1"] for lib in plan["libraries"]],
                         ["two_step", "provided"])
        self.assertTrue(all(lib["algorithms"]["cell_matching"] == "exact_then_one_edit"
                            for lib in plan["libraries"]))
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
        self.cfg["sample_reference"] = True
        self.config_path.write_text(json.dumps(self.cfg))
        command = [os.environ["CCS_TEST_SNAKEMAKE"], "--snakefile", str(ROOT / "workflow/Snakefile"),
                   "--config", f"run_config={self.config_path}", "--cores", "2"]
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        out = self.root / "out"
        self.assertEqual(set(read_fasta(out / "cell_consensus.fasta.gz")), {f"A_{self.bc}"})
        # A missing deliverable must cause the owning rule to run again.
        (out / "cell_consensus.fasta.gz").unlink()
        (out / "sample_assignment.tsv.gz").unlink()
        (out / "cell_matching_summary.tsv").unlink()
        (out / "haplotypes.tsv.gz").unlink()
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(set(read_fasta(out / "cell_consensus.fasta.gz")), {f"A_{self.bc}"})
        self.assertTrue((out / "sample_assignment.tsv.gz").exists())
        self.assertTrue((out / "sample_assignment_summary.tsv").exists())
        self.assertTrue((out / "cell_matching_summary.tsv").exists())
        self.assertTrue((out / "haplotypes.tsv.gz").exists())
        counts = out / "sample_reference/calls/reference_counts.tsv.gz"
        previous = gzip.decompress(counts.read_bytes())
        counts.unlink()
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(gzip.decompress(counts.read_bytes()), previous)
        self.cfg["consensus"] = {"min_covered_frac": 0.9}
        self.config_path.write_text(json.dumps(self.cfg))
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue((out / "run_manifest.json").exists())


if __name__ == "__main__":
    unittest.main()
