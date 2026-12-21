"""Regressions for false completion, invalid evidence and stale calibration."""
from contextlib import closing
import gzip
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zlib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ccs_cell_barcode as runner
from barcode_core import fastq_records
from consensus_io import run_calls
from haplotype import DEFAULTS, Read, Reference
from sample_assignment import SampleCall
from sample_reference import baseline, check_paths, config_job, main, prepare, read_json, rows, sha
from sample_recall import recall
import test_pipeline


class Integrity(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.source = self.path / "source"
        self.source.mkdir()
        self.ref = self.path / "input/S/target.fa"
        self.ref.parent.mkdir(parents=True)
        self.ref.write_text(">target\nCGCGAT\n")
        self.db = self.path / "matched.sqlite"
        self.cfg = self.path / "job.json"
        self.out = self.path / "calls"
        self.entry = dict(library="lib1", target="target", matched_database="matched.sqlite",
                          reference_fasta="input/S/target.fa", source_run="source", output_dir="calls")
        self.settings = {"libraries":[self.entry], "reference_dir":"refs",
                         "sample_reference_config":{"min_valid_umis":3,"min_support_cells":1}}
        with closing(sqlite3.connect(self.db)) as db:
            db.executescript("""
               CREATE TABLE evidence(read_key TEXT PRIMARY KEY, cell_key TEXT, umi TEXT,
                    coverage TEXT, variants TEXT, qualities BLOB, grade INTEGER, tag_length INTEGER);
               CREATE INDEX by_cell_umi ON evidence(cell_key,umi,read_key);
            """)
            for umi in ("AACC", "CCGG", "TTAC"):
                db.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?)",
                           ("read"+umi, "S_TTT", umi, "[[0,6]]", '[[1,"C","T","SNV"]]',
                            zlib.compress(bytes([41])*6), 1, 11))
            db.commit()
        cfg = dict(reference={"target":"target"}, analysis_interval=[1,6], consensus=DEFAULTS)
        self.manifest = dict(status="complete", signature="toy", config=cfg,
                             reference_and_whitelist=[{"sha256":sha(self.ref)}])
        (self.source / "run_manifest.json").write_text(json.dumps(self.manifest))
        cells = [dict(cell_key="S_TTT", cell_barcode="TTT", cell_id="S_TTT", sample="S")]
        run_calls(self.source,self.db,cells,"CGCGAT","target",[1,6],DEFAULTS)
        self.entry["database_sha256"] = sha(self.db)

    def job(self):
        self.cfg.write_text(json.dumps(self.settings))
        return config_job(self.cfg, self.entry)

    def change(self, sql, *args):
        with closing(sqlite3.connect(self.db)) as db:
            db.execute(sql, args)
            db.commit()

    def dry_run(self):
        return main(["--config", str(self.cfg), "--dry-run"])

    def test_input_may_never_be_an_output_even_through_links(self):
        original = sha(self.ref)
        for directory in ("input", "source", "calls", "calls/nested", "."):
            self.settings["reference_dir"] = directory
            j = self.job()
            with self.assertRaisesRegex(ValueError, "Overlapping"):
                self.dry_run()
            with self.assertRaisesRegex(ValueError, "Overlapping"):
                prepare(j)
            self.assertEqual(sha(self.ref), original)
        self.settings["reference_dir"] = "refs"
        refs = self.path / "refs"
        refs.mkdir()
        (refs/"S").symlink_to(self.ref.parent)
        with self.assertRaisesRegex(ValueError,"linked"):
            prepare(self.job())
        (refs/"S").unlink()
        (refs/"S").mkdir()
        (refs/"S/target.fa").hardlink_to(self.ref)
        with self.assertRaisesRegex(ValueError,"linked"):
            prepare(self.job())
        self.assertEqual(sha(self.ref), original)
        self.assertFalse(self.out.exists())

    def test_duplicate_and_cross_library_paths_are_blocked(self):
        a = self.job()
        b = {**a, "library":"other", "output_dir":self.path/"other"}
        with self.assertRaisesRegex(ValueError, "multiple libraries"):
            check_paths([a,b])
        with self.assertRaisesRegex(ValueError, "Overlapping"):
            check_paths([a, {**b, "target":"t2", "reference_fasta":a["output_dir"]/"input.fa"}])

    def test_cached_results_do_not_bypass_database_verification(self):
        j = self.job()
        prepare(j)
        recall(j)
        self.change("UPDATE evidence SET variants='[]'")
        for func in (self.dry_run, lambda: prepare(j), lambda: recall(j)):
            with self.assertRaisesRegex(ValueError, "SHA256"):
                func()

    def test_empty_invalid_or_inconsistent_qualities_must_fail_at_both_entries(self):
        for q in (b"", b"not zlib", zlib.compress(bytes(6)), zlib.compress(bytes([41])*5),
                  zlib.compress(bytes([41]*5+[20])), zlib.compress(bytes([41]*5+[95]))):
            self.change("UPDATE evidence SET qualities=?",q)
            self.entry["database_sha256"] = sha(self.db)
            j = self.job()
            for func in (self.dry_run, lambda: prepare(j)):
                with self.subTest(q=q), self.assertRaisesRegex(ValueError,"quality"):
                    func()
            self.assertFalse((self.out/"reference.done.json").exists())
            self.assertFalse((self.out/"recall.done.json").exists())

    def test_invalid_grade_tag_and_index_are_rejected(self):
        for sql in ("UPDATE evidence SET grade=0", "UPDATE evidence SET grade=1,tag_length=2",
                    "UPDATE evidence SET tag_length=NULL", "DROP INDEX by_cell_umi"):
            self.change(sql)
            self.entry["database_sha256"] = sha(self.db)
            j = self.job()
            with self.assertRaises(ValueError):
                self.dry_run()
            with self.assertRaises(ValueError):
                prepare(j)

    def test_reference_only_removes_old_calls_from_current_generation(self):
        j = self.job()
        prepare(j)
        recall(j)
        self.assertEqual(next(rows(self.out/"change_support.tsv"))["new_ref"],"T")
        old_sha = sha(self.out/"recall.done.json")
        j["sample_reference_config"]["min_valid_umis"] = 4
        prepare(j)
        self.assertEqual(next(rows(self.out/"reference_counts.tsv.gz"))["new_ref"],"C")
        for name in ("recall.done.json","change_support.tsv","cell_stats.tsv","lineage_cells.tsv.gz"):
            self.assertFalse((self.out/name).exists(),name)
        archived, = (self.out/"previous").glob("*/recall.done.json")
        self.assertEqual(sha(archived),old_sha)
        self.assertEqual((archived.parent/"references/S/target.fa").read_text().splitlines()[1], "TGCGAT")
        recall(j)
        self.assertFalse(list(rows(self.out/"change_support.tsv")))

    def test_library_name_part_of_cache_and_file_identity(self):
        j=self.job()
        prepare(j)
        recall(j)
        j["library"]="lib2"
        with self.assertRaisesRegex(ValueError,"provenance"):
            recall(j)
        prepare(j)
        recall(j)
        self.assertEqual(next(rows(self.out/"reference_counts.tsv.gz"))["library"],"lib2")
        stamp = read_json(self.out/"reference.done.json")["stamp"]
        self.assertEqual((stamp["library"],stamp["target"]), ("lib2","target"))
        (self.path/"refs/S/target.fa").write_text(">target\nAACCGT\n")
        with self.assertRaisesRegex(ValueError, "do not match"):
            recall(j)

    def test_vote_injection_rejected_before_write(self):
        j = self.job()
        fake = self.path / "votes"
        fake.write_text("{}")
        with self.assertRaisesRegex(ValueError,"verified first pass"):
            prepare(j,fake)
        self.assertFalse(self.out.exists())

    def test_reject_bad_snv_and_deletion_quality(self):
        ref = Reference("CC","CC",[1,2])
        for ev in ([(1,"C","A","SNV")]*2, [(2,"C","T","SNV"),(1,"CC","C","DEL")],
                   [(1,"CC","C","DEL")], [(1,"C","C","SNV")]):
            with self.assertRaises(ValueError):
                Read.decode(ref,"a",1,"[[0,2]]",json.dumps(ev),ev,zlib.compress(bytes([21,21])),11)

    def test_identity_windows_use_real_matched_lengths_and_quality(self):
        seq="TTT" + "AAAA" + "CCCC" + "GTGT"
        qual="III" + "!III" + "III5" + "IIII"
        identity=dict(tail_start_0based=11,umi="AAAA",cell_match_lengths="4")
        call=SampleCall("S","primer_suffix","assigned","TTT",0,3)
        values=runner.window_quality(seq,qual,identity,call,"GTGT")
        self.assertEqual(values,dict(tag_min_q=40,umi_min_q=0,cell_min_q=20,tail_prefix_exact=1))
        identity.update(umi="CCC",cell_match_lengths="1")
        no_tag=SampleCall("S","provided")
        values=runner.window_quality(seq,qual,identity,no_tag,"CCCC")
        self.assertEqual(values,dict(tag_min_q="",umi_min_q=40,cell_min_q=20,tail_prefix_exact=0))
        identity.update(umi="TTT")
        with self.assertRaisesRegex(ValueError,"UMI"):
            runner.window_quality(seq,qual,identity,no_tag,"CCCC")

    def test_four_line_fastq_records_are_checked_before_alignment(self):
        p = self.path/"input.fq.gz"
        for read in ("@\nAC\n+\nII\n", "@x\nAC\n+\nI\n", "@x\nAC\n-\nII\n",
                     "@x\n\n+\n\n","@x\nAC\n+\nI \n"):
            with gzip.open(p,"wt") as f:
                f.write(read)
            with self.assertRaisesRegex(ValueError, "FASTQ"):
                list(fastq_records(p))


@unittest.skipUnless(test_pipeline.executable("pbmm2") and test_pipeline.executable("seqkit"),
                     "pbmm2/seqkit unavailable")
class Native(unittest.TestCase):
    def setUp(self):
        self.case = test_pipeline.PipelineTest()
        self.case.setUp()
        self.addCleanup(self.case.doCleanups)
        self.root = self.case.root

    def command(self, *options):
        self.case.config_path.write_text(json.dumps(self.case.cfg))
        return subprocess.run([sys.executable,str(ROOT/"scripts/ccs_cell_barcode.py"),"--config",
                               str(self.case.config_path), *options], capture_output=True, text=True)

    def test_invalid_fastq_and_slash_target_fail_dry_and_formal(self):
        p = self.root / "input.fastq"
        original = p.read_text()
        records = original.splitlines()
        records[7] = records[7][:-9]
        p.write_text("\n".join(records)+"\n")
        for opts in (["--dry-run"],[]):
            out=self.command(*opts)
            self.assertNotEqual(out.returncode,0)
            self.assertIn("Malformed",out.stderr)
        p.write_text(original)
        (self.root/"ref.fa").write_text(">custom/v1\n"+self.case.reference+"\n")
        self.case.cfg["reference"]["target"]="custom/v1"
        self.case.cfg["sample_reference"]=True
        for opts in (["--dry-run"],[],["--resume"]):
            out=self.command(*opts)
            self.assertNotEqual(out.returncode,0)
            self.assertIn("target identifier",out.stderr)
        self.assertFalse((self.root/"out").exists())

    def test_second_stage_failure_and_vote_tampering_do_not_publish(self):
        self.case.cfg["sample_reference"]=True
        self.case.config_path.write_text(json.dumps(self.case.cfg))
        config=runner.load_config(self.case.config_path)
        runner.inspect_inputs(config)
        out=self.root/"out"
        original=runner.finish_sample_reference

        def alter(settings):
            p=out/"state/reference_votes.json"
            votes=read_json(p)
            votes["counts"]["A"][50][3] += 1
            runner.dump_json(p,votes)
            original(settings)

        with patch.dict("os.environ"), patch.object(runner,"finish_sample_reference",alter):
            with self.assertRaisesRegex(ValueError,"verified first pass"):
                runner.run_library(config,False)
        self.assertFalse((out/"run_manifest.json").exists())
        self.assertTrue((out/"state/primary_manifest.json").exists())
        self.assertFalse((out/"state/cleanup.done.json").exists())
        self.case.run_cli("--resume")
        self.assertEqual(read_json(out/"run_manifest.json")["status"],"complete")
        self.assertTrue((out/"sample_reference/calls/recall.done.json").is_file())
        self.assertEqual(read_json(out/"state/run.json")["scratch_state"],"cleaned")

    def test_cleanup_failure_prevents_delivery_and_recovers(self):
        cfg=runner.load_config(self.case.config_path)
        runner.inspect_inputs(cfg)
        out=self.root/"out"
        with patch.dict("os.environ"), patch.object(runner,"clean_scratch",side_effect=OSError("stop")):
            with self.assertRaisesRegex(OSError,"stop"):
                runner.run_library(cfg,False)
        self.assertFalse((out/"run_manifest.json").exists())
        self.case.run_cli("--resume")
        self.assertTrue((out/"run_manifest.json").is_file())
        self.assertEqual(read_json(out/"state/run.json")["scratch_state"],"cleaned")


if __name__ == "__main__":
    unittest.main()
