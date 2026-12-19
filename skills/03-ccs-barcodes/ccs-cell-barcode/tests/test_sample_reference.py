"""Boundary and allele semantics for fixed-coordinate sample calibration."""
from contextlib import closing
import json
import sqlite3
import sys
from pathlib import Path
import tempfile
import unittest
import zlib
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from sample_reference import (DEFAULTS, VOTE_FIELDS, baseline, choose, config_job,
                              prepare, read_census, reference_config, replay_votes, rows, sha)
from haplotype import DEFAULTS as CONSENSUS
from analysis_interval import project, resolve_interval
from sample_recall import Recoder, recall
from consensus_io import run_calls


class SampleReferences(unittest.TestCase):
    def test_source_interval_must_be_explicit_even_with_override(self):
        with tempfile.TemporaryDirectory() as root:
            run = Path(root)
            ref = run / "reference.fa"
            ref.write_text(">custom\nACGT\n")
            config = {"reference": {"target": "custom"}}
            manifest = {"config": config, "status": "complete",
                        "reference_and_whitelist": [{"sha256": sha(ref)}]}
            job = {"source_run": run, "target": "custom", "reference_fasta": ref}
            for value in (None, "full", [0, 4]):
                if value is not None:
                    config["analysis_interval"] = value
                (run / "run_manifest.json").write_text(json.dumps(manifest))
                with self.subTest(value=value), self.assertRaisesRegex(ValueError, "analysis_interval"):
                    baseline({**job, "analysis_interval": [1, 3]})
            config["analysis_interval"] = [2, 4]
            (run / "run_manifest.json").write_text(json.dumps(manifest))
            baseline(job)
            self.assertEqual(job["analysis_interval"], [2, 4])
            job["analysis_interval"] = "full"
            baseline(job)
            self.assertEqual(job["analysis_interval"], [1, 4])

    def test_coverage_and_strict_frequency(self):
        for ref, counts, expected, reason in [
            ("G", [0, 0, 0, 0, 0], "G", "no_coverage"),
            ("G", [99, 99, 120, 120, 21], "G", "low_valid_umis"),
            ("G", [201, 100, 100, 100, 0], "G", "low_valid_fraction"),
            ("G", [200, 100, 100, 90, 0], "G", "low_alt_frequency"),
            ("G", [200, 100, 100, 91, 0], "A", "changed"),
            ("C", [200, 100, 110, 100, 10], "T", "changed"),
            ("A", [100, 100, 100, 0, 0], "A", "not_directional_target"),
            ("T", [100, 100, 100, 0, 0], "T", "not_directional_target"),
        ]:
            with self.subTest(ref=ref, counts=counts):
                new, fields = choose(ref, counts, DEFAULTS)
                self.assertEqual((new, fields[-1]), (expected, reason))
                self.assertEqual(fields[3], fields[4] + fields[5])
        self.assertEqual(choose("G", [0]*5, DEFAULTS, False)[1][-1], "outside_interval")
        self.assertEqual(choose("C", [100, 100, 100, 90, 0],
                                reference_config({"alt_frequency": 0.89}))[0], "T")

    def test_reference_parameter_validation(self):
        for section in [None, {"typo": 1}, {"min_valid_umis": True}, {"min_valid_umis": 0},
                        {"min_valid_umis": 1.5}, {"min_valid_fraction": -0.1},
                        {"alt_frequency": 1.1}, {"alt_frequency": float("nan")},
                        {"alt_frequency": "0.95"}]:
            with self.subTest(section=section), self.assertRaises(ValueError):
                reference_config(section)

    def test_interval_bounds(self):
        self.assertEqual(resolve_interval(None,'HMF9','CGTA'),[1,4])
        self.assertEqual(resolve_interval('full','custom','CGTA'),[1,4])
        for value in ([0,4],[2,1],[1,5],[True,3],['1',4]):
            with self.subTest(value=value),self.assertRaises(ValueError):
                resolve_interval(value,'custom','CGTA')

    def test_boundary_deletion_does_not_restore_reference(self):
        # Callable region 3..8. DEL at 2 deletes 3,4. DEL at 7 deletes 8,9.
        # A separate read can still provide callable evidence at 3 and 8.
        changes=[[2,'CGT','C','DEL'],[4,'T','TA','INS'],[5,'A','T','SNV'],[7,'GTA','G','DEL']]
        coverage,events=project('[[0,10]]',json.dumps(changes),3,8)
        self.assertEqual(json.loads(coverage),[[4,7]])
        self.assertEqual(json.loads(events),[[5,'A','T','SNV']])
        self.assertEqual(json.loads(project('[[0,10]]','[]',3,8)[0]),[[2,8]])
        inside=[[3,'GT','G','DEL'],[7,'G','GC','INS'],[8,'T','C','SNV']]
        self.assertEqual(json.loads(project('[[0,10]]',json.dumps(inside),3,8)[1]),inside)

    def test_reference_census_only_sees_assay_interval(self):
        ref='ACGTAC'
        with closing(sqlite3.connect(':memory:')) as db:
            db.execute('CREATE TABLE evidence (cell_key,coverage,variants)')
            events=[[1,'A','T','SNV'],[2,'CG','C','DEL'],[4,'T','A','SNV']]
            db.execute('INSERT INTO evidence VALUES (?,?,?)',('K','[[0,6]]',json.dumps(events)))
            table,nreads=read_census(db,ref,['S'],{'K':'S'},[3,6])
        self.assertEqual(nreads,{'S':1})
        self.assertEqual(table['S'][3][1]["A"], 1)
        self.assertEqual([r[0] for r in table['S']],[0,0,0,1,1,1])

    def test_reverse_substitution_and_no_call(self):
        r=Recoder('G','A')
        self.assertEqual(r.translate((0,),'[]')[0],((1,'A','G','SNV'),))
        self.assertEqual(r.translate((0,),'[[1,"G","A","SNV"]]')[0],())
        self.assertEqual(r.translate((),'[]')[0],())

    def test_same_anchor_and_deletion_span(self):
        r=Recoder('GGTC','TACC')
        found,_=r.translate((0,1,2),'[[1,"G","GA","INS"],[1,"GGT","G","DEL"]]')
        self.assertEqual(set(found),{(1,'T','G','SNV'),(1,'T','TA','INS'),(1,'TAC','T','DEL')})

    def test_unchanged(self):
        r=Recoder('ACGT','ACGT')
        self.assertEqual(r.translate((),'[[2,"C","T","SNV"]]')[0],((2,'C','T','SNV'),))


class ReferenceVotes(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)
        self.dbfile = self.path / "matched.sqlite"
        self.db = sqlite3.connect(self.dbfile)
        self.addCleanup(self.db.close)
        self.db.executescript("""
            CREATE TABLE evidence(read_key TEXT PRIMARY KEY, cell_key, umi, coverage, variants, qualities, grade);
            CREATE INDEX by_cell_umi ON evidence(cell_key,umi,read_key);
        """)
        self.ref = "CGCGAT"
        self.ct = [1, "C", "T", "SNV"]
        self.ga = [2, "G", "A", "SNV"]
        self.number = 0

    def add(self, umi, events, n=1, cell="K", coverage="[[0,6]]", grade=1, q=40):
        for _ in range(n):
            self.number += 1
            quality = zlib.compress(bytes([q + 1] * len(self.ref)))
            self.db.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?)",
                            (str(self.number), cell, umi, coverage, json.dumps(events), quality, grade))

    def votes(self, params=CONSENSUS):
        return replay_votes(self.db, self.ref, {"K": "S", "L": "S", "M": "other"},
                            [1, 6], params)["counts"]["S"]

    def test_pcr_depth_and_distinct_cell_umis(self):
        self.add("u", [self.ga], 1000)
        self.add("u", [], cell="L")
        self.add("u", [self.ga], cell="M")
        self.add("v", [], grade=2)
        with patch("sample_reference.CACHE_READS", 0):
            self.assertEqual(self.votes()[1], [3, 3, 3, 1, 0])
        self.assertEqual(self.votes()[1], [3, 3, 3, 1, 0])

    def test_trusted_secondaries_and_no_double_count_of_primary(self):
        self.add("u", [self.ct], 8)
        self.add("u", [self.ga], 2, coverage="[[0,2]]")
        self.assertEqual(self.votes()[:3], [[1,1,2,1,1], [1,1,2,1,1], [1,1,1,0,0]])
        strict = {**CONSENSUS, "secondary_reads": 3}
        self.assertEqual(self.votes(strict)[0], [1,1,1,1,0])
        self.assertEqual(self.votes(strict)[1], [1,1,1,0,0])

    def test_ambiguous_three_clusters_share_a_site_and_weak_cluster_abstains(self):
        self.add("u", [self.ct], 2)
        self.add("u", [self.ga], 2)
        self.add("u", [self.ct, self.ga], 2)
        self.add("u", [], 1)
        self.add("v", [self.ct])
        self.add("v", [self.ga])
        self.assertEqual(self.votes()[:3], [[2,1,3,2,1], [2,1,3,2,1], [2,1,3,0,1]])

    def test_non_directional_snv_and_deleted_base_are_only_covered(self):
        self.add("u", [[1,"C","A","SNV"], [2,"G","T","SNV"],
                       [3,"CG","C","DEL"], [5,"A","AT","INS"]])
        depths = self.votes()
        self.assertEqual(depths, [[1,0,0,0,0], [1,0,0,0,0], [1,1,1,0,0],
                                  [1,0,0,0,0], [1,1,1,0,0], [1,1,1,0,0]])

    def test_witness_and_quality_rules_apply_before_voting(self):
        self.add("u", [self.ct], coverage="[[0,1],[2,6]]")
        self.add("u", [self.ga], coverage="[[1,6]]")
        self.add("u", [], grade=2, q=20)
        self.assertEqual(self.votes(), [[1,0,0,0,0]] * 6)
        self.add("v", [self.ct])
        self.add("v", [], grade=2, q=20)
        self.add("v", [], coverage="[[1,6]]")
        self.assertEqual(self.votes()[0], [2,1,1,1,0])
        self.assertEqual(self.votes({**CONSENSUS, "rescued_weight": 1})[0], [2,0,0,0,0])

    def test_independent_recall_and_threshold_checkpoint(self):
        for i in range(100):
            self.add(str(i), [self.ct, self.ga] if i < 91 else [self.ct])
        self.add("extra", [[1,"C","A","SNV"], [2,"G","T","SNV"]], 2000)
        self.db.commit()
        source = self.path / "source"
        source.mkdir()
        ref = self.path / "ref.fa"
        ref.write_text(">target\n" + self.ref + "\n")
        cfg = {"reference":{"target":"target"}, "analysis_interval":[1,6], "consensus":CONSENSUS}
        (source/"run_manifest.json").write_text(json.dumps({
            "status":"complete", "signature":"test", "config":cfg,
            "reference_and_whitelist":[{"sha256":sha(ref)}]}))
        cells = [{"cell_key":"K", "cell_barcode":"K", "cell_id":"K", "sample":"S"}]
        run_calls(source, self.dbfile, cells, self.ref, "target", [1,6], CONSENSUS)
        original = sha(source/"umi_stats.tsv.gz")
        entry = {"source_run":"source", "reference_fasta":"ref.fa", "library":"toy",
                 "matched_database":"matched.sqlite", "database_sha256":sha(self.dbfile),
                 "output_dir":"calls", "target":"target",
                 "sample_reference_config":{"min_valid_umis":100}}
        config = self.path/"batch.json"
        config.write_text(json.dumps({"reference_dir":"refs","libraries":[entry],
                                      "sample_reference_config":{"min_valid_umis":101,"alt_frequency":0.9}}))
        job = config_job(config, entry)
        self.assertEqual(job["sample_reference_config"], DEFAULTS)
        prepare(job)
        recall(job)
        out = self.path/"calls"
        self.assertEqual((self.path/"refs/S/target.fa").read_text().splitlines()[1], "TACGAT")
        counts = list(rows(out/"reference_counts.tsv.gz"))
        evidence = list(rows(out/"change_support.tsv"))
        self.assertEqual(len(evidence), 2)
        for i, r in enumerate(evidence):
            self.assertEqual(r["cover_umis"], "101")
            self.assertEqual(r["valid_umis"], "100")
            self.assertEqual(r["cover_reads"], "2100")
            for name in VOTE_FIELDS[1:]:
                self.assertEqual(r[name], counts[i][name])
        self.assertEqual(sha(source/"umi_stats.tsv.gz"), original)
        job["sample_reference_config"]["alt_frequency"] = 0.91
        prepare(job)
        recall(job)
        self.assertEqual((self.path/"refs/S/target.fa").read_text().splitlines()[1], "TGCGAT")
        self.assertEqual(len(list(rows(out/"change_support.tsv"))), 1)
        job["analysis_interval"] = [2, 6]
        prepare(job)
        recall(job)
        self.assertEqual((self.path/"refs/S/target.fa").read_text().splitlines()[1], self.ref)
        self.assertEqual(next(rows(out/"reference_counts.tsv.gz"))["decision_reason"], "outside_interval")


if __name__=='__main__':unittest.main()
