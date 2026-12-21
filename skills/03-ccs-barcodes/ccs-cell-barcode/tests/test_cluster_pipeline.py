"""Raw synthetic CCS through the default command, saved partitions, and cohort summary."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import test_pipeline
from barcode_core import read_fasta, reverse_complement
from ccs_cell_barcode import DEFAULTS
from site_flags import merge_runs


def rows(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@unittest.skipUnless(test_pipeline.executable("pbmm2") and test_pipeline.executable("seqkit"), "missing aligners")
class ClusterIntegration(unittest.TestCase):
    def setUp(self):
        case = self.case = test_pipeline.PipelineTest("test_pooled_reverse_strands_full_sequence_and_resume")
        case.setUp()
        self.addCleanup(case.doCleanups)
        self.directory = case.root
        self.out = case.root/"out"
        self.key = "A_" + case.bc
        del case.cfg["consensus_method"]
        case.cfg["inputs"][0]["sample"] = "A"
        case.cfg["sample_tags"] = None
        case.cfg["site_flags"] = {"min_cells": 1}
        self.pos = case.reference.index("C", 380)
        self.alt = case.reference[:self.pos]+"T"+case.reference[self.pos+1:]
        self.write([case.reference, case.reference, self.alt, self.alt, self.alt], [0,0,0,1,2])

    def write(self, inserts, ids, rescue=False):
        c = self.case
        c.config_path.write_text(json.dumps(c.cfg))
        barcode = c.bc if not rescue else c.bc[:5]+"A"+c.bc[6:]
        with (self.directory/"input.fastq").open("w") as data:
            for j,(core, i) in enumerate(zip(inserts,ids)):
                seq=core+"A"*20+c.umis[i]+reverse_complement(barcode)+DEFAULTS["layout"]["tail_adapter"]
                if j%2:
                    seq=reverse_complement(seq)
                data.write(f"@x{j}\n{seq}\n+\n{'I'*len(seq)}\n")

    def test_default_two_level_call_and_late_flags(self):
        c=self.case
        plan=json.loads(c.run_cli("--dry-run").stdout)
        self.assertEqual(plan["effective_config"]["consensus_method"],"cluster_vote")
        self.assertFalse(plan["effective_config"]["sample_reference"])
        config = plan["effective_config"]["consensus"]
        self.assertEqual((config["min_raw_reads"], config["min_raw_fraction"],
                          config["min_consensus_fraction"]), (3, .4, .3))
        self.assertNotIn("sample_reference",plan["stages"])
        c.run_cli()
        self.assertFalse((self.out/"sample_reference").exists())
        self.assertEqual(read_fasta(self.out/"cell_consensus.fasta.gz"),{self.key:self.alt})
        self.assertEqual(read_fasta(self.out/"cell_consensus.supported.fasta.gz"),{self.key:self.alt})
        stats=next(r for r in rows(self.out/"cell_stats.tsv") if r["cell_key"]==self.key)
        self.assertEqual([stats[k] for k in ("n_reads","n_umis","n_consensuses","top_reads","top_consensuses",
                                               "status","supported_pass")],["5","3","4","3","3","pass","1"])
        self.assertEqual(sum(int(r["n_reads"]) for r in rows(self.out/"umi_clusters.tsv.gz")),5)
        self.assertEqual(len(rows(self.out/"read_evidence.tsv.gz")),5)
        self.assertEqual(len(rows(self.out/"cell_clusters.tsv.gz")),2)
        change,=rows(self.out/"cell_variants.tsv.gz")
        self.assertEqual((change["pos"],change["alt"],change["n_support"]),(str(self.pos+1),"T","3"))
        sites=self.directory/"combined.tsv.gz"
        merge_runs([self.out],sites)
        flags=[r for r in rows(sites) if r["local_flag"]=="background_alt"]
        self.assertEqual({(r["tier"],r["pos"],r["cohort_flag"]) for r in flags},
                         {(k,str(self.pos+1),"insufficient_comparators") for k in ("dual","supported")})
        with self.assertRaisesRegex(ValueError,"Duplicate"):
            merge_runs([self.out,self.out],self.directory/"invalid.tsv.gz")
        with self.assertRaises(FileExistsError):
            merge_runs([self.out],sites)
        self.assertIn("Reusing completed stage: report",c.run_cli("--resume").stdout)
        (self.out/"sample_sites.tsv.gz").unlink()
        c.run_cli("--resume")
        self.assertTrue((self.out/"sample_sites.tsv.gz").is_file())
        self.assertEqual(read_fasta(self.out/"cell_consensus.fasta.gz"),{self.key:self.alt})

    def test_disabled_rescue_and_empty_outputs(self):
        c=self.case
        c.cfg["cell_rescue_max_edits"]=0
        self.write([self.alt],[0],rescue=True)
        c.run_cli()
        self.assertEqual(rows(self.out/"umi_clusters.tsv.gz"),[])
        self.assertEqual(gzip.decompress((self.out/"cell_consensus.fasta.gz").read_bytes()),b"")
        self.assertEqual({r["status"] for r in rows(self.out/"cell_stats.tsv")},{"no_matched_reads"})
        self.assertEqual({r["local_flag"] for r in rows(self.out/"sample_sites.tsv.gz")},{"insufficient"})
        self.assertEqual(json.loads((self.out/"run_manifest.json").read_text())["algorithms"]["cell_matching"],
                         "exact_only")

    def test_explicit_single_read_configuration(self):
        self.case.cfg["consensus"] = {"min_raw_reads": 1, "min_raw_fraction": .6,
                                      "min_consensus_fraction": .6}
        self.write([self.alt], [0], rescue=True)
        self.case.run_cli()
        self.assertEqual(read_fasta(self.out/"cell_consensus.fasta.gz"), {self.key:self.alt})
        self.assertEqual(gzip.decompress((self.out/"cell_consensus.supported.fasta.gz").read_bytes()), b"")

    def test_missing_member_and_shallow_tiers(self):
        c=self.case
        self.write([self.alt],[0],rescue=True)
        c.run_cli()
        self.assertEqual(rows(self.out/"read_cell_map.tsv.gz")[0]["cell_edit_distance"], "1")
        stats = next(r for r in rows(self.out/"cell_stats.tsv") if r["cell_key"] == self.key)
        self.assertEqual(stats["status"], "low_raw_reads")
        self.assertEqual(gzip.decompress((self.out/"cell_consensus.fasta.gz").read_bytes()), b"")
        self.assertEqual(gzip.decompress((self.out/"cell_consensus.supported.fasta.gz").read_bytes()),b"")
        (self.out/"umi_clusters.tsv.gz").unlink()
        c.run_cli("--resume")
        self.assertEqual(len(rows(self.out/"umi_clusters.tsv.gz")),1)

    @unittest.skipUnless(os.environ.get("CCS_TEST_SNAKEMAKE"),"Optional Snakemake executable not specified")
    def test_default_snakemake(self):
        cmd=[os.environ["CCS_TEST_SNAKEMAKE"],"--snakefile",str(ROOT/"workflow/Snakefile"),
             "--config","run_config="+str(self.case.config_path),"--cores","2"]
        for _ in range(2):
            result=subprocess.run(cmd,cwd=self.directory,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            self.assertTrue((self.out/"umi_clusters.tsv.gz").is_file())
            self.assertTrue((self.out/"sample_sites.tsv.gz").is_file())
            self.assertFalse((self.out/"sample_reference").exists())
            self.assertEqual(read_fasta(self.out/"cell_consensus.fasta.gz"),{self.key:self.alt})
            (self.out/"umi_clusters.tsv.gz").unlink()


if __name__=="__main__":
    unittest.main()
