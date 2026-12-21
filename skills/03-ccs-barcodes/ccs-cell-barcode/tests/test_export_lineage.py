"""The matrix must use only explicit states and keep animals separate."""
import shutil
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from export_lineage import FILES, export
from sample_reference import rows, sha


class Matrix(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.dest = self.root/"export"
        self.a = self.fixture("a", "HMF9", {"AA":"1?", "TC":"1?", "GG":"0?", "CT":"0?", "TT":"??"})
        self.b = self.fixture("b", "HMF10", {"TC":"?1", "GT":"?0", "GG":"??"})

    def fixture(self, name, target, values, mode="sample", tag=2):
        path = self.root / name
        path.mkdir()
        with (path/"cell_stats.tsv").open("w") as f:
            print("sample\tcell_key\tcell_barcode\tcell_id\ttarget\tn_reads", file=f)
            for bc in values:
                print("a", "a_"+bc, bc, bc+"-1",target,4,sep="\t",file=f)
            print("b","b_AA","AA","AA-1",target,4,sep="\t",file=f)
        with gzip.open(path/"lineage_cells.tsv.gz","wt") as f:
            print("sample\ttarget\tcell_key\tstates\tn_ref\tn_alt\tstatus\tpanel_status\tjoint_umis\ttrusted_witnesses\twithheld_ref_positions",file=f)
            for bc,state in values.items():
                print("a",target,"a_"+bc,state,state.count("0"),state.count("1"),
                      "pass","pass","3",json.dumps([["AAC","r1",2],["GGT","r2",2 if bc=="TC" else 1]]),
                      "[]",sep="\t",file=f)
            print("b",target,"b_AA","11",0,2,sep="\t",file=f)
        with gzip.open(path/"lineage_loci.tsv.gz","wt") as f:
            print("sample\ttarget\tpos\toriginal_ref\tcurrent_ref\tsite_class\tn_matched\tn_ref\tn_alt\tn_missing",file=f)
            for i,b in enumerate("CG"):
                seq="".join(s[i] for s in values.values())
                print("a",target,i+1,b,b,"eligible",len(seq),seq.count("0"),seq.count("1"),
                      seq.count("?"),sep="\t",file=f)
        cfg=dict(analysis_interval=[1,2],consensus={"min_cell_umis":3},min_base_quality=20,
                 filters={"min_base_quality":20},lineage={"min_trusted_umis":tag},
                 source_signature=target)
        for kind in ("cells","loci"):
            shutil.copyfile(path/f"lineage_{kind}.tsv.gz",path/f"recurrent_{kind}.tsv.gz")
        hashes={name:sha(path/name) for name in FILES}
        if mode == "sample":
            (path/"reference.done.json").write_text(json.dumps({"stamp":cfg}))
            receipt={"stamp":{"reference":sha(path/"reference.done.json")},"files":hashes}
            (path/"recall.done.json").write_text(json.dumps(receipt))
        else:
            (path/"state").mkdir()
            (path/"state/report.done.json").write_text(json.dumps({"files":[{"path":f,"sha256":h}
                                                                            for f,h in hashes.items()]}))
            (path/"run_manifest.json").write_text(json.dumps({"status":"complete","scratch_state":"cleaned",
                                                               "signature":target,"config":cfg}))
        return path

    def test_two_targets_keep_unmeasured_states_and_exclude_all_unknown(self):
        result = export([self.a,self.b],"a",self.dest)
        self.assertEqual((result["whitelist"],result["matrix_cells"],result["selected_sites"],
                          result["two_per_state"]),(6,5,2,1))
        matrix = {r["cell_key"]:r for r in rows(self.dest/"matrix.tsv.gz")}
        self.assertNotIn("b_AA",matrix)
        self.assertNotIn("a_TT",matrix)
        self.assertEqual(matrix["a_AA"]["HMF10:G2A"],"?")
        self.assertEqual(matrix["a_GT"]["HMF9:C1T"],"?")
        self.assertEqual(matrix["a_GT"]["HMF10:G2A"],"0")
        self.assertEqual(matrix["a_TC"]["HMF9:C1T"],"1")
        self.assertEqual(matrix["a_TC"]["HMF10:G2A"],"1")
        self.assertEqual([r["n_missing_in_matrix"] for r in rows(self.dest/"sites.tsv")],["1","3"])
        self.assertEqual(len(list(rows(self.dest/"coverage.tsv.gz"))),6)
        with self.assertRaisesRegex(ValueError,"new matrix"):
            export([self.a],"a",self.dest)

    def test_original_accepted_but_never_mixed_with_adapted(self):
        original = self.fixture("orig","HMF10",{"AA":"01","TC":"00"},"original")
        r = export([original],"a",self.dest)
        self.assertEqual(r["information"],"terminal_only")
        with self.assertRaisesRegex(ValueError,"Incompatible"):
            export([self.a,original],"a",self.root/"other")

    def test_recurrent_separate_and_replicated_alt_pair_filter(self):
        r=export([self.a],"a",self.dest,require_pair=True)
        self.assertEqual(r["inputs"]["HMF9"]["withheld_alt"], 1)
        self.assertEqual(r["information"],"terminal_only")
        self.assertEqual(r["matrix_cells"],3)
        r=export([self.a],"a",self.root/"second",channel="recurrent")
        self.assertEqual((r["channel"],r["matrix_cells"]),("recurrent",4))
        with self.assertRaises(ValueError):
            export([self.a],"a",self.root/"error",channel="recurrent",require_pair=True)

    def test_only_confirmed_segregating_columns(self):
        r = export([self.b],"a",self.dest,2)
        self.assertEqual(r["information"],"no_selected_sites")
        self.assertFalse(list(rows(self.dest/"matrix.tsv.gz")))

    def test_reject_inconsistent_or_corrupt_sources_before_saving(self):
        other = self.fixture("other","custom",{"AA":"1?","GG":"0?"},tag=1)
        for inputs, message in (([self.a,self.a],"Duplicate target"),([self.a,other],"Incompatible")):
            with self.assertRaisesRegex(ValueError,message):
                export(inputs,"a",self.dest)
            self.assertFalse(self.dest.exists())
        with self.assertRaisesRegex(ValueError,"Missing sample"):
            export([self.a],"absent",self.dest)
        (self.a/"lineage_cells.tsv.gz").write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError,"altered"):
            export([self.a],"a",self.dest)
        self.assertFalse(self.dest.exists())


if __name__=="__main__":
    unittest.main()
