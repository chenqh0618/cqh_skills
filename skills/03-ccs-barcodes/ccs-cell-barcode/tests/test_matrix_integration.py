"""Known nested characters, mixed transcripts and non-co-occurrence from raw evidence."""
from contextlib import closing
import json
from pathlib import Path
import random
import sqlite3
import sys
import tempfile
import unittest
import zlib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from consensus_io import run_calls
from export_lineage import export
from haplotype import DEFAULTS
from recurrence import neighbors
from sample_recall import recall
from sample_reference import prepare, rows, sha


class MatrixIntegration(unittest.TestCase):
    def test_nested_marks_and_mixed_transcripts_survive_in_separate_channels(self):
        rng = random.Random(9125)
        words = []
        while len(words) < 12:
            word = "".join(rng.choices("ACGT", k=12))
            if word not in words and not set(words).intersection(neighbors(word)):
                words.append(word)
        ref = "CGC" + "A" * 57
        ct = [1, "C", "T", "SNV"]
        ga = [2, "G", "A", "SNV"]
        events = [[], [ct], [ga], [ct,ga]]
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)
            out=path/"calls"
            dbfile=path/"matched.sqlite"
            source=path/"source"
            source.mkdir()
            fa=path/"ref.fa"
            fa.write_text(">unit\n"+ref+"\n")
            cells=[]
            identities = {
                "AA": [[0]*10]*3,
                "AC": [[1]*10]*3,
                "AG": [[3]*10]*3,
                "AT": [[3]*2+[0]*8]*3,
                "CA": [[1]*2+[2]*2+[0]*6]*3,
                "CC": [[1]*2+[0]*8]*3+[[0]*10]*9,
                "CG": [[3]*10]*3,  # A 4 bp suffix never becomes a trusted witness.
                "CT": []
            }
            with closing(sqlite3.connect(dbfile)) as db:
                db.executescript("""
                  CREATE TABLE evidence(read_key TEXT PRIMARY KEY, cell_key, umi, coverage, variants,
                                        qualities, grade, tag_length);
                  CREATE INDEX by_cell_umi ON evidence(cell_key,umi,read_key);
                """)
                for bc, families in identities.items():
                    key="mouse_"+bc
                    cells.append(dict(sample="mouse",cell_key=key,cell_id=key,cell_barcode=bc))
                    for word, family in zip(words,families):
                        for j,h in enumerate(family):
                            rid=f"{key}-{word}-{j}"
                            db.execute("INSERT INTO evidence VALUES(?,?,?,?,?,?,?,?)",
                                       (rid,key,word,"[[0,60]]",json.dumps(events[h]),
                                        zlib.compress(bytes([41]*60)),1,4 if bc=="CG" else 11))
                db.commit()
            cfg={"analysis_interval":[1,60], "reference":{"target":"unit"}, "consensus":DEFAULTS}
            (source/"run_manifest.json").write_text(json.dumps(dict(status="complete",
                config=cfg,signature="known",reference_and_whitelist=[{"sha256":sha(fa)}])))
            run_calls(source,dbfile,cells,ref,"unit",[1,60],DEFAULTS)
            j=dict(library="synthetic", matched_database=dbfile, database_sha256=sha(dbfile),
                   source_run=source,reference_fasta=fa,target="unit",reference_dir=path/"refs",output_dir=out)
            prepare(j)
            recall(j)
            core={r["cell_key"]:r for r in rows(out/"lineage_cells.tsv.gz")}
            repeated={r["cell_key"]:r for r in rows(out/"recurrent_cells.tsv.gz")}
            self.assertEqual(core["mouse_CC"]["states"][0],"0")
            self.assertEqual(repeated["mouse_CC"]["withheld_ref_positions"],"[1]")
            self.assertEqual(repeated["mouse_CA"]["unphased"],"1")
            self.assertEqual(repeated["mouse_CA"]["states"][:2],"??")
            self.assertEqual(repeated["mouse_AT"]["joint_umis"],"3")
            self.assertEqual(core["mouse_CG"]["states"],"?"*60)
            self.assertNotIn("mouse_CT",core)
            evidence = list(rows(out / "recurrent_joint_support.tsv.gz"))
            self.assertEqual(len(evidence), 12)
            self.assertEqual({r["cell_key"] for r in evidence},
                             {"mouse_AC", "mouse_AG", "mouse_AT", "mouse_CC"})
            for r in evidence:
                mixed = r["cell_key"] in ("mouse_AT", "mouse_CC")
                self.assertEqual(r["positions"], "[1,2]" if r["cell_key"] in ("mouse_AT", "mouse_AG") else "[1]")
                self.assertEqual(r["joint_ref_reads"], "8" if mixed else "0")
                self.assertEqual(r["joint_alt_reads"], "2" if mixed else "10")
                self.assertEqual(r["repeated_ref"], str(int(mixed)))
                self.assertEqual(r["alt_dominant"], str(int(not mixed)))
                self.assertEqual(bool(r["ref_read_key"]), mixed)
                self.assertTrue(r["alt_read_key"].startswith(r["cell_key"] + "-" + r["umi"]))
                self.assertEqual(int(r["other_complete_reads"]) + int(r["incomplete_reads"]), 0)
            for mode,expected in [
                ("core",{"AA":"00","AC":"10","AG":"11","CC":"?0"}),
                ("recurrent",{"AA":"00","AC":"10","AG":"11","AT":"11","CC":"10"})
            ]:
                result=export([out],"mouse",path/mode,channel=mode)
                self.assertEqual(result["selected_sites"],2)
                table={r["cell_key"].split("_")[1]:r["unit:C1T"]+r["unit:G2A"]
                       for r in rows(path/mode/"matrix.tsv.gz")}
                self.assertEqual(table,expected)


if __name__=="__main__":
    unittest.main()
