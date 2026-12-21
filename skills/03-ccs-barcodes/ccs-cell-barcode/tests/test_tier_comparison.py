"""Cross-tier annotation is separate from all raw read and cluster operations."""
import csv
import gzip
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"workflow"))
from compare_tiers import compare, load_sites


def row(sample, tier, alt, counts, status, peers):
    return dict(sample=sample,target="HMF10",tier=tier,pos=889,ref="C",top_base=alt,
                local_flag="background_alt" if status in ("shared_background","sample_enriched") else status,
                cohort_flag=status,other_evaluable=peers,called=sum(counts),**dict(zip("ACGT",counts)))


class TierComparison(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path=Path(tmp.name)/"flags.tsv.gz"
        self.rows=[]
        for tier in ("dual","supported"):
            self.rows.append(row("X",tier,"G",[0,1,149,0],"sample_enriched",3))
            self.rows.extend(row(s,tier,"C",[0,100,0,0],"reference",3) for s in "ABC")

    def load(self):
        with gzip.open(self.path,"wt",newline="") as f:
            out=csv.DictWriter(f,list(self.rows[0]),delimiter="\t")
            out.writeheader()
            out.writerows(self.rows)
        return load_sites(self.path)

    def test_same_allele_in_both_tiers(self):
        agreed,review,totals=compare(self.load())
        self.assertEqual([r["change"] for r in agreed],["C889G"])
        self.assertFalse(review)
        self.assertEqual(len(totals),4)
        self.assertEqual(sum(r["concordant"] for r in totals),1)

    def test_disappearing_peer_is_reported_in_review(self):
        self.rows.extend([row("Y","dual","G",[0,0,400,0],"shared_background",4),
                          row("Y","supported","G",[0,0,15,0],"insufficient",4)])
        self.rows[0].update(cohort_flag="shared_background",other_evaluable=4)
        agreed,review,_=compare(self.load())
        self.assertFalse(agreed)
        self.assertEqual(review[0]["supported_low_depth_alt_cells"],15)
        self.assertEqual(review[0]["dual_flag"],"shared_background")

    def test_same_position_different_alleles_do_not_match(self):
        self.rows[4]=row("X","supported","T",[0,0,0,150],"sample_enriched",3)
        agreed,review,_=compare(self.load())
        self.assertFalse(agreed)
        self.assertEqual({r["change"] for r in review},{"C889G","C889T"})

    def test_incomplete_or_duplicate_data_are_rejected(self):
        last=self.rows.pop()
        with self.assertRaisesRegex(ValueError,"Missing tier"):
            self.load()
        self.rows.extend([last,last])
        with self.assertRaisesRegex(ValueError,"duplicate"):
            self.load()


if __name__=="__main__":
    unittest.main()
