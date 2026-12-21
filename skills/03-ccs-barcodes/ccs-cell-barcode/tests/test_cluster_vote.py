"""Independent vote oracles, all-cluster accounting, thresholds, and post-call site flags."""
import csv
import gzip
import json
from pathlib import Path
import random
import sys
import tempfile
from types import SimpleNamespace
import unittest
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import ccs_cell_barcode as pipeline
import cluster_vote as cv
import site_flags
from barcode_core import reverse_complement
from cell_matching import CellMatcher, check_edit_distance
from haplotype import Reference
from molecular import DNA


def masks(s):
    return tuple(sum(1 << i for i, x in enumerate(s) if x == b) for b in DNA)


def example(s, i, grade=1):
    return SimpleNamespace(bases=masks(s), key=f"r{i}", grade=grade, trusted=grade == 1)


def family(umi, seqs, ref, params=cv.DEFAULTS):
    return cv.cluster_umi(umi, [example(s, i) for i, s in enumerate(seqs)], ref, params)


def cell(strings, ref, params=cv.DEFAULTS):
    return cv.cluster_cell([c for i, group in enumerate(strings)
                            for c in family(f"u{i}", group, ref, params)], ref, params)


class ClusterVote(unittest.TestCase):
    def setUp(self):
        self.ref = Reference("CGAA", "CGAA", [1, 4])

    def test_column_oracle_random_depth_N_ties(self):
        rng = random.Random(987)
        for n in [1, 2, 3, 4, 5, 10, 31, 32, 33, 255, 256, 1003]:
            rows = ["".join(rng.choices("ACGTNN", k=53)) for _ in range(n)]
            tally = cv.Ballots()
            for s in rows:
                tally.add(masks(s))
            truth = []
            for col in zip(*rows):
                counts = Counter(b for b in col if b != "N")
                truth.append(next((b for b,v in counts.items() if 2*v > counts.total()), "N"))
            self.assertEqual(tally.calls(), masks(truth))
            for j in range(53):
                self.assertEqual(tally.total.at(j), sum(s[j] != "N" for s in rows))

    def test_one_read_one_umi_cluster_one_vote_no_weighting(self):
        seen = []
        group = [example("CGAA", 1), example("CGAA", 2), example("TGAA", 3, 2)]
        entries = cv.cluster_umi("u", group, self.ref, cv.DEFAULTS,
                                 lambda r, cid: seen.append((r.key, cid)))
        self.assertEqual(seen, [("r1",1),("r2",1),("r3",2)])
        self.assertEqual([c.raw for c in entries], [2, 1])
        self.assertEqual([c.grade1 for c in entries], [2, 0])
        self.assertEqual([c.bases for c in entries], [masks("CGAA"), masks("TGAA")])
        result = cv.cluster_cell(entries, self.ref, cv.DEFAULTS)
        self.assertEqual(result.status, "tied_largest")
        self.assertFalse(result.supported_pass)

    def test_second_umi_cluster_can_win_the_cell(self):
        result = cell([["CGAA","CGAA","TGAA"], ["TGAA"], ["TGAA"]], self.ref)
        self.assertEqual((result.n_raw, result.n_consensuses, result.top.raw, result.top.size), (5,4,3,3))
        self.assertEqual(result.status, "pass")
        self.assertEqual(result.top.bases, masks("TGAA"))
        self.assertTrue(result.supported_pass)
        self.assertEqual(result.supported, masks("TGAA"))

    def test_largest_by_count_even_when_other_has_more_reads(self):
        result = cell([["CGAA"]*50, ["TGAA"], ["TGAA"], ["TGAA"]], self.ref)
        self.assertEqual(result.top.size,3)
        self.assertEqual(result.top.raw,3)
        self.assertEqual(result.top.bases,masks("TGAA"))
        self.assertEqual(result.status,"low_raw_fraction")
        self.assertFalse(result.supported_pass)

    def test_boundary_3_of_5_and_failures(self):
        result = cell([["CGAA"]]*3+[["TGAA"]]*2, self.ref)
        self.assertEqual(result.status,"pass")
        self.assertEqual(result.top.size/result.n_consensuses,0.6)
        self.assertEqual(result.top.raw/result.n_raw,0.6)
        self.assertEqual(cell([["CGAA"]]*3+[["TGAA"]]*2, self.ref,
                             dict(cv.DEFAULTS, min_consensus_fraction=.61)).status, "low_consensus_fraction")
        old = dict(cv.DEFAULTS, min_raw_fraction=.60, min_consensus_fraction=.60, min_raw_reads=1)
        self.assertEqual(cell([["CGAA"]]*4+[["TGAA"]]*3, self.ref, old).status,"low_both_fractions")
        self.assertEqual(cell([["CGAA"]]*4+[["TGAA"]]*3, self.ref).status,"pass")
        self.assertEqual(cell([["CGAA"]]*3+[["TGAA"]]*3, self.ref,
                             dict(cv.DEFAULTS, min_consensus_fraction=.5, min_raw_fraction=.5)).status, "tied_largest")

    def test_min_raw_reads_counts_only_winner_and_is_not_a_umi_floor(self):
        self.assertEqual(cell([["CGAA"]*2], self.ref).status, "low_raw_reads")
        self.assertEqual(cell([["CGAA"],["CGAA"],["TGAA"]], self.ref).status, "low_raw_reads")
        self.assertEqual(cell([["CGAA"]*2,["TGAA"]*8], self.ref).status, "tied_largest")
        self.assertEqual(cell([["CGAA"]*3], self.ref).status, "pass")
        self.assertEqual(cell([["CGAA"]*3], self.ref, dict(cv.DEFAULTS, min_raw_reads=4)).status,
                         "low_raw_reads")
        self.assertEqual(cell([["CGAA"]], self.ref, dict(cv.DEFAULTS, min_raw_reads=1)).status, "pass")

    def test_inclusive_raw_and_consensus_boundaries(self):
        def status(r, n, k, total):
            win = SimpleNamespace(size=k, raw=r, bases=masks("CGAA"))
            return cv.decide(win, 2, n, total, cv.DEFAULTS)
        self.assertEqual(status(6, 15, 3, 10), "pass")
        self.assertEqual(status(6, 16, 3, 10), "low_raw_fraction")
        self.assertEqual(status(6, 15, 3, 11), "low_consensus_fraction")
        self.assertEqual(status(6, 16, 3, 11), "low_both_fractions")
        self.assertEqual(status(400, 1000, 120, 400), "pass")
        self.assertEqual(status(399, 1000, 120, 400), "low_raw_fraction")
        self.assertEqual(status(400, 1000, 119, 400), "low_consensus_fraction")

    def test_real_clusters_at_both_ratio_limits_with_no_absolute_majority(self):
        # Five different cell signatures, with 3, 2, 2, 2 and 1 votes.
        groups = [["CGAA"] * 2 for _ in range(3)]
        groups += [["TGAA"] * 3, ["TGAA"], ["CAAA"], ["CAAA"], ["TAAA"], ["TAAA"], ["NGAA"]]
        result = cell(groups, self.ref)
        self.assertEqual([x.size for x in result.clusters], [3, 2, 2, 2, 1])
        self.assertEqual((result.top.raw, result.n_raw, result.top.size, result.n_consensuses), (6, 15, 3, 10))
        self.assertEqual(result.status, "pass")
        self.assertTrue(result.supported_pass)
        self.assertEqual(result.top.bases, masks("CGAA"))

    def test_consensus_does_not_recount_pcr_and_preserves_transversions(self):
        result = cell([["CGAA"]*100, ["CGAT"], ["CGAT"]], self.ref)
        self.assertEqual(result.top.bases, masks("CGAT"))
        self.assertEqual(result.supported, masks("CGAN"))
        self.assertFalse(result.supported_pass)
        self.assertEqual(result.top.votes.total.at(3),3)
        self.assertEqual(result.independent.depths[3].at(3),2)
        self.assertEqual(family("u",["CGAT","CGAC"],self.ref)[0].bases, masks("CGAN"))
        self.assertEqual(len(family("u",["CGAT","CGAC"],self.ref,
                                    dict(cv.DEFAULTS,marker_bases="acgt"))), 2)

    def test_no_reference_filling_or_partial_bridging(self):
        result = cell([["CGAA","TGAA","NGAA","NNNN"]],self.ref)
        self.assertEqual(result.n_consensuses,4)
        self.assertEqual(len(result.clusters),4)
        self.assertEqual(result.status,"tied_largest")
        self.assertEqual(cell([["NNNN"]],self.ref).status,"no_call")
        self.assertEqual(cell([],self.ref).status,"no_matched_reads")
        self.assertEqual(cell([["CGNA"]],self.ref).top.bases, masks("CGNA"))

    def test_multiple_clusters_cannot_inflate_distinct_umi_support(self):
        a = cv.UmiCluster("u",1,0,(),"r",raw=20,bases=masks("CGAA"))
        b = cv.UmiCluster("u",2,0,(),"t",raw=2,bases=masks("CGAT"))
        c = cv.UmiCluster("v",1,0,(),"s",raw=1,bases=masks("CGAT"))
        result = cv.cluster_cell([a,b,c],self.ref,cv.DEFAULTS)
        self.assertEqual(result.top.bases,masks("CGAT"))
        self.assertEqual(result.top.distinct,2)
        self.assertEqual(result.independent.total.at(0),2)
        self.assertEqual(result.independent.total.at(3),1)
        self.assertEqual(result.supported,cv.ZERO)

    def test_rare_singleton_and_replay_conservation(self):
        self.assertEqual(len(family("u",["CGAA"]*9+["TGAA"],self.ref)),2)
        self.assertEqual(len(family("u",["CGAA"]*10+["TGAA"],self.ref)),1)
        with self.assertRaisesRegex(ValueError,"replayable"):
            cv.cluster_umi("u",iter([example("CGAA",1)]),self.ref,cv.DEFAULTS)


class ConfigAndSiteFlags(unittest.TestCase):
    def test_default_requires_original_reference_and_bounds_rescue(self):
        ex=json.loads((ROOT/"assets/config.example.json").read_text())
        self.assertFalse(ex["sample_reference"])
        self.assertEqual(ex["consensus"], cv.DEFAULTS)
        self.assertEqual(ex["consensus_method"],"cluster_vote")
        with tempfile.TemporaryDirectory() as d:
            cfg=Path(d)/"c.json"
            for edit in (2,-1,1.0,True):
                cfg.write_text(json.dumps(dict(ex,cell_rescue_max_edits=edit)))
                with self.assertRaisesRegex(ValueError,"cell_rescue_max_edits"):
                    pipeline.load_config(cfg)
            for change in [dict(sample_reference=True), dict(sample_reference_config={})]:
                cfg.write_text(json.dumps(dict(ex,**change)))
                with self.assertRaisesRegex(ValueError,"original reference"):
                    pipeline.load_config(cfg)
            for change in [dict(min_raw_reads=x) for x in (0, -1, 2.5, True, "3", None)] + [
                           dict(min_raw_fraction=1.01),dict(min_consensus_fraction=0),
                           dict(marker_min_fraction=float("nan")), dict(marker_bases="magic")]:
                cfg.write_text(json.dumps(dict(ex,consensus=change)))
                with self.assertRaisesRegex(ValueError,"Invalid consensus"):
                    pipeline.load_config(cfg)

    def test_structural_one_edit_limit(self):
        bc="ACCCTCACAGGTGTTT"
        layout=pipeline.DEFAULTS["layout"]
        wl={("S",bc):dict(cell_key="S_"+bc,cell_barcode=bc,sample="S")}
        rescue=CellMatcher(layout,wl)
        exact=CellMatcher(layout,wl,0)
        for k,word in enumerate((bc,bc[:5]+"A"+bc[6:],bc[:4]+"GG"+bc[6:])):
            seq="A"*25+reverse_complement(word)
            row,_=rescue.match(seq,len(seq),"S")
            hit,_=exact.match(seq,len(seq),"S")
            self.assertEqual(hit is not None,k==0)
            if k < 2:
                self.assertEqual(check_edit_distance(row,layout,1),k)
            else:
                self.assertIsNone(row)
                bad=dict(cell_barcode=bc,cell_match_grade=2,cell_match_type="substitution",
                         cell_barcode_raw=reverse_complement(word),cell_match_lengths="16")
                with self.assertRaisesRegex(ValueError,"contradicts"):
                    check_edit_distance(bad,layout,1)
        with self.assertRaises(ValueError):
            CellMatcher(layout,wl,2)

    def test_sample_flag_boundaries_and_other_missing(self):
        p=site_flags.DEFAULTS
        self.assertEqual(site_flags.label([90,10,0,0],"C",p)[2],"mixed")
        self.assertEqual(site_flags.label([91,9,0,0],"C",p)[2],"background_alt")
        self.assertEqual(site_flags.label([99,0,0,0],"C",p)[2],"insufficient")
        def record(s,n,total=100):
            counts=[n,total-n,0,0]
            b,_,flag=site_flags.label(counts,"C",p)
            return dict(sample=s,A=n,called=total,top_base=b,local_flag=flag)
        row=record("x",98)
        peers=[record("a",2),record("b",10),record("c",0)]
        for extra,flag in (([], "insufficient_comparators"), (peers,"sample_enriched"),
                           (peers+[record("d",11)],"variable_background"),
                           (peers+[record("d",96)],"shared_background")):
            result=next(site_flags.compare([row,record("z",5,5),*extra],p))
            self.assertEqual(result["cohort_flag"],flag)
            self.assertEqual(result["other_evaluable"],len(extra))


if __name__=="__main__":
    unittest.main()
