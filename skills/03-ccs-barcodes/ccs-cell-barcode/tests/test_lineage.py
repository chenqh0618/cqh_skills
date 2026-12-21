"""Adversarial molecular mixtures, missingness, provenance and phase."""
from collections import Counter
from contextlib import closing
import csv
import gzip
import json
from pathlib import Path
import random
import sqlite3
import sys
import tempfile
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import cigar_evidence, read_fasta
from consensus_io import run_calls
from haplotype import DEFAULTS, Read, Reference, call_cell, call_umi, ranges
from lineage import (DEFAULTS as LINEAGE, characters, cross_reference_conflicts, excluded,
                     panel_call, resolve_lineage, states)
from molecular import (DNA, CellBases, Depth, bits, competing_weights, flag_neighbors, minimum,
                       passes, secondary_minimum)
from sample_recall import Recoder


class AlleleEvidence(unittest.TestCase):
    def setUp(self):
        self.seq = "CGCT" + "A" * 56
        self.ref = Reference(self.seq, self.seq, [1, len(self.seq)])
        self.p = dict(DEFAULTS)
        self.n = 0

    def read(self, changes="", grade=1, tag=11, q=40, ref=None):
        ref = ref or self.ref
        self.n += 1
        mask = ref.region
        events = []
        for i, b in enumerate(changes):
            if b == "?":
                mask &= ~(1 << i)
            elif b in DNA and b != ref.seq[i]:
                events.append((i + 1, ref.seq[i], b, "SNV"))
        qual = zlib.compress(bytes(q+1 if mask & (1 << i) else 0 for i in range(len(ref.seq))))
        return Read.decode(ref, f"r{self.n}", grade, json.dumps(list(ranges(mask))),
                           json.dumps(events), events, qual, tag)

    def evaluate(self, groups, review=(), settings=None, ref=None):
        ref = ref or self.ref
        options = resolve_lineage({**(settings or {}), "exclude_positions": list(review)},
                                  ref.original, "test", [1, len(ref.seq)])
        sources = groups if isinstance(groups, dict) else {str(i): rs for i, rs in enumerate(groups)}
        umis = [call_umi(k, r, ref, self.p) for k, r in sources.items()]
        flag_neighbors(umis)
        obs = CellBases(umis, ref, self.p)
        cell = call_cell("cell", umis, sources.__getitem__, ref, self.p, observed=obs)[0]
        mask = excluded(ref, options)
        panel, members = panel_call("cell", umis, sources, ref, self.p, obs, cell, mask)
        chars = characters(members, sources, ref, obs, panel, mask,
                           self.p["min_cell_umis"], options)
        self.assertFalse((chars.ref | chars.alt) & mask)
        self.assertFalse(chars.ref & chars.alt)
        return cell, panel, chars, obs, umis

    def test_e51_majority_cannot_disappear_before_competition(self):
        groups = [[self.read("A") for _ in range(n)] + [self.read("C")] for n in (42,72,175)]
        cell, _, ch, obs, umis = self.evaluate(groups)
        self.assertEqual([d.at(0) for d in obs.reads], [289,3,0,0])
        self.assertEqual([d.at(0) for d in obs.calls], [3,0,0,0])
        self.assertEqual(self.ref.observed(obs.observed)[0], "A")
        self.assertTrue(all(u.molecule.blocked & 1 and not u.direct & 1 for u in umis))
        self.assertFalse((cell.direct | ch.ref | ch.alt) & 1)

    def test_across_umIs_off_axis_majority_cannot_yield_ref(self):
        cell, _, ch, obs, _ = self.evaluate([[self.read("C")]]*3 + [[self.read("A")]]*9)
        self.assertTrue(obs.blocked & 1)
        self.assertEqual((cell.direct | ch.ref | ch.alt) & 1, 0)

    def test_mask_is_applied_before_both_clustering_levels(self):
        groups = [[self.read("TA"), self.read("TA"), self.read("TG"), self.read("TG")] for _ in range(3)]
        cell, panel, ch, obs, _ = self.evaluate(groups, [2])
        self.assertNotEqual(cell.status, "pass")
        self.assertEqual((panel.status, panel.alt, panel.direct & 2), ("pass", 1, 0))
        self.assertEqual((ch.alt, ch.joint, ch.replicated), (1,3,3))
        self.assertEqual(obs.discordant.at(1), 3)
        self.assertEqual([d.at(1) for d in obs.reads], [6,0,6,0])

    def test_independent_cell_sites_are_not_synthetic_haplotypes(self):
        groups = [[self.read("T?"), self.read("?A")] for _ in range(4)]
        cell, _, ch, _, _ = self.evaluate(groups, settings={"min_replicated_umis":0})
        self.assertNotEqual(cell.status, "pass")
        self.assertEqual((ch.local_alt, ch.alt, ch.joint), (3,0,0))
        self.assertEqual(ch.reason, "no_joint_witness_threshold")
        self.assertEqual(states(ch.ref, ch.alt, len(self.seq))[:2], "??")

    def test_pairwise_support_does_not_imply_triple(self):
        groups = [[self.read("TA?"), self.read("?AT"), self.read("T?T")] for _ in range(5)]
        _, _, ch, _, _ = self.evaluate(groups)
        self.assertEqual((ch.local_alt, ch.alt, ch.joint), (7,0,0))

    def test_true_joint_alt_survives_low_total_coverage_with_real_reads(self):
        groups = [[self.read("TAT" + "?"*57), self.read("TAT" + "?"*57)] for _ in range(4)]
        cell, _, ch, _, _ = self.evaluate(groups)
        self.assertEqual((cell.status, cell.alt), ("low_coverage", 7))
        self.assertEqual((ch.alt, ch.joint, ch.trusted, ch.replicated), (7,4,4,4))
        self.assertEqual(states(ch.ref, ch.alt, len(self.seq)), "111"+"?"*57)
        self.assertEqual([x[1] for x in json.loads(ch.witnesses)], ["r1","r3","r5","r7"])

    def test_ref_at_disjoint_read_is_not_imputed_on_a_mutated_template(self):
        groups = [[self.read("T?"),self.read("T?"),self.read("?G"),self.read("?G")] for _ in range(3)]
        _, _, ch, _, _ = self.evaluate(groups)
        self.assertEqual(ch.alt, 1)
        self.assertTrue(ch.local_ref & 2)
        self.assertFalse(ch.ref & 2)

    def test_mixture_retains_common_character_and_does_not_call_conflicting_site(self):
        groups = [[self.read("TA")]*2 for _ in range(4)] + [[self.read("TG")]*2 for _ in range(4)]
        full, _, ch, obs, _ = self.evaluate(groups)
        self.assertEqual(full.status, "multiple_haplotypes")
        self.assertEqual((ch.alt, obs.multiple, ch.ref & 2), (1,2,0))

    def test_near_singletons_flagged_not_collapsed_or_counted_as_clean(self):
        groups = {"ACGTAGCTGCTA":[self.read("T") for _ in range(3)],
                  "ACGTAGCTGCTC":[self.read("T")], "CGTAGCTGCTAC":[self.read("T")]}
        cell, _, ch, obs, umis = self.evaluate(groups)
        self.assertEqual((cell.tally.n, cell.alt, obs.near, ch.alt), (3,1,2,0))
        self.assertEqual([v.molecule.near for v in umis], ["","hamming1","shift1"])
        self.assertEqual(umis[1].molecule.near_depth, 3)
        self.assertEqual(umis[1].molecule.near_anchor, umis[0].key)
        self.assertEqual((obs.calls[3].at(0), obs.clean[3].at(0)), (3,1))

    def test_tag_grade_and_read_replication_cannot_be_replaced_by_pcr_depth(self):
        for kw in (dict(grade=2), dict(tag=4), dict(tag=9), dict(tag=None)):
            f, _, ch, _, umis = self.evaluate([[self.read("T", **kw)]*20 for _ in range(4)])
            self.assertEqual((f.status, ch.alt), ("pass",0))
            self.assertTrue(all(not u.trusted_witness for u in umis))
        _, _, a, _, _ = self.evaluate([[self.read("T")] for _ in range(4)])
        self.assertEqual(a.alt, 0)
        _, _, b, _, _ = self.evaluate([[self.read("T",tag=0)]*2 for _ in range(3)])
        self.assertEqual(b.alt, 1)

    def test_cannot_use_an_unrelated_grade1_read_as_a_witness(self):
        groups = [[self.read("T",grade=2),self.read("T",grade=2),self.read("?")] for _ in range(4)]
        _, _, ch, obs, _ = self.evaluate(groups)
        self.assertEqual((obs.core[3].at(0), ch.alt), (0,0))

    def test_extra_alt_witness_is_rechecked_and_trusted_read_is_separate(self):
        groups = [[self.read("?"), self.read("C", q=20, grade=2), self.read("T",q=40)] for _ in range(3)]
        cell, _, _, obs, umis = self.evaluate(groups)
        self.assertEqual((cell.status, cell.alt), ("pass",1))
        self.assertEqual([u.trusted_witness for u in umis], ["r3","r6","r9"])
        self.assertEqual(obs.calls[3].at(0), 0)

    def test_changed_reference_retains_both_alleles(self):
        ref = Reference(self.seq, "T"+self.seq[1:], [1,len(self.seq)])
        groups = [[self.read("T", ref=ref)]*2 for _ in range(5)]
        groups += [[self.read("C", ref=ref)]*2 for _ in range(3)]
        cell, _, ch, obs, _ = self.evaluate(groups, ref=ref)
        self.assertTrue(cross_reference_conflicts(ref,obs,3) & 1)
        self.assertEqual((cell.direct | ch.ref | ch.alt) & 1, 0)
        self.assertEqual([d.at(0) for d in obs.calls], [0,3,0,5])

    def test_strict_at_positions_require_the_same_depth_as_cg(self):
        groups = [[self.read("CGCT")]] + [[self.read("CGC?")]]*2
        cell, _, _, _, _ = self.evaluate(groups)
        self.assertEqual((cell.status,cell.direct & 8), ("pass",0))

    def test_dense_sparse_quality_and_depth_carry_against_scalar(self):
        rng = random.Random(419)
        reads = [self.read("".join(rng.choices("ACGT?", k=60)),tag=11,
                           q=rng.randint(20,55),grade=rng.randint(1,2)) for _ in range(128)]
        for mask in (self.ref.region, 0xff):
            weights = competing_weights(reads,self.ref,mask,3,4)
            for i in bits(mask):
                expected = [sum(min(40,r.q[i]-1)*(4 if r.grade==1 else 3) for r in reads
                                if r.bases[j] & (1<<i)) for j in range(4)]
                self.assertEqual(weights[i], expected)
        combined = Depth()
        for rs in (reads[:2],reads[2:4],reads[4:]):
            d = Depth()
            for r in rs:
                d.add(r.bases[1])
            combined.merge(d)
        self.assertEqual([combined.at(i) for i in range(60)],
                         [sum(bool(r.bases[1] & (1 << i)) for r in reads) for i in range(60)])

    def test_integer_boundaries(self):
        self.assertEqual(secondary_minimum(100, {**self.p,"secondary_frac":.07}), 7)
        self.assertEqual(minimum(1080,.8), 864)
        self.assertTrue(passes(55,100,.55))
        self.assertTrue(passes(2,3,2/3))
        reads = [self.read("C")]*93 + [self.read("T")]*7
        self.assertTrue(call_umi("u",reads,self.ref,{**self.p,"secondary_frac":.07}).conflict)
        reads = [self.read("T")]*55 + [self.read("?")]*45
        self.assertTrue(call_umi("u",reads,self.ref,{**self.p,"min_complete_frac":.55,
                                                    "dominant_frac":.54}).eligible)

    def test_special_positions_are_bound_to_verified_reference_and_overridable(self):
        seq = read_fasta(ROOT / "assets/references/hmf10.fa")["HMF10"]
        args = (seq,"HMF10",[91,1170])
        self.assertEqual(resolve_lineage({},*args)["exclude_positions"], [419,756])
        self.assertEqual(resolve_lineage({"exclude_positions":[]},*args)["exclude_positions"], [])
        self.assertEqual(resolve_lineage({},seq,"HMF10",[500,900])["exclude_positions"], [756])
        self.assertEqual(resolve_lineage({},seq+"C","HMF10",[1,1170])["exclude_positions"], [])
        for setting in ({"exclude_positions":[419,419]}, {"exclude_positions":[1]},
                        {"exclude_positions":True}, {"min_trusted_umis":False},
                        {"min_replicated_umis":-1}, {"typo":1}):
            with self.assertRaises(ValueError):
                resolve_lineage(setting,*args)


class Realign(unittest.TestCase):
    def test_anchor_observation_matches_direct_cigar_recode(self):
        try:
            import pysam
        except ImportError:
            self.skipTest("pysam unavailable")
        for event in ("INS", "DEL", "DEL_INS"):
            for observed in "GAC":
                r = pysam.AlignedSegment()
                r.query_name = "test"
                old, new = "CGGTA", "CAGTA"
                middle = {"DEL":"", "INS":"TGG", "DEL_INS":"TT"}[event]
                r.query_sequence = "C"+observed+middle+"TA"
                r.query_qualities = [40]*len(r.query_sequence)
                r.reference_start = 0
                r.cigartuples = ([(0,2)] + {"DEL":[(2,1)],"INS":[(1,2),(0,1)],
                                              "DEL_INS":[(2,1),(1,2)]}[event] + [(0,2)])
                cov, ev, q = cigar_evidence(r,old)
                ncov, nev, nq = cigar_evidence(r,new)
                recoder = Recoder(old,new)
                translated, text = recoder.translate(recoder.covered_changes(json.dumps(cov)), json.dumps(ev))
                self.assertEqual((ncov,nq,tuple(nev)), (cov,q,translated))
                ref = Reference(old,new,[1,5])
                read = Read.decode(ref,"w",1,json.dumps(cov),text,translated,q,11)
                self.assertTrue(read.bases[DNA.index(observed)] & 2)
                if "DEL" in event:
                    self.assertFalse(sum(read.bases) & 4)


if __name__ == "__main__":
    unittest.main()
