"""Minority-allele evidence is counted per UMI without inventing a clonal state."""
from base64 import b64encode
import json
from pathlib import Path
import sys
import unittest
import zlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from haplotype import DEFAULTS
from recurrence import Family, assess, decode_families, joint_counts, separate


def family(word, profiles):
    group = Family(word)
    for k,mask in enumerate(profiles):
        group.add(f"{word}:{k}", mask, 7 ^ mask)
    return group


class Recurrence(unittest.TestCase):
    def setUp(self):
        self.words = ["AACCCG", "GGTTTA", "TTCCAA", "CCAGGA"]

    def test_true_low_fraction_and_repeated_reads_have_only_one_vote(self):
        groups=[family(w,[1]*2 + [0]*18) for w in self.words]
        raw, chosen, dominant, _, panel, patterns, joint, veto, neg=assess(groups,7,DEFAULTS)
        self.assertEqual((raw[0],chosen[0],dominant[0],panel,joint,veto,neg), (4,4,0,1,1,1,6))
        self.assertEqual(len(patterns[1]),4)
        _, _, _, _, panel, _, joint, _, _=assess([family(self.words[0],[1]*1000)],7,DEFAULTS)
        self.assertEqual((panel,joint),(0,0))
        groups=[family(w,[1]*2+[0]*19) for w in self.words]
        self.assertFalse(assess(groups,7,DEFAULTS)[0])

    def test_hamming_and_shifted_neighbors_do_not_supply_extra_witnesses(self):
        groups=[family(w,[1]*n) for w,n in [("AACCCG",10),("AACCCA",5),("ACCCGT",6)]]
        separate(groups)
        self.assertEqual([g.neighbor_of for g in groups],["","AACCCG","AACCCG"])
        raw, selected, _, _, _, _, joint, veto, _=assess(groups,7,DEFAULTS)
        self.assertEqual((raw[0],selected[0],joint,veto),(3,1,0,0))

    def test_greedy_selection_is_order_independent_and_does_not_chain(self):
        for seq in (["AACCCG","AACCCA","AATCCA"],["AATCCA","AACCCA","AACCCG"]):
            groups=[family(w,[1]*({"AACCCG":8, "AACCCA":5, "AATCCA":4}[w])) for w in seq]
            separate(groups)
            self.assertEqual({g.umi for g in groups if not g.neighbor_of},{"AACCCG","AATCCA"})

    def test_opposing_read_patterns_and_pairwise_support_cannot_be_stitched(self):
        for profiles,expected in [([1,1,2,2],3), ([3,3,5,5,6,6],7)]:
            groups=[family(w,profiles) for w in self.words]
            _, _, _, _, panel, patterns, joint, veto, negative=assess(groups,7,DEFAULTS)
            self.assertEqual((panel,joint,veto,negative),(expected,0,expected,7^expected))
            self.assertEqual(set(patterns),set(profiles))
            self.assertNotIn(expected, patterns)

    def test_full_panel_joint_threshold_and_contrary_read_accounting(self):
        groups=[family(w,[1,1,2,2,3,3]) for w in self.words]
        _, _, _, _, panel, patterns, joint, veto, negative=assess(groups,7,DEFAULTS)
        self.assertEqual((panel,joint,veto,negative),(3,3,3,4))
        self.assertEqual(len(patterns[3]),4)
        self.assertTrue(all(n==2 and depth==6 for _,_,n,depth in patterns[3]))

    def test_q30_indel_grade_and_tag_filters(self):
        records=[]
        def add(q=30, grade="1", tag="11", events="[]", alt="[1]"):
            qstr=b64encode(zlib.compress(bytes([q+1,41,41]))).decode()
            records.append([str(len(records)),"k","u","[[0,3]]",events,grade,"[]",alt,"[]",qstr,tag])
        add();add();add(29);add(tag="10");add(grade="2");add(tag="")
        add(events='[[2,"C","CG","INS"]]')
        g,=decode_families("k",records,7,3)
        self.assertEqual((g.depth,g.patterns[1],g.refs.at(2)), (4,2,3))
        g,=decode_families("k",records,6,3)
        self.assertFalse(g.patterns)
        with self.assertRaises(ValueError):
            decode_families("bad",records,7,3)

    @staticmethod
    def read(key, alt="[]", masked="[]", grade="1", tag="11", q=(31, 31, 31), events="[]"):
        encoded = b64encode(zlib.compress(bytes(q))).decode()
        return [key, "mouse_A", "u", "[[0,3]]", events, grade, "[]", alt, masked, encoded, tag]

    def test_joint_ref_requires_all_bases_on_the_same_read(self):
        records = [self.read("a", "[1,2]"), self.read("b", "[1,2,3]"),
                   self.read("c", "[1]"), self.read("d", "[2]"),
                   self.read("e", masked="[[0,1]]"), self.read("f", masked="[[1,2]]")]
        self.assertEqual(joint_counts(records, 3, 3), (6, 2, 0, 2, 2, "a", ""))
        records += [self.read("g", "[3]"), self.read("h", tag="0")]
        self.assertEqual(joint_counts(records, 3, 3), (8, 2, 2, 2, 2, "a", "g"))

    def test_joint_threshold_denominator_keeps_unmeasured_and_excludes_untrusted_sources(self):
        records = [self.read("first", "[1,2]"), self.read("bad", grade="2"),
                   self.read("short", tag="5"), self.read("unavailable", tag=""),
                   self.read("low", q=(31, 30, 31)), self.read("blocked", masked="[[0,1]]"),
                   self.read("indel", events='[[3,"G","GC","INS"]]'), self.read("ok")]
        self.assertEqual(joint_counts(records, 3, 3), (5, 1, 1, 0, 3, "first", "ok"))
        with self.assertRaisesRegex(ValueError, "quality"):
            joint_counts(records, 3, 4)

    def test_zero_requires_reference_evidence_and_no_repeated_alt(self):
        groups=[family(w,[0]*5) for w in self.words]
        self.assertEqual(assess(groups,5,DEFAULTS)[-1],5)
        groups[0]=family(self.words[0],[1]*2+[0]*3)
        self.assertEqual(assess(groups,5,DEFAULTS)[-1],4)
        self.assertEqual(assess(groups[:2],5,DEFAULTS)[-1],0)


if __name__=="__main__":
    unittest.main()
