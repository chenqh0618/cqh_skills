"""Exact sample tags and anchored, whole-suffix rescue. No aligner required."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import read_fasta, reverse_complement
from sample_assignment import DEFAULTS, SampleMatcher, resolve_assignment


TAGS = dict(A="CGACTAACCTG", B="ACCTGAAGCTG", C="CCTATGCCAAC")
PRIMERS = {"HMF9": "CATCGGCGATCGTGCCAAGGC", "HMF10": "ATCGCCGCCCAGACTGTTGC"}


def configuration(target="HMF9", **changes):
    cfg = {"sample_assignment": {**DEFAULTS, **changes}, "inputs": [{"sample": None}],
           "reference": {"target": target}, "filters": {"sample_search_bases": 100}}
    sequence = read_fasta(ROOT / "assets/references" / f"{target.lower()}.fa")[target]
    return cfg, sequence


def matcher(tags=TAGS, target="HMF9", **changes):
    cfg, ref = configuration(target, **changes)
    resolve_assignment(cfg, ref, tags)
    return SampleMatcher(cfg, tags)


class AssignmentTest(unittest.TestCase):
    def setUp(self):
        self.p = PRIMERS["HMF9"]
        self.m = matcher()

    def test_full_hit_priority_and_head_boundaries(self):
        a, b = TAGS["A"], TAGS["B"]
        self.assertEqual(self.m.assign("N"*89 + a).tag_start, 89)
        self.assertIsNone(self.m.assign("N"*90 + a).sample)
        self.assertEqual(self.m.assign(b + a).sample, "B")
        call = self.m.assign(a[-4:] + self.p + b)
        self.assertEqual((call.sample, call.method, call.tag, call.tag_start), ("B", "exact", b, 4+len(self.p)))
        self.assertEqual(self.m.assign(a + self.p*2).method, "exact")

    def test_reverse_or_tied_full_hit_blocks_rescue(self):
        a, b = TAGS["A"], TAGS["B"]
        rev = reverse_complement(b)
        for seq in (rev+a, a[-4:]+self.p+rev):
            call = self.m.assign(seq)
            self.assertEqual((call.sample, call.reason), (None, "reverse_sample_tag"))
        self.assertEqual(self.m.assign(a+rev).sample, "A")
        tied = matcher({**TAGS,"D":rev})
        self.assertEqual(tied.assign(a[-4:]+self.p+b).reason, "ambiguous_sample")

    def test_every_supported_length_for_both_targets(self):
        for target, p in PRIMERS.items():
            m = matcher(target=target)
            self.assertEqual(m.primer, p)
            for length in range(4,11):
                for s, tag in TAGS.items():
                    with self.subTest(target=target, length=length, sample=s):
                        word = tag[-length:]
                        c = m.assign(word+p+"N"*150)
                        self.assertEqual((c.sample,c.method,c.tag,c.tag_start,c.primer_start),
                                         (s,"primer_suffix",word,0,length))

    def test_all_observed_bases_are_required(self):
        for word in ("TCCTG", "NCCTG", "TTGCTG", "CGGCTAACCT"):
            c = self.m.assign(word+self.p)
            self.assertEqual((c.sample,c.reason), (None,"sample_suffix_mismatch"))
        for word in ("", "G", "CTG"):
            self.assertEqual(self.m.assign(word+self.p).reason, "sample_suffix_too_short")
        for word in ("AGACTAACCTG", "TTTTTTTTGCTG"):
            self.assertEqual(self.m.assign(word+self.p).reason, "sample_tag_not_truncated")
        strict = matcher(min_suffix_length=7)
        self.assertIsNone(strict.assign(TAGS['A'][-6:]+self.p).sample)
        self.assertEqual(strict.assign(TAGS['A'][-7:]+self.p).sample, 'A')

    def test_ambiguous_suffix_is_not_assigned(self):
        for tags in ({"A":TAGS['A'],"D":"TTTTTTTCCTG"}, {"D":"TTTTTTTCCTG","A":TAGS['A']}):
            m = matcher(tags=tags)
            self.assertEqual(m.assign("CCTG"+self.p).reason,"ambiguous_sample")
            self.assertEqual(m.assign("ACCTG"+self.p).sample,"A")

    def test_primer_must_be_complete_forward_and_unique_across_read(self):
        for seq in ("CCTG"+self.p[:-1], "CCTG"+reverse_complement(self.p), "N"*90+self.p):
            self.assertEqual(self.m.assign(seq).reason,"no_front_primer")
        self.assertEqual(self.m.assign("CCTG"+self.p+"N"*500+self.p).reason,"multiple_sample_primers")
        cfg, ref = configuration()
        cfg['filters']['sample_search_bases'] = 25
        resolve_assignment(cfg,ref,TAGS)
        m = SampleMatcher(cfg,TAGS)
        self.assertEqual(m.assign("CCTG"+self.p).sample,"A")
        self.assertIsNone(m.assign("ACCTG"+self.p).sample)

    def test_declared_sample_has_precedence_even_in_mixed_library(self):
        call = self.m.assign(TAGS['B']+self.p,declared="A")
        self.assertEqual((call.sample,call.method,call.tag), ("A","provided",""))
        cfg, ref = configuration()
        cfg["inputs"][0]["sample"]="B"
        resolve_assignment(cfg,ref,{})
        declared = SampleMatcher(cfg, {})
        self.assertEqual(declared.assign("", "B").sample, "B")
        self.assertEqual(cfg["sample_assignment"]["primer"], self.p)

    def test_unrecognized_reference_requires_primer(self):
        cfg, ref = configuration()
        with self.assertRaisesRegex(ValueError, "primer"):
            resolve_assignment(cfg, ref[1:], TAGS)

    def test_pooled_inputs_require_complete_dna_tags_and_adequate_window(self):
        for tags in ({}, {"A": "ACGT"}, {"A": "N" * 11}):
            with self.assertRaisesRegex(ValueError, "11 bp"):
                matcher(tags=tags)
        cfg, ref = configuration()
        cfg["filters"]["sample_search_bases"] = 24
        with self.assertRaisesRegex(ValueError, "sample_search_bases"):
            resolve_assignment(cfg, ref, TAGS)

    def test_external_primer_and_resolved_settings(self):
        cfg,ref=configuration(primer=self.p.lower())
        cfg["reference"]["target"]="custom"
        resolve_assignment(cfg,ref,TAGS)
        settings=cfg["sample_assignment"].copy()
        self.assertEqual(settings,dict(primer=self.p,min_suffix_length=4,tag_length=11))
        resolve_assignment(cfg,ref,TAGS)
        self.assertEqual(cfg["sample_assignment"],settings)
        self.assertEqual(SampleMatcher(cfg,TAGS).assign("CCTG"+self.p).sample,"A")

    def test_invalid_primer_and_suffix_limits(self):
        for options in (dict(primer="ATNG"), dict(primer=""), dict(min_suffix_length=3),
                        dict(min_suffix_length=True), dict(min_suffix_length=11)):
            with self.subTest(options=options), self.assertRaises(ValueError):
                matcher(**options)


if __name__ == "__main__":
    unittest.main()
