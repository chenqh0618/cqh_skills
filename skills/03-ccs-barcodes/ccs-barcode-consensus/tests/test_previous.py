"""Boundary cases for the independent candidate votes and their fixed-grid projection."""
from pathlib import Path
import random
import sys
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from ballots import Depth, Observation, Reference, masks, raw_umi
from consensus import DEFAULTS, SITE_COLUMNS
from evidence import Projector
from previous import PREVIOUS_DEFAULTS, PreviousCall, conflicts, vote


def call(reference, families, **params):
    ref = Reference(reference, (1 << len(reference))-1)
    units = [raw_umi(str(i), [Observation(str(j), 1, masks(b.encode())) for j, b in enumerate(group)], ref)
             for i, group in enumerate(families)]
    return PreviousCall(units, ref, DEFAULTS, {**PREVIOUS_DEFAULTS, **params})


class EventTests(unittest.TestCase):
    def test_exact_fractions_and_anchor_denominators(self):
        ref = Reference("CG", 3)
        d = Depth()
        for i in range(73):
            d.add(3 if i < 10 else 1)
        events = {(1, "C", "T", "SNV"): 3, (2, "G", "T", "SNV"): 7, (2, "G", "GA", "INS"): 6}
        by_event = {x.event: x for x in vote(ref, PREVIOUS_DEFAULTS, d, events)}
        self.assertEqual([by_event[e].ratio for e in events], [0.3, 0.7, 0.6])
        self.assertEqual([by_event[e].accepted for e in events], [True, True, False])
        self.assertEqual([by_event[e].weight for e in events], [10, 1, 1])
        d.add(1)
        self.assertFalse(vote(ref, PREVIOUS_DEFAULTS, d, events)[0].accepted)

    def test_group_size_is_not_same_base_support(self):
        c = call("C", [["T", "C", "N", "N"]])
        self.assertEqual((c.sequence, c.status, c.grade), ("T", "pass", "C"))
        self.assertEqual(c.decisions[0].strong, 1)
        row = dict(zip(SITE_COLUMNS, next(c.evidence()), strict=True))
        self.assertEqual((row["support_reads"], row["max_unit_support_reads"], row["tier"]), (1, 1, "S1"))
        self.assertEqual(call("C", [["T", "C", "N"]]).sequence, "C")
        self.assertEqual(call("C", [["T", "C", "N"]], strong_umi_min_reads=3).sequence, "T")

    def test_weak_umis_and_reference_fallback(self):
        for n in (1, 2, 3):
            c = call("G", [["A"]] * n)
            self.assertEqual(c.sequence, "G" if n < 3 else "A")
            self.assertEqual(c.decisions[0].passes_confidence, n >= 3)
            self.assertEqual(c.counts["REF"], int(n < 3))
            self.assertEqual(c.independent.at(0), n if n == 3 else 0)
        self.assertEqual(call("C", [["T"], ["T"]], weak_min_umis=2).sequence, "T")

    def test_cell_weights_only_covering_umis(self):
        c = call("CG", [["TA"] * 4] + [["CN"]] * 23 + [["NN"]] * 12)
        self.assertEqual(c.sequence, "TA")
        self.assertEqual([d.cover for d in c.decisions], [24, 1])
        self.assertEqual(call("C", [["T"] * 4] + [["C"]] * 24).sequence, "C")
        self.assertEqual(call("G", [["A", "G", "G", "G"]], lineage_weight=1).sequence, "G")
        self.assertEqual(call("C", [["A", "A", "C", "N"]]).sequence, "C")

    def test_umi_conflict_is_propagated_before_cell_filtering(self):
        family = ["T", "A", "A", "A"]
        bad = call("C", [family])
        self.assertEqual((bad.status, bad.sequence, bad.grade), ("ambiguous", "N", "Fail"))
        self.assertEqual(bad.stats()["n_conflicting_variants"], 2)
        c = call("C", [family, ["C"]])
        self.assertEqual((c.status, c.sequence), ("pass", "T"))
        self.assertEqual((c.support_units.at(0), c.independent.at(0), c.conflicts.at(0)), (1, 0, 1))
        self.assertEqual(c.decisions[0].support, 1)
        self.assertEqual(len(c.decisions), 2)

    def test_coverage_status_order(self):
        self.assertEqual(call("CC", [["CN"]]).status, "pass")
        self.assertEqual(call("CCC", [["CNN"]]).status, "low_coverage")
        self.assertEqual(call("CCC", [["CNN"]], min_covered_frac=0.3).status, "pass")
        self.assertEqual(call("CCC", [["NNN"]]).status, "no_coverage")
        self.assertEqual(call("CCC", [["TNN", "ANN", "ANN", "ANN"]]).status, "ambiguous")

    def test_indel_anchors_quality_and_bed(self):
        def project(s, cigar, quality, region=31):
            ref = Reference("CGACT", region)
            pr = Projector(ref.seq, ref, 20)
            read = pysam.AlignedSegment()
            read.query_name, read.query_sequence, read.query_qualities = "r", s, quality
            read.reference_start, read.cigarstring = 0, cigar
            events = set()
            obs = pr.project(read, events)[0]
            return pr.observation("r", 1, pr.pack(obs, events))
        self.assertEqual(project("CATGACT", "1M2I4M", [20, 19, 21, 20, 20, 20, 20]).indels,
                         ((1, "C", "CAT", "INS"),))
        self.assertFalse(project("CATGACT", "1M2I4M", [20,19,20,20,20,20,20]).indels)
        self.assertFalse(project("CANGACT", "1M2I4M", [30]*7).indels)
        self.assertFalse(project("CGACT", "1I4M", [30]*5).indels)
        self.assertFalse(project("CCT", "1M2D2M", [19,30,30]).indels)
        self.assertFalse(project("CCT", "1M2D2M", [30]*3, 27).indels)
        self.assertFalse(project("CCT", "1M2D2M", [30]*3, 30).indels)
        obs = project("CCT", "1M2D2M", [30]*3)
        self.assertEqual(obs.indels, ((1, "CGA", "C", "DEL"),))
        ref = Reference("CGACT", 31)
        u = raw_umi("u", [obs]*4, ref)
        c = PreviousCall([u], ref, DEFAULTS, PREVIOUS_DEFAULTS)
        self.assertEqual((c.covered, c.valid, u.reads.coverage.seen), (31, 25, 25))
        self.assertEqual((c.sequence, c.projection.aligned(c.sequence), c.projection.molecule(c.sequence)),
                         ("CNNCT", "C--CT", "CCT"))
        self.assertEqual(ref.code(c.sequence), "0N0")
        # Even a rejected deletion contributes coverage for the event vote.
        c = PreviousCall([raw_umi("u", [obs], ref)], ref, DEFAULTS, PREVIOUS_DEFAULTS)
        self.assertEqual((c.covered, c.sequence, c.counts["REF"]), (31, "CGACT", 2))

    def test_conflicts_against_affected_position_sets(self):
        rng = random.Random(4242)
        choices = [(i, old, new, typ) for i in range(1, 9)
                   for old, new, typ in (("C","T","SNV"), ("C","A","SNV"), ("C","CA","INS"),
                                         ("C","CAT","INS"), ("CC","C","DEL"), ("CCCC","C","DEL"))]
        def deleted(v):
            return set(range(v[0]+1, v[0]+len(v[1]))) if v[3]=="DEL" else set()
        for _ in range(300):
            events = sorted(rng.sample(choices, rng.randint(1, 8)))
            expected = set()
            for j, a in enumerate(events):
                for b in events[j+1:]:
                    if ((a[0],a[3]) == (b[0],b[3]) or deleted(a) & deleted(b)
                            or a[0] in deleted(b) or b[0] in deleted(a)):
                        expected.update((a,b))
            self.assertEqual(conflicts(events), expected)


if __name__ == "__main__":
    unittest.main()
