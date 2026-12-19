"""Phase, quality, one-molecule accounting and RNA-sensitive DNA ranking."""
import json
import math
from pathlib import Path
import random
import sys
import unittest
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from haplotype import (DEFAULTS, Depth, QualitySum, Read, Reference, bits, call_cell,
                       call_umi, ranges, span, validate)


class Haplotypes(unittest.TestCase):
    def setUp(self):
        # 0,1,2 are C/G/C, followed by distal native A sites.
        seq = "CGC" + "T" * 60 + "A" * 20
        self.ref = Reference(seq, seq, [1, len(seq)])
        self.p = dict(DEFAULTS)

    def read(self, state, name="r", grade=1, q=40, high=False, ref=None):
        ref = ref or self.ref
        events = []
        mask = ref.region
        for i, char in enumerate(state):
            if char == "?":
                mask &= ~(1 << i)
            if char == "1":
                source = ref.seq[i]
                events.append((i + 1, source, {"G": "A", "C": "T"}[source], "SNV"))
        if high:
            events.extend([(64, "A", "G", "SNV"), (65, "A", "G", "SNV")])
        quality = zlib.compress(bytes(q + 1 if mask & (1 << i) else 0 for i in range(len(ref.seq))))
        return Read.decode(ref, name, grade, json.dumps(list(ranges(mask))),
                           json.dumps(events), events, quality)

    def umi(self, states, key="u"):
        return call_umi(key, [self.read(s, str(i)) for i, s in enumerate(states)], self.ref, self.p)

    def cell(self, groups):
        inputs = {f"u{i}": group for i, group in enumerate(groups)}
        umis = [call_umi(k, v, self.ref, self.p) for k, v in inputs.items()]
        cell, sites = call_cell("C", umis, inputs.__getitem__, self.ref, self.p)
        self.assertEqual(cell.complete, sum(u.cell_pattern is not None for u in umis))
        self.assertLessEqual(cell.complete, len(umis))
        return cell, sites

    def test_depth_and_range_masks_against_scalar_counts(self):
        depth = Depth()
        rng = random.Random(187)
        masks = [rng.getrandbits(1123) for _ in range(70)] + [0, 0]
        for mask in masks:
            depth.add(mask)
            self.assertEqual(sum(span(a, b) for a, b in ranges(mask)), mask)
        for i in range(1123):
            self.assertEqual(depth.at(i), sum(bool(x & (1 << i)) for x in masks))
        for n in (1, 2, 3, 8, 32, 41, 72, 73):
            self.assertEqual(list(bits(depth.at_least(n))), [i for i in range(1123) if depth.at(i) >= n])

    def test_quality_lanes_match_scalar_with_missing_and_masked_bases(self):
        rng = random.Random(217)
        seq = "CG" * 45
        ref = Reference(seq, seq, [1, 90])
        weights = QualitySum(ref.region)
        expected = [[0, 0] for _ in seq]
        for j in range(600):
            q = rng.randint(20, 65)
            r = self.read("".join(rng.choices("01?", k=90)), grade=1+j%2, q=q, ref=ref)
            r.direct &= ~1
            r.alt &= ~1
            weights.add(r, 90)
            for i in bits(r.direct):
                w = min(40, q) * (0.75 if j % 2 else 1)
                expected[i][1] += w
                if r.alt & (1 << i):
                    expected[i][0] += w
        for i in range(90):
            self.assertEqual(weights.get(i, 0.75), tuple(expected[i]))

    def test_umi_phase_e48_and_no_synthetic_double(self):
        u = self.umi(["10"] * 13 + ["01"] * 10 + ["1?"])
        self.assertEqual((u.status, u.complete, u.runner), ("ambiguous", 23, 10))
        self.assertEqual([(c.pattern, c.n) for c in u.clusters], [(1, 13), (2, 10)])
        self.assertTrue(u.conflict)
        self.assertFalse(u.eligible)
        self.assertEqual(u.direct & 3, 0)

    def test_umi_dominance_preserves_secondary_warning(self):
        u = self.umi(["10"] * 8 + ["01"] * 2)
        self.assertTrue(u.conflict)
        self.assertEqual((u.status, u.alt, u.best.n), ("dominant", 1, 8))
        self.assertFalse(self.umi(["10"] * 7 + ["01"] * 3).eligible)
        self.assertFalse(self.umi(["10"] * 2 + ["01"] * 2).eligible)

    def test_quality_and_rescue_change_weak_site_but_not_cluster_size(self):
        reads = [self.read("10", q=40), self.read("00", grade=2, q=20), self.read("?0")]
        u = call_umi("u", reads, self.ref, self.p)
        self.assertEqual((u.alt, u.best.n, u.best.weights[0]), (1, 3, (40, 55)))
        v = call_umi("u", reads, self.ref, {**self.p, "rescued_weight": 1})
        self.assertEqual((v.direct & 1, v.alt, v.best.n), (0, 0, 3))
        w = call_umi("u", [self.read("00", q=40), self.read("10", grade=2, q=20),
                           self.read("?0")], self.ref, self.p)
        self.assertEqual((w.direct & 1, w.alt), (1, 0))

    def test_two_weak_quality_winners_need_one_observed_read(self):
        r = [self.read("1?", q=40), self.read("?1", q=40), self.read("00", q=20, grade=2)]
        u = call_umi("u", r, self.ref, self.p)
        self.assertFalse(u.eligible)
        self.assertNotEqual(u.alt, 3)

    def test_singleton_and_shallow_conflict(self):
        self.assertEqual(self.umi(["11"]).status, "singleton")
        self.assertTrue(self.umi(["11", "11"]).eligible)
        self.assertFalse(self.umi(["11", "10"]).eligible)
        self.assertEqual(self.umi(["11", "10"]).alt, 1)
        self.assertEqual(self.umi(["00"] * 20 + ["10"]).alt, 0)

    def test_no_stitching_pairwise_or_disjoint(self):
        for states in (["110", "101", "011"] * 4, ["11?", "?11"] * 5):
            u = self.umi(states)
            self.assertFalse(u.eligible)
            self.assertNotEqual(u.alt, 7)
            cell, _ = self.cell([[self.read(s)] for s in states])
            self.assertNotEqual(cell.status, "pass")
            self.assertNotIn(7, [c.pattern for c in cell.clusters])

    def test_full_cell_panel_requires_common_read_within_umi(self):
        # Individual UMI has REF calls at both sites but no spanning read.
        c, _ = self.cell([[self.read("0?"), self.read("?0")]] + [[self.read("11")]] * 3)
        self.assertEqual(c.complete, 3)
        self.assertEqual(c.status, "partial")

    def test_each_umi_contributes_at_most_one(self):
        c, _ = self.cell([[self.read("11")] * 500] + [[self.read("00")]] * 5)
        self.assertEqual(c.complete, 6)
        self.assertEqual(c.alt, 0)
        self.assertEqual(c.direct & 3, 0)
        c, _ = self.cell([[self.read("11")] * 500])
        self.assertEqual(c.status, "low_umi_depth")
        c, _ = self.cell([[self.read("11")]] * 3)
        self.assertEqual((c.status, c.alt), ("pass", 3))
        c, _ = self.cell([[self.read("11")] * 4 + [self.read("00")] * 4] + [[self.read("11")]] * 3)
        self.assertEqual(c.complete, 3)
        self.assertNotEqual(c.status, "pass")

    def test_multiple_copies_and_rna_likelihood_are_distinct(self):
        groups = [[self.read("01")]] * 3 + [[self.read("00", high=True)]] * 7
        c, sites = self.cell(groups)
        self.assertEqual((c.status, c.best.pattern, c.best.n), ("multiple_haplotypes", 2, 3))
        self.assertTrue(c.conflict)
        self.assertEqual((sites[1].high_ref, sites[1].n_alt, sites[1].n_ref), (7, 3, 7))
        self.assertEqual(c.direct & 2, 0)
        self.assertAlmostEqual(c.gap, 3 * math.log(.941/.01) + 7 * math.log(.5/.99))
        low, _ = self.cell([[self.read("01")]] * 3 + [[self.read("00")]] * 7)
        self.assertEqual(low.best.pattern, 0)
        self.assertTrue(low.conflict)

    def test_rna_exception_only_for_high_background_and_direct_support(self):
        a = [[self.read("01")]] * 3
        high, _ = self.cell(a + [[self.read("00", high=True)]])
        self.assertEqual((high.status, high.alt, high.best.n), ("pass", 2, 3))
        low, _ = self.cell(a + [[self.read("00")]])
        self.assertEqual(low.status, "ambiguous")
        both, _ = self.cell([[self.read("11")]] * 3 + [[self.read("00", high=True)]])
        self.assertEqual(both.status, "ambiguous")
        g, _ = self.cell([[self.read("00", high=True)]] * 8)
        self.assertEqual((g.alt, g.rna), (0, 0))

    def test_increasing_read_depth_cannot_strengthen_dna_score(self):
        groups = [[self.read("01")]] * 4 + [[self.read("00", high=True)]]
        c, _ = self.cell(groups)
        d, _ = self.cell([g * 100 for g in groups])
        self.assertAlmostEqual(c.gap, d.gap)
        self.assertEqual(c.status, d.status)

    def test_missing_background_does_not_trigger_correction(self):
        mixed = [self.read("00", high=True)] * 3 + [self.read("00")]
        c, sites = self.cell([[self.read("01")]] * 3 + [mixed])
        self.assertEqual(sites[1].unknown, 1)
        self.assertEqual(c.status, "ambiguous")

    def test_non_lineage_and_indels_are_not_votes(self):
        ref = Reference("AGCCTA", "AGCCTA", [1, 6])
        events = [(1, "A", "G", "SNV"), (2, "G", "C", "SNV"),
                  (3, "C", "CT", "INS"), (3, "CC", "C", "DEL")]
        r = Read.decode(ref, "r", 1, "[[0,5]]", json.dumps(events), events,
                        zlib.compress(bytes([41, 41, 41, 0, 41, 0])))
        self.assertEqual(ref.render(r.covered, r.alt), "AGCCTN")
        self.assertEqual(ref.render(r.direct, r.alt), "NNCNTN")
        self.assertEqual(r.ag, 1)

    def test_disabled_rna_model_does_not_relax_runner_threshold(self):
        self.p.update(rna_rate=0, rna_high_rate=0)
        c, _ = self.cell([[self.read("01")]] * 3 + [[self.read("00", high=True)]])
        self.assertEqual(c.status, "ambiguous")
        self.assertFalse(c.rna_resolved)

    def test_reordered_missing_mixed_families_have_the_same_real_witnesses(self):
        rng = random.Random(722)
        for _ in range(120):
            originals = {}
            for i in range(rng.randint(3, 12)):
                key = f"U{i}"
                dna = rng.choice(("000", "110", "011", "101"))
                originals[key] = [
                    self.read("".join(rng.choices([x, "?", str(1-int(x))], [88, 8, 4])[0] for x in dna),
                              f"{key}/{j}", rng.choice((1, 2)), rng.randint(20, 48))
                    for j in range(rng.randint(1, 9))]
            outcomes = []
            for groups in (originals, {k: list(reversed(g)) for k, g in reversed(originals.items())}):
                umis = [call_umi(k, g, self.ref, self.p) for k, g in groups.items()]
                c, _ = call_cell("test", umis, groups.__getitem__, self.ref, self.p)
                outcomes.append((c.direct, c.alt, c.status, c.complete,
                                 [(x.pattern, x.n, x.score) for x in c.clusters]))
                for u in umis:
                    if u.cell_pattern is not None:
                        witness, = [r for r in groups[u.key] if r.key == u.read_witness]
                        self.assertEqual(witness.direct & c.markers, c.markers)
                        self.assertEqual(witness.alt & c.markers, u.cell_pattern)
                if c.status == "pass":
                    self.assertGreaterEqual(sum(u.cell_pattern == c.alt for u in umis),
                                            self.p["min_cell_umis"])
                    self.assertFalse(c.conflict)
            self.assertEqual(outcomes[0], outcomes[1])

    def test_parameter_bounds(self):
        validate(self.p)
        for k, v in (("min_covered_frac", True), ("min_complete_frac", 0),
                     ("min_cell_umis", 1), ("secondary_reads", 1.5), ("dominant_ratio", 1),
                     ("molecule_error", 0), ("rna_high_rate", .01),
                     ("min_base_frac", .5), ("rna_rate", 1), ("rescued_weight", float("nan"))):
            with self.subTest(k=k, v=v), self.assertRaisesRegex(ValueError, k):
                validate({**self.p, k: v})


if __name__ == "__main__":
    unittest.main()
