"""Independent small exhaustive and scalar checks, no project data required."""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from ballots import DNA, Depth, Observation, Reference, masks, raw_umi
from clusters import Search, split_family, partition_cell, pattern_stats
from consensus import Call, DEFAULTS, SITE_COLUMNS


def build(ref, groups):
    items = []
    for name, reads in groups:
        obs = [Observation(str(i), 1 + i % 2, masks(seq.encode())) for i, seq in enumerate(reads)]
        items.append(raw_umi(name, obs, ref))
    return Call(items, ref, DEFAULTS)


def scalar(groups, i):
    """Plain Python without bitsets. Each list is an already selected first level unit."""
    per_umi, calls = defaultdict(list), []
    depth = 0
    for u, reads in groups:
        valid = [r[i] for r in reads if r[i] in DNA]
        depth += len(valid)
        for b, n in Counter(valid).items():
            if n * 2 > len(valid):
                per_umi[u].append(b)
                calls.append((b, n, sum(r[i] == b for r in reads[::2])))
    weights = [sum(Fraction(row.count(b), len(row)) for row in per_umi.values()) for b in DNA]
    win = next((b for b, v in zip(DNA, weights) if v * 2 > len(per_umi)), "N")
    counts = [sum(x[0] == b for x in calls) for b in DNA]
    supporting = [(n, e) for b, n, e in calls if b == win]
    top = max((n for n, e in supporting), default=0)
    distinct = sum(win in p for p in per_umi.values())
    independent = sum(set(row) == {win} for row in per_umi.values())
    passed = len(supporting) >= 2 or top >= 3
    level = ("N" if not passed else "S3" if independent >= 3 else "S2" if independent == 2 else
             "S1R" if top >= 3 else "S1C")
    reason = ("pass" if passed else "unobserved" if not depth else "no_unit_vote" if not calls else
              "no_majority" if win == "N" else "low_support")
    return (win if passed else "N", level, reason, win, depth, len(per_umi),
            sum(len(set(row)) > 1 for row in per_umi.values()), *counts, *weights,
            len(supporting), distinct, independent, sum(n for n, e in supporting),
            sum(e for n, e in supporting), top)


class VotingTests(unittest.TestCase):
    def test_thresholds(self):
        ref = Reference("C", 1)
        for inputs, seq, tier in [
            ([("u", ["A"])], "N", "N"), ([("u", ["A", "A", "N", "G"])], "N", "N"),
            ([("u", ["A", "A", "A", "G", "N"])], "A", "S1R"),
            ([("u", ["A"]), ("v", ["A"])], "A", "S2"),
            ([("u", ["A"]), ("u", ["A"])], "A", "S1C"),
            ([("u", ["A"]), ("u", ["A"]), ("v", ["T"])], "N", "N"),
            ([("u", ["A"]), ("u", ["N"]), ("v", ["A"])], "A", "S2"),
            ([("u", ["A"] * 3), ("v", ["T"])], "N", "N"),
            ([("u", ["A"]), ("v", ["A"]), ("w", ["G"]), ("x", ["C"])], "N", "N"),
        ]:
            call = build(ref, inputs)
            self.assertEqual(call.sequence, seq)
            self.assertEqual(next(call.evidence())[3], tier)

    def test_exact_mixed_weights(self):
        ref = Reference("G", 1)
        groups = [("u", ["A"]), ("u", ["A"]), ("u", ["G"]), ("v", ["G"]), ("w", ["A"]), ("w", ["N"])]
        result = dict(zip(SITE_COLUMNS, next(build(ref, groups).evidence()), strict=True))
        self.assertEqual((result["base"], result["weight_A"], result["weight_G"]), ("A", Fraction(5, 3), Fraction(4, 3)))
        self.assertEqual((result["supporting_umis"], result["independent_umis"]), (2, 1))

    def test_majority_exact_and_coverage(self):
        ref = Reference("CGTCA", 31)
        for n, grade in [(1, "C"), (2, "B"), (3, "A")]:
            groups = [(str(j), ["TACTN"] * 3) for j in range(n)]
            vote = build(ref, groups)
            self.assertEqual(vote.grade, grade)
            self.assertEqual(ref.code(vote.sequence), "111")
        self.assertEqual(build(ref, [("u", ["TNNNN"] * 3)]).grade, "D")
        self.assertEqual(build(ref, [("u", ["TNNNN", "GNNNN"])]).grade, "Fail")
        self.assertEqual(ref.code("ATNCG"), "NN0")

    def test_scalar(self):
        rng = random.Random(48146)
        for _ in range(240):
            length = rng.randint(1, 12)
            ref = Reference("".join(rng.choices(DNA, k=length)), (1 << length) - 1)
            groups = [(str(j), ["".join(rng.choices("ACGTNN", k=length))
                               for _ in range(rng.randint(1, 7))])
                      for j in range(rng.randint(1, 8)) for _ in range(rng.randint(1, 4))]
            call = build(ref, groups)
            rows = list(call.evidence())
            self.assertEqual(len(rows), length)
            for i, row in enumerate(rows):
                self.assertEqual(row[2:], scalar(groups, i))

    def test_large_counts(self):
        d = Depth()
        for i in range((2_397_184).bit_length()):
            if 2397184 >> i & 1:
                d.add(5, i)
        d.add(2)
        self.assertEqual(list(d.values(4)), [2397184, 1, 2397184, 0])
        self.assertEqual(d.at_least(2397184), 5)
        self.assertEqual(d.at_least(2397185), 0)

    def test_separate_marker_and_base(self):
        ref = Reference("CC", 3)
        reads = [Observation(str(i), 1, masks(b"AC")) for i in range(3)]
        reads += [Observation("4", 1, masks(b"TT"))]
        raw = raw_umi("u", reads, ref)
        units, markers, _ = split_family(raw, lambda: iter(reads), ref, 0.1)
        self.assertEqual(markers, 3)
        self.assertEqual(pattern_stats([units[0]], markers, ref)[0], "CC")
        self.assertEqual(Call([units[0]], ref, DEFAULTS).sequence, "AC")
        self.assertEqual(ref.code("AC"), "N0")

    def test_split_boundary_and_tie(self):
        ref = Reference("C", 1)
        for n, n_units in [(10, 2), (11, 1)]:
            reads = [Observation(str(i), 1, masks(b"T" if i == 0 else b"C")) for i in range(n)]
            raw = raw_umi("u", reads, ref)
            units, markers, _ = split_family(raw, lambda: iter(reads), ref, 0.1)
            self.assertEqual(len(units), n_units)
        units = [raw_umi(str(j), [Observation(str(j), 1, masks(base))], ref)
                 for j, base in enumerate((b"C", b"T", b"N"))]
        result = partition_cell(units, 0.1)
        self.assertEqual(len(result.candidates), 2)
        self.assertFalse(result.unique)
        self.assertFalse(result.chosen)
        self.assertEqual(result.rounds[0].score, 2)

    def test_exhaustive(self):
        rng = random.Random(79256)
        for _ in range(400):
            m = rng.randint(0, 7)
            inputs = []
            for j in range(rng.randint(1, 14)):
                known = rng.getrandbits(m)
                inputs.append((known, rng.getrandbits(m) & known))
            candidates = set(range(len(inputs)))
            search = Search(Counter(inputs))
            for step in search.peel():
                groups = {tuple(k for k in sorted(candidates) if not (
                    (hap ^ inputs[k][1]) & inputs[k][0])) for hap in range(1 << m)}
                size = max(map(len, groups))
                expected = sorted(g for g in groups if len(g) == size)
                actual = [tuple(i for i, p in enumerate(inputs) if mask >> search.index[p] & 1)
                          for mask in step.ties]
                self.assertEqual(actual, expected)
                self.assertEqual(size, step.score)
                candidates -= set(expected[0])
            self.assertFalse(candidates)

    def test_strong_calls_can_disagree(self):
        from comparisons import compare, fields, CELL, SITE
        ref = Reference("G", 1)
        original, split = [], []
        for i, sequence in enumerate(("AAG", "AAG", "AAG", "G", "G")):
            records = [Observation(str(j), 1, masks(b.encode())) for j, b in enumerate(sequence)]
            unit = raw_umi(str(i), records, ref)
            original.append(unit)
            split.extend(split_family(unit, lambda: iter(records), ref, 0.1)[0])
        selected = partition_cell(split, 0.1).chosen
        a, b = Call(original, ref, DEFAULTS), Call(selected, ref, DEFAULTS)
        self.assertEqual((a.sequence, b.sequence, a.grade, b.grade), ("A", "G", "A", "A"))
        stats = dict(status="pass", confidence="A", n_umis=5, top_umis=5, top_units=5,
                     n_umi_clusters=8, top_reads=5, n_reads=11, qc_gate=1)
        paired, events, counts = [], [], Counter()
        compare("cell", {"fast": (stats, a), "cluster_based": (stats, b)}, ref,
                paired.append, events.append, counts)
        self.assertEqual(counts["joint_S3_lineage_discordant"], 1)
        self.assertEqual(dict(zip(fields(CELL, False), paired[0], strict=True))["joint_S3_bases"], 1)
        self.assertEqual(dict(zip(fields(SITE, False), events[0], strict=True))["joint_S3"], 1)


if __name__ == "__main__":
    unittest.main()
