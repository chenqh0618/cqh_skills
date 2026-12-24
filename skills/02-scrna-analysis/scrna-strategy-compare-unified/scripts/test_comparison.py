"""Regressions for the admission policy, membership correspondence and evidence boundaries."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from comparison import matched_changes, overlap
from evaluate_strategies import run
from evaluation_metrics import check_partition
from screening import FullScreen, shortlist
from strategy_decisions import paired_f1


class ComparisonTests(unittest.TestCase):
    def test_touching_zero_is_not_a_sign_reversal(self):
        for vals, reversal in [([0, 0], False), ([0, 0.2], False), ([-0.1, 0.2], True)]:
            df = pd.DataFrame(
                dict(
                    unit=["u1", "u2"] * 2,
                    candidate=["a", "a", "b", "b"],
                    metric="macro_f1",
                    scope="delete_unit",
                    value=[0.5 + x for x in vals] + [0.5, 0.5],
                )
            )
            self.assertEqual(paired_f1(df, "a", "b")[1], reversal)

    def test_full_matches_detailed_with_unbalanced_units_parents_and_unknowns(self):
        rng = np.random.default_rng(401)
        md = pd.DataFrame(
            dict(
                unit=np.repeat(["01", "02", "03", "04"], [17, 65, 9, 29]),
                label=rng.choice(["A", "B", "C", "D", ""], 120, p=[0.25, 0.2, 0.2, 0.1, 0.25]),
            )
        )
        parents = dict(A="X", B="X", C="X", D="Y")
        cfg = dict(min_units=3, min_cells=8)
        screen = FullScreen(md, parents, cfg)
        for k in (1, 4, 17, 119):
            calls = np.array(["z%s" % v for v in rng.integers(0, k, len(md))])
            summary = {}

            def capture(metric, value, scope="summary", **_):
                if scope == "summary":
                    summary[metric] = value

            check_partition(calls, md, cfg, parents, capture)
            actual, clusters, _ = screen.score(calls)
            self.assertAlmostEqual(actual, summary["macro_f1"], places=12)
            self.assertEqual(clusters, len(set(calls)))

    def test_full_near_candidates_survive_even_if_requested_details_are_sparse(self):
        rows = [
            dict(
                candidate=str(k),
                family="h",
                space="s",
                k=15,
                resolution=0.01 * (k + 1),
                full_F1=0.96 - k * 0.0001,
                baseline="pca",
            )
            for k in range(125)
        ]
        rows.extend(
            [
                dict(candidate="base", family="pca", space="pca", k=15, resolution=0.57, full_F1=0.81),
                dict(candidate="base2", family="pca", space="pca", k=15, resolution=0.58, full_F1=0.91),
            ]
        )
        opts = dict(full_partition_limit=100, f1_tolerance=0.01, detail_ids=["123"])
        selected = shortlist(rows, opts)
        self.assertEqual({r["candidate"] for r in rows if r["near"]}, {str(i) for i in range(101)})
        self.assertTrue({"56", "100", "base", "123"} <= selected)
        self.assertNotIn("105", selected)
        self.assertEqual(rows[56]["matched_control"], "base")
        self.assertIn("matched_control", rows[-2]["review_reason"])

    def test_relabel_split_merge(self):
        a = np.array(list("aaabbbcc"))
        b = np.array(list("55522233"))
        rows, j, mutual = overlap(a, b)
        np.testing.assert_array_equal(j, 1)
        self.assertTrue(mutual.all())
        c = np.array(list("pppqqprr"))
        rows, j, mutual = overlap(a, c)
        self.assertEqual(rows.intersection.sum(), len(a))
        self.assertEqual(rows.left_to_n.max(), 2)
        self.assertEqual(rows.right_from_n.max(), 2)
        self.assertEqual(int((~mutual).sum()), 1)
        self.assertAlmostEqual(j[5], 1 / 6)
        np.testing.assert_allclose(j, overlap(c, a)[1])

    def test_matching_isolates_one_axis(self):
        d = dict(
            candidate="A",
            backend="scanpy",
            normalization="log1p",
            integration="harmony",
            batch_key="library",
            hvg=2000,
            dims=30,
            k=15,
            resolution=0.3,
            n_clusters=5,
            full_F1=0.9,
            near=True,
        )
        grid = [
            d,
            dict(d, candidate="B", k=20),
            dict(d, candidate="C", k=30),
            dict(d, candidate="D", hvg=3000, batch_key="donor"),
            dict(d, candidate="E", batch_key="donor"),
            dict(d, candidate="F", k=20),
        ]
        info = {r["candidate"]: {"settings": {"theta": 3 if r["candidate"] == "F" else 1}} for r in grid}
        changes = list(matched_changes(grid, info))
        terms = {(r["axis"], r["left"], r["right"]) for r in changes}
        self.assertIn(("k", "A", "B"), terms)
        self.assertIn(("param.theta", "B", "F"), terms)
        self.assertNotIn(("k", "A", "C"), terms)
        self.assertFalse(any({r["left"], r["right"]} in ({"A", "D"}, {"A", "F"}) for r in changes))

    def test_protection_and_confirmation_are_not_optimistic_fallbacks(self):
        with tempfile.TemporaryDirectory() as root:
            d = Path(root)
            ids = [f"q{i}" for i in range(60)]
            lab = np.tile(["A", "A", "B"], 20)
            meta = pd.DataFrame(
                dict(
                    cell_id=ids,
                    animal=np.repeat(list("abcd"), 15),
                    known=lab,
                    marker=(lab == "B").astype(int),
                    confirm=(lab == "A").astype(int),
                )
            )
            meta.to_csv(d / "cells", index=False, sep="\t")
            pd.DataFrame(dict(cell_id=ids, original=lab, other=lab)).to_csv(d / "labels", index=False, sep="\t")
            spec = dict(
                cells="cells",
                unit="animal",
                label="known",
                reference_kind="independent",
                min_cells=3,
                k=3,
                panel_cap=1,
                full_partition_limit=1,
                protected_labels=["B"],
                min_protected_recall=0.85,
                markers={"B": "marker"},
                confirmation={"A": "confirm"},
                diagnostic_markers=["B"],
                diagnostic_confirmation=[],
                spaces=[
                    dict(
                        id="graph",
                        params={},
                        graph_only=True,
                        partitions=[
                            dict(
                                id="p" + str(i),
                                resolution=i / 10,
                                labels={"path": "labels", "column": "original"},
                                repeats={"2": dict(path="labels", column="other")},
                            )
                            for i in range(1, 5)
                        ],
                    )
                ],
            )

            def check(name):
                manifest = d / "spec.json"
                manifest.write_text(json.dumps(spec))
                dest = d / name
                dest.mkdir()
                run(manifest, dest)
                return json.loads((dest / "evaluation.json").read_text())["tasks"]

            first = check("a")
            self.assertEqual(len(first[1]["rows"]), 4)
            self.assertEqual(first[0]["rows"], [])
            self.assertIn("共同 marker AP 增量 未估计", first[1]["rows"][0]["evidence"])
            self.assertIn("预留复核", " ".join(first[1]["rows"][0]["details"]))
            meta["confirm"] = 1 - meta["confirm"]
            meta.to_csv(d / "cells", index=False, sep="\t")
            second = check("b")
            self.assertEqual(
                [(r["candidate"], r["status"]) for r in first[1]["rows"]],
                [(r["candidate"], r["status"]) for r in second[1]["rows"]],
            )
            spec["protected_labels"] = ["absent"]
            rejected = check("c")
            self.assertTrue(all(r["status"] == "未通过预设保护条件" for r in rejected[1]["rows"]))
            self.assertIn("暂不推荐", (d / "c/decisions.tsv").read_text())


if __name__ == "__main__":
    unittest.main()
