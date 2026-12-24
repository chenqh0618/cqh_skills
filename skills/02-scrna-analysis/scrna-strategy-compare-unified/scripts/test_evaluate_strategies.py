import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from evaluate_strategies import run
from build_viewer import build, prepare_targets


class EvaluationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        ids = [f"00{i}" for i in range(48)]
        units = np.repeat(["u1", "u2", "u3", "u4"], 12)
        classes = np.tile(["A", "B"] * 6, 4)
        effect = np.repeat([0, 0, 0.1, 0.1], 12)
        z = np.tile(np.repeat(np.arange(6), 2), 4) + effect
        cases = pd.DataFrame(
            dict(
                cell_id=ids,
                person=units,
                ref=classes,
                group=np.repeat(["C", "C", "T", "T"], 12),
                program=z,
                score_A=(classes == "A").astype(float),
            )
        )
        self.write(cases, "cells")
        coords = pd.DataFrame(dict(cell_id=ids, PC1=np.where(classes == "A", 5, -5), PC2=z))
        self.write(coords.iloc[::-1], "coords")
        self.write(
            pd.DataFrame(dict(cell_id=ids, r1=classes, r2=np.where(classes == "A", "x", "y"))).iloc[::-1],
            "clusters",
        )
        self.cfg = dict(
            cells="cells.tsv",
            unit="person",
            label="ref",
            reference_kind="independent",
            condition=["group"],
            states=["program"],
            markers={"A": "score_A"},
            contrast={"group": "group", "test": "T", "control": "C"},
            k=2,
            min_units=2,
            min_cells=3,
            baseline="base",
            spaces=[
                dict(
                    id="base",
                    family="m",
                    params={"mode": "PCA"},
                    coordinates="coords.tsv",
                    partitions=[
                        dict(
                            id="cl",
                            resolution=0.4,
                            seed=1,
                            labels={"path": "clusters.tsv", "column": "r1"},
                            repeats={"2": {"path": "clusters.tsv", "column": "r2"}},
                        )
                    ],
                )
            ],
        )

    def write(self, d, name):
        d.to_csv(self.base / (name + ".tsv"), index=False, sep="\t")

    def evaluate(self, suffix="out"):
        manifest = self.base / "evaluation_input.json"
        manifest.write_text(json.dumps(self.cfg))
        out = self.base / suffix
        out.mkdir()
        run(manifest, out)
        return pd.read_csv(out / "metrics.tsv.gz", sep="\t"), json.loads((out / "evaluation.json").read_text())

    def test_scores_with_reordered_cells_and_native_seed_labels(self):
        m, report = self.evaluate()
        for metric in ["macro_f1", "min_seed_ari", "reference_ari", "marker_ap"]:
            self.assertTrue(np.allclose(m.loc[m.metric == metric, "value"].dropna(), 1), metric)
        self.assertEqual(report["tasks"][1]["rows"][0]["candidate"], "cl")
        self.assertEqual(len(m[m.metric == "effect_change"]), 2)
        for r in m[m.metric == "mixing_expected"].itertuples():
            self.assertAlmostEqual(r.value, 6 / 11)
        self.assertTrue((m[m.metric == "within_unit_jaccard"].value == 1).all())
        self.cfg["full_partition_limit"] = 1
        self.cfg["spaces"][0]["partitions"] += [
            dict(id="cl2", resolution=0.6, labels={"path": "clusters.tsv", "column": "r1"})
        ]
        a, _ = self.evaluate("grid")
        self.assertTrue(np.allclose(a.loc[a.metric == "screen_macro_f1", "value"], 1))
        self.assertEqual(set(a.loc[a.metric == "min_seed_ari", "candidate"]), {"cl", "cl2"})

    def test_missing_reference_single_unit_and_failed_space(self):
        del self.cfg["unit"]
        del self.cfg["label"]
        self.cfg["spaces"].append(dict(id="lost", status="failed", reason="fit unavailable"))
        m, report = self.evaluate()
        self.assertFalse(report["tasks"][0]["rows"])
        self.assertFalse(report["tasks"][2]["rows"])
        self.assertEqual(report["tasks"][1]["rows"][0]["status"], "稳定性诊断")
        self.assertTrue(m[(m.metric == "macro_f1")].value.isna().all())
        self.assertIn("fit unavailable", (self.base / "out/coverage.tsv").read_text())

    def test_missing_repeat_is_not_zero_stability(self):
        other = {"id": "cl2", "resolution": 0.3, "labels": {"path": "clusters.tsv", "column": "r1"}}
        self.cfg["spaces"][0]["partitions"].append(other)
        self.cfg["detail_ids"] = ["cl", "cl2"]
        _, report = self.evaluate()
        task = report["tasks"][1]
        self.assertIn("覆盖不齐", task["note"])
        self.assertEqual({r["status"] for r in task["rows"]}, {"并列首选", "并列参考"})

    def test_id_mismatch_and_partition_coverage(self):
        p = self.base / "coords.tsv"
        src = pd.read_csv(p, sep="\t", dtype=str)
        src.iloc[0, 0] = "foreign"
        self.write(src, "coords")
        with self.assertRaisesRegex(ValueError, "cell IDs"):
            self.evaluate()

    def test_ambiguous_contrast_rejected(self):
        md = pd.read_csv(self.base / "cells.tsv", sep="\t", dtype=str)
        md.loc[0, "group"] = "T"
        self.write(md, "cells")
        with self.assertRaisesRegex(ValueError, "varies within"):
            self.evaluate()

    def test_opposite_treatment_is_not_recommended_despite_positive_correlation(self):
        # Within each animal, score increases with position. The nearest other-animal
        # cells are always from the opposite arm, shifting the treatment contrast.
        md = pd.read_csv(self.base / "cells.tsv", sep="\t", dtype=str)
        md["program"] = np.tile(np.repeat(np.arange(6) / 100, 2), 4) + np.repeat([0.0, 0.0, 0.6, 0.6], 12)
        self.write(md, "cells")
        coords = pd.DataFrame(
            dict(
                cell_id=md.cell_id,
                x=np.tile(np.repeat(np.arange(6), 2), 4),
                y=np.repeat([0, 10, 0.01, 10.01], 12),
            )
        )
        self.write(coords, "coords")
        self.cfg["k"] = 1
        m, report = self.evaluate()
        self.assertTrue((m.loc[m.metric == "state_rho", "value"] > 0.99).all())
        np.testing.assert_allclose(m.loc[m.metric == "effect_chance", "value"], -0.6 / 3)
        np.testing.assert_allclose(m.loc[m.metric == "effect_predicted", "value"], -0.6)
        self.assertTrue(report["tasks"][2]["rows"])
        decisions = pd.read_csv(self.base / "out/decisions.tsv", sep="\t")
        self.assertEqual(decisions.loc[decisions.purpose == "同期处理效应保留", "status"].item(), "暂不推荐")
        coords["y"] = np.repeat([0, 0.01, 10, 10.01], 12)
        self.write(coords, "coords")
        m, report = self.evaluate("aligned")
        self.assertEqual(report["tasks"][3]["rows"][0]["status"], "唯一可评价项")
        np.testing.assert_allclose(m.loc[m.metric == "effect_predicted", "value"], 0.6)

    def test_type_only_program_and_insufficient_valid_units(self):
        md = pd.read_csv(self.base / "cells.tsv", sep="\t", dtype=str)
        md["program"] = md.ref.eq("A").astype(float)
        self.write(md, "cells")
        m, report = self.evaluate()
        self.assertFalse(m[m.metric == "state_rho"].value.notna().any())
        self.assertFalse(report["tasks"][2]["rows"])
        md.loc[(md.person == "u1") & (md.ref == "A"), "program"] = np.arange(6)
        self.write(md, "cells")
        _, report = self.evaluate("one_unit")
        self.assertFalse(report["tasks"][2]["rows"])

    def test_scoring_a_program_alone_or_with_another(self):
        md = pd.read_csv(self.base / "cells.tsv", sep="\t", dtype=str)
        rng = np.random.default_rng(13)
        md["program"] = rng.choice([0.0, 0.1, 0.3, 0.6, 0.8], len(md))
        md["another"] = rng.random(len(md))
        self.write(md, "cells")
        self.cfg["k"] = 8
        a, _ = self.evaluate()
        self.cfg["states"].append("another")
        b, _ = self.evaluate("both")

        def program(frame):
            return frame.query(
                "label=='program' and metric in ['state_rho','effect_predicted']"
            ).value.to_numpy()

        np.testing.assert_array_equal(program(a), program(b))

    def test_viewer_requires_a_real_target_and_keeps_legacy_manifest(self):
        _, report = self.evaluate()
        page = {"path": "one.png", "resolutions": [0.4]}
        (self.base / "one.png").write_bytes(b"image fixture")
        m = {
            "title": "Example",
            "axes": [{"key": "mode", "values": ["PCA"]}],
            "records": [
                {"id": "r", "params": {"mode": "PCA"}, "views": {"UMAP": {"gene": [page], "cluster": [page]}}}
            ],
        }
        src = self.base / "view.json"
        src.write_text(json.dumps(m))
        out = self.base / "view.html"
        build(src, out)
        rec = report["tasks"][1]["rows"][0]
        rec["record"] = "r"
        desc = self.base / "out/evaluation.json"
        desc.write_text(json.dumps(report))
        build(src, out, True, desc)
        prior = out.read_bytes()
        rec["record"] = "missing"
        desc.write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "target"):
            build(src, out, True, desc)
        self.assertEqual(prior, out.read_bytes())
        rec["record"] = "r"
        rec["params"]["resolution"] = 0.7
        desc.write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "resolution"):
            build(src, out, True, desc)

    def test_f1_tracks_cluster_and_signal_pages_across_embeddings(self):
        def view(resolutions):
            return {
                "gene": [{"path": "gene.png", "signals": ["A"]}],
                "cluster": [{"path": f"clusters_{v}.png", "resolutions": [v]} for v in resolutions],
            }

        records = [dict(id="r", params={}, views={"UMAP": view([0.3, 0.7]), "tSNE": view([0.7, 0.3])})]
        targets = [dict(signal_type="gene", signal="A", branch="r", resolution=0.7, cluster=2, f1=0.8)]
        item = prepare_targets(targets, records, "f1")[0]
        self.assertEqual(item["cluster_pages"], {"UMAP": 1, "tSNE": 0})
        self.assertEqual(item["pages"], {"UMAP": 0, "tSNE": 0})


if __name__ == "__main__":
    unittest.main()
