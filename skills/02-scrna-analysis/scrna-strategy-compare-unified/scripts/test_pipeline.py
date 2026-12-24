"""End-to-end contracts that depend on multiple stages or more than one backend."""

import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from inputs import digest, prepare, read_json, resolve, save_json
from load_branch import load_branch
from panels import definitions
from test_scanpy_compare import fixture


class Workflow(unittest.TestCase):
    def setUp(self):
        td = TemporaryDirectory()
        self.addCleanup(td.cleanup)
        self.root = Path(td.name)
        fixture().write_h5ad(self.root / "query.h5ad")
        self.spec = self.root / "task.json"
        self.request = {
            "input": {
                "h5ad": "query.h5ad",
                "symbol_key": "symbol",
                "unit_key": "animal",
                "batch_key": "lib",
                "condition_keys": ["group"],
                "species": "Mus musculus",
            },
            "grid": {
                "hvg": [28],
                "pca_fit": 9,
                "integration_dims": 8,
                "dims_use": [6],
                "k": [5],
                "resolutions": [0.2, 0.6],
            },
            "evaluation": {
                "label": "type",
                "reference_kind": "independent",
                "markers": {"L": "A"},
                "confirmation": {"R": ["C", "D"]},
                "k": 3,
                "full_partition_limit": 1,
            },
            "strategies": [{"method": "none"}],
            "panels": {"genes": ["B", "C"]},
            "embedding": {"umap": None, "tsne": None},
        }
        save_json(self.spec, self.request)

    def run_cli(self, dest, *options, valid=True):
        save_json(self.spec, self.request)
        process = subprocess.run(
            [
                sys.executable,
                "-B",
                str(Path(__file__).with_name("run_compare.py")),
                str(self.spec),
                "--out",
                str(self.root / dest),
                *options,
            ],
            capture_output=True,
            text=True,
            cwd=self.root,
        )
        log = process.stdout + process.stderr
        if valid:
            self.assertEqual(process.returncode, 0, log[-2200:])
        else:
            self.assertNotEqual(process.returncode, 0, log)
        return log

    def test_reserved_markers_and_human_panels(self):
        cfg = resolve(self.spec)
        a, _, _ = prepare(cfg)
        self.assertTrue(a.var.loc[["A", "C", "D"], "reserved"].all())
        self.assertTrue(a.var.loc[["A", "C", "D"], "excluded"].all())
        self.assertTrue(a.layers["counts"].has_canonical_format)
        self.request["evaluation"]["confirmation"] = {"L": "A"}
        save_json(self.spec, self.request)
        self.assertRaisesRegex(ValueError, "overlap", resolve, self.spec)
        self.request["evaluation"] = {}
        self.request["input"].update(species="Homo sapiens", tissue="lung", celltypes=["AT1", "AT2"])
        self.request["panels"] = {"preset": "human_lung"}
        save_json(self.spec, self.request)
        self.assertRaisesRegex(ValueError, "adult", resolve, self.spec)
        self.request["input"]["stage"] = "adult"
        save_json(self.spec, self.request)
        defs = definitions(resolve(self.spec))
        self.assertEqual(defs["preset"]["species"], "Homo sapiens")
        self.assertEqual(set(defs["identity_modules"]), {"AT1", "AT2"})

    def test_no_layout_then_render_and_reject_modified_scores(self):
        self.run_cli("screen", "--stage", "screen")
        screen = self.root / "screen"
        self.assertTrue((screen / "evaluation/all_partitions.tsv.gz").is_file())
        self.assertFalse((screen / "evaluation/native_partitions").exists())
        self.assertFalse((screen / "layouts").exists())
        self.assertFalse((screen / "evaluated.json").exists())
        self.run_cli("analysis", "--reuse-fit", str(screen / "fit"))
        source = self.root / "analysis"
        self.assertTrue((source / "evaluated.json").is_file())
        self.assertFalse((source / "site").exists())
        self.assertFalse((source / "ranking").exists())
        self.assertFalse((screen / "fit/none_h28_d6_UMAP.tsv.gz").exists())
        audit = pd.read_csv(source / "marker_overlap.tsv", sep="\t")
        self.assertEqual(set(audit.role), {"selection", "diagnostic"})
        original = digest(source / "evaluation/decisions.tsv")
        self.request["embedding"]["tsne"] = {"perplexity": 8}
        (self.root / "query.h5ad").rename(self.root / "offline.h5ad")
        flags = ("--stage", "render", "--from-evaluation", str(source))
        self.run_cli("display", *flags)
        self.assertEqual(digest(source / "evaluation/decisions.tsv"), original)
        self.assertTrue((self.root / "display/site/compare.html").is_file())
        self.assertFalse((self.root / "display/ranking").exists())
        self.assertFalse((self.root / "display/fit").exists())
        chosen = load_branch(screen / "fit", "none_h28_d6_k5", self.root / "display")
        self.assertEqual(chosen.obsm["X_tsne"].shape, (96, 2))
        marker = source / "signals.tsv.gz"
        marker.write_bytes(marker.read_bytes() + b"mismatch")
        self.assertIn("checksum mismatch", self.run_cli("bad", *flags, valid=False))

    @unittest.skipUnless(
        os.getenv("SCRNA_R_LAUNCHER") or os.getenv("SCRNA_RSCRIPT"),
        "Set SCRNA_RSCRIPT or SCRNA_R_LAUNCHER to test native Seurat",
    )
    def test_both_native_graphs_on_same_cells(self):
        self.request["strategies"].append({"backend": "seurat", "method": "none"})
        self.run_cli("mixed")
        out = self.root / "mixed"
        fit = read_json(out / "fit/fit.json")
        self.assertEqual(len(fit["spaces"]), 2)
        self.assertEqual({spec["params"]["backend"] for spec in fit["spaces"].values()}, {"scanpy", "seurat"})
        for row in fit["records"]:
            a = load_branch(out / "fit", row["id"])
            self.assertEqual(a.n_obs, 96)
            self.assertEqual(a.var.highly_variable.sum(), 28)
            self.assertFalse(a.var.loc[["A", "C", "D"], "highly_variable"].any())
            self.assertEqual(a.obs_names.tolist(), fixture().obs_names.tolist())
        scores = pd.read_csv(out / "evaluation/metrics.tsv.gz", sep="\t")
        checked = scores[scores.metric == "min_seed_ari"]
        self.assertTrue(len(checked) >= 2 and checked.value.notna().all())
        pairs = pd.read_csv(out / "evaluation/strategy_pairs.tsv", sep="\t")
        self.assertTrue(pairs.reason.str.contains("adjacent_resolution").any())
        self.assertFalse((out / "site").exists())


if __name__ == "__main__":
    unittest.main()
