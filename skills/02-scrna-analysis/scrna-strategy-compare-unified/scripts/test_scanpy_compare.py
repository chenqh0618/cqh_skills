"""Offline regression tests, including a full CLI run and reuse of the exact original graph."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

from load_branch import load_branch
from prepare_gene_expression import export
from backends.scanpy import correct, graph_leiden, pearson_matrix
from fit import read_fit, read_frame
from inputs import (
    choose_hvg,
    digest,
    hvg_ranks,
    prepare,
    read_counts,
    read_json,
    resolve,
    save_json,
)
from panels import definitions, freeze


def fixture():
    rng = np.random.default_rng(152)
    n = 96
    genes = (
        [
            "A",
            "A",
            "B",
            "C",
            "D",
            "E",
            "mt-Co1",
            "Rpsa",
            "Rplp0",
            "Rps6ka3",
            "Rps19bp1",
            "Xist",
            "Ddx3y",
            "Sry",
            "Sox9",
            "Spike",
            "Mrpl1",
            "ENSMUSG000000002",
        ]
        + [f"G{i}" for i in range(53)]
        + ["Zero"]
    )
    var = pd.DataFrame({"symbol": genes}, index=[f"id_{i}" for i in range(len(genes))])
    labels = np.tile(["L", "R"], n // 2)
    obs = pd.DataFrame(
        {
            "animal": np.tile(["01", "01", "02", "02", "03", "03", "04", "04"], n // 8),
            "lib": np.tile(["a", "a", "b", "b"], n // 4),
            "type": labels,
            "group": np.tile(["C"] * 4 + ["T"] * 4, n // 8),
        },
        index=[str(i).zfill(4) for i in range(n)],
    )
    x = rng.poisson(0.7, (n, len(genes))).astype("int32")
    x[labels == "L", :3] += 4
    x[labels == "R", 3:6] += 5
    x[:, -1] = 0
    a = ad.AnnData(sparse.csr_matrix(x).astype(float) * 0.25, obs=obs, var=var)
    a.layers["counts"] = sparse.csr_matrix(x)
    return a


class ScanpyTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.a = fixture()
        self.a.write_h5ad(self.dir / "in.h5ad")
        self.path = self.dir / "spec.json"
        self.request = {
            "input": {
                "h5ad": "in.h5ad",
                "unit_key": "animal",
                "batch_key": "lib",
                "condition_keys": ["group"],
                "species": "Mus musculus",
                "tissue": "test",
                "symbol_key": "symbol",
                "celltypes": ["L", "R"],
            },
            "hvg": {"batch_key": "lib"},
            "hvg_exclusions": {"extra_symbols": ["Spike"]},
            "grid": {
                "hvg": [32],
                "pca_fit": 10,
                "integration_dims": 9,
                "dims_use": [6],
                "k": [5, 8],
                "resolutions": [0.3, 1.0],
            },
            "strategies": [{"method": "none"}],
            "evaluation": {"label": "type", "reference_kind": "internal", "k": 3, "states": ["core"]},
            "embedding": {"umap": None, "tsne": {"perplexity": 10}},
            "panels": {
                "genes": ["A", "C", "Zero", "Missing"],
                "max_rank": 30,
                "modules": {"core": ["A", "B"], "right": ["D", "C"], "gap": ["E", "Missing"]},
                "by_celltype": {
                    "L": {"genes": ["A"], "modules": ["core"], "identity_module": "core"},
                    "R": {"genes": ["C"], "modules": ["right"], "identity_module": "right"},
                },
            },
        }
        self.cfg = self.resolve()

    def resolve(self):
        save_json(self.path, self.request)
        return resolve(self.path)

    def test_query_order_counts_duplicates_hvg_and_qc(self):
        ids = self.a.obs_names[::-2].tolist()
        pd.DataFrame({"cell_id": ids}).to_csv(self.dir / "ids.tsv", sep="\t", index=False)
        self.request["input"]["cells_file"] = "ids.tsv"
        cfg = self.resolve()
        a, mapping, meta = prepare(cfg)
        self.assertEqual(a.obs_names.tolist(), ids)
        self.assertEqual(meta["n_features"] - meta["n_genes"], 1)
        source = self.a[ids].layers["counts"]
        np.testing.assert_array_equal(a.layers["counts"].sum(axis=1), source.sum(axis=1))
        np.testing.assert_array_equal(a.layers["counts"][:, 0].toarray().ravel(), source[:, :2].sum(axis=1).A1)
        np.testing.assert_allclose(np.expm1(a.X.toarray()).sum(axis=1), 10000, rtol=2e-6)
        self.assertTrue(
            a.var.loc[["mt-Co1", "Rplp0", "Rpsa", "Xist", "Ddx3y", "Sry", "Spike", "id_17"], "excluded"].all()
        )
        self.assertFalse(a.var.loc[["Mrpl1", "Rps6ka3", "Rps19bp1", "Sox9"], "excluded"].any())
        self.assertEqual(mapping.loc[17, "reason"], "unmapped")
        self.assertTrue(a.layers["counts"].has_canonical_format)
        ranks = hvg_ranks(a, cfg)
        genes = choose_hvg(ranks, 32)
        self.assertEqual(len(genes), 32)
        self.assertFalse(a.var.loc[genes.index, "excluded"].any())
        with self.assertRaisesRegex(ValueError, "eligible"):
            choose_hvg(ranks, 300)

    def test_input_errors_do_not_change_members_or_layers(self):
        inp = self.cfg["input"]
        for key, message in [("absent", "missing counts"), ("X", "integer RNA")]:
            with self.assertRaisesRegex(ValueError, message):
                read_counts(dict(inp, counts_layer=key))
        for ids in [["0001", "0001", "0003"], ["0001", "0003", "foreign"]]:
            pd.DataFrame({"cell_id": ids}).to_csv(self.dir / "ids.tsv", sep="\t", index=False)
            with self.assertRaises(ValueError):
                read_counts(dict(inp, cells_file=str(self.dir / "ids.tsv")))
        self.request["grid"]["pca_fitt"] = 7
        with self.assertRaisesRegex(ValueError, "unknown option"):
            self.resolve()

    def test_raw_dense_and_csc_use_actual_annotations(self):
        for which, matrix in [
            ("dense", self.a.layers["counts"].toarray()),
            ("csc", self.a.layers["counts"].tocsc()),
        ]:
            raw = ad.AnnData(matrix, obs=self.a.obs, var=self.a.var)
            self.a.raw = raw
            self.a[:, :12].copy().write_h5ad(self.dir / f"{which}.h5ad")
            inp = dict(
                self.cfg["input"],
                h5ad=str(self.dir / f"{which}.h5ad"),
                counts_layer="raw.X",
                obs_filter={"animal": ["01", "04"], "type": ["L"]},
            )
            counts, obs, var, _ = read_counts(inp)
            self.assertTrue(var.index.equals(raw.var_names))
            np.testing.assert_array_equal(counts.toarray(), self.a[obs.index].layers["counts"].toarray())

    def test_pearson_full_library_offsets_and_guard(self):
        x = self.a.layers["counts"]
        ix = np.array([0, 5, 8, 12])
        got = pearson_matrix(x, ix, 100.0, 1)
        m = x.toarray().astype(float)
        mu = np.outer(m.sum(axis=1), m.sum(axis=0)[ix]) / m.sum()
        wanted = (m[:, ix] - mu) / np.sqrt(mu + mu**2 / 100)
        np.testing.assert_allclose(got, np.clip(wanted, -np.sqrt(len(m)), np.sqrt(len(m))), rtol=1e-6)
        with self.assertRaisesRegex(ValueError, "max_dense_gib"):
            pearson_matrix(x, ix, 100.0, 1e-10)

    def test_corrected_axes_and_interleaved_batches(self):
        x = np.arange(80, dtype=float).reshape(20, 4)
        batch = pd.Series(["z", "b"] * 10)
        for value in (x + 1, (x + 1).T):
            with patch("harmonypy.run_harmony") as backend:
                backend.return_value.Z_corr = value
                z, _ = correct(x, batch, "harmony", {}, 5)
                np.testing.assert_array_equal(z, x + 1)
        with patch("scanorama.assemble", side_effect=lambda blocks, **kw: [blocks[0] + 10, blocks[1] + 20]):
            y, _ = correct(x, batch, "scanorama", {"knn": 2}, 3)
            np.testing.assert_array_equal(y, x + np.tile([[10], [20]], (10, 1)))
        with patch("harmonypy.run_harmony") as backend:
            backend.return_value.Z_corr = x[:-1]
            with self.assertRaisesRegex(ValueError, "expected finite"):
                correct(x, batch, "harmony", {}, 5)

    def test_binary_expression_and_reordered_coordinates(self):
        a, _, _ = prepare(self.cfg)
        frame = pd.DataFrame({"cell_id": a.obs_names, "x": np.arange(a.n_obs), "y": -np.arange(a.n_obs)})
        frame.iloc[::-1].to_csv(self.dir / "xy.tsv", sep="\t", index=False)
        table = self.dir / "views.tsv"
        table.write_text("record\tembedding\tpath\tx\ty\na\tUMAP\txy.tsv\tx\ty\nb\tUMAP\txy.tsv\tx\ty\n")
        out = self.dir / "data"
        index = export(a, table, out, target_sum=10000)
        self.assertEqual(index["coordinates"]["a"], index["coordinates"]["b"])
        xy = np.fromfile(out / index["coordinates"]["a"]["UMAP"], dtype="<f8").reshape(2, -1)
        np.testing.assert_array_equal(xy.T, frame[["x", "y"]])
        reconstructed = np.zeros(a.shape)
        pos = 0
        for block in index["chunks"]:
            path = out / block["file"]
            self.assertEqual(path.stem, digest(path))
            size = block["offsets"][-1]
            ids = np.fromfile(path, "<i4", count=size)
            values = np.fromfile(path, "<f4", offset=size * 4)
            for i, j in zip(block["offsets"], block["offsets"][1:]):
                reconstructed[ids[i:j], pos] = values[i:j]
                pos += 1
        np.testing.assert_array_equal(reconstructed, a.X.toarray())
        frame.iloc[1:].to_csv(self.dir / "xy.tsv", sep="\t", index=False)
        with self.assertRaisesRegex(ValueError, "differ"):
            export(a, table, self.dir / "invalid", target_sum=10000)

    def test_positives_ties_missing_and_zero(self):
        a, _, _ = prepare(self.cfg)
        a.X = sparse.csr_matrix(([6.0, 6.0, 2.0], ([0, 0, 1], [0, 1, 0])), shape=a.shape)
        values, fields = freeze(a, self.cfg, definitions(self.cfg), self.dir)
        self.assertAlmostEqual(values["module:core"].iloc[0], 1.0)
        self.assertAlmostEqual(values["module:core"].iloc[1], 1.0 - 28.0 / 57.0, places=6)
        self.assertEqual(values["module:core"].iloc[2], 0.0)
        self.assertTrue("reason" in fields["module"]["gap"])
        self.assertTrue("reason" in fields["gene"]["Missing"])
        self.assertEqual(fields["gene"]["Zero"]["limits"], [0, 0])
        self.assertEqual(fields["celltype_identity"]["L"]["column"], "module:core")

    def test_cli_native_graph_reuse_downstream_and_invalid_branch(self):
        command = [sys.executable, "-B", str(Path(__file__).with_name("run_compare.py")), str(self.path)]
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", NUMBA_NUM_THREADS="1")

        def execute(dest, *options):
            p = subprocess.run(
                [*command, "--out", str(dest), "--stage","full", *map(str, options)],
                cwd=self.dir,
                env=env,
                text=True,
                capture_output=True,
                check=False,
            )
            return p.returncode, p.stdout + p.stderr

        source = digest(self.dir / "in.h5ad")
        self.request["grid"]["k"].append(100)
        cfg = self.resolve()
        out = self.dir / "original"
        rc, log = execute(out)
        self.assertEqual(rc, 2, log)
        self.assertEqual(digest(self.dir / "in.h5ad"), source)
        self.assertEqual(read_json(out / "run.json")["status"], "partial")
        self.assertGreater((out / "site/compare.html").stat().st_size, 10000)
        base = out / "fit"
        fit = read_fit(base, cfg)
        good, second, bad = fit["records"]
        self.assertEqual(bad["status"], "failed")
        self.assertEqual(good["space"], second["space"])
        self.assertNotEqual(good["graph"], second["graph"])
        with self.assertRaisesRegex(ValueError, "failed"):
            load_branch(base, bad["id"])
        a = load_branch(base, good["id"])
        a.write_h5ad(self.dir / "chosen.h5ad")
        self.assertTrue(ad.read_h5ad(self.dir / "chosen.h5ad").obs_names.equals(self.a.obs_names))
        graph = sparse.load_npz(base / good["graph"])
        self.assertEqual((graph != a.obsp["connectivities"]).nnz, 0)
        self.assertEqual((sparse.load_npz(base / good["distances"]) != a.obsp["distances"]).nnz, 0)
        self.assertEqual(a.obsm["X_pca"].shape, (96, 6))
        for part in good["partitions"]:
            actual = graph_leiden(graph, part["resolution"], cfg["seed"], 2)
            self.assertEqual(adjusted_rand_score(actual, a.obs[part["column"]]), 1)
        coverage = pd.read_csv(out / "evaluation/coverage.tsv", sep="\t")
        self.assertTrue(coverage.loc[coverage.candidate == bad["id"], "stage"].eq("failed").all())
        top = pd.read_csv(out / "ranking/signal_cluster_top3.tsv", sep="\t")
        self.assertFalse(top.duplicated(["signal_type", "signal", "branch"]).any())
        self.assertNotIn(bad["id"], set(top.branch))
        initial = digest(base / "fit.json")
        self.request["panels"].update(modules={"new": ["C", "D", "G2"]}, by_celltype={})
        self.request["evaluation"]["states"] = ["new"]
        self.resolve()
        updated = self.dir / "update"
        rc, log = execute(updated, "--reuse-fit", base)
        self.assertEqual(rc, 2, log)
        self.assertTrue(read_json(updated / "run.json")["reused"])
        self.assertFalse((updated / "fit").exists())
        self.assertEqual(digest(base / "fit.json"), initial)
        got = read_frame(updated / "signals.tsv.gz", a.obs_names, numeric=True)
        self.assertIn("module:new", got)
        self.assertNotIn("module:core", got)
        overlap = pd.read_csv(updated / "signal_hvg_overlap.tsv", sep="\t")
        row = overlap[overlap.signal == "new"].iloc[0]
        self.assertTrue(row.state)
        self.assertEqual(row.n_overlap, len({"C", "D", "G2"} & set(a.var_names[a.var.highly_variable])))
        self.request["seed"] = 761
        with self.assertRaisesRegex(ValueError, "signature"):
            read_fit(base, self.resolve())
        (base / good["graph"]).write_bytes(b"broken")
        with self.assertRaisesRegex(ValueError, "checksum"):
            read_fit(base)


if __name__ == "__main__":
    unittest.main()
