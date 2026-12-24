import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from plot_cell_context import HEADER, PAD, PLOT_TOP, SIDE, WIDTH, render, scale_limits
from prepare_scrublet import capture_scrublet


class ContextPlotTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.coords = pd.DataFrame([[0., 0.], [1., 0.], [0., 1.]], index=["a","b","c"])
        self.attrs = pd.DataFrame({"umi":[2,7,5],"sample":["s1","s2","s1"]}, index=self.coords.index)
        self.config = {"technical":[{"column":"umi","label":"nCount","unit":"UMI"}],
                       "metadata":[{"column":"sample","label":"Sample","palette":{"s1":"#336699","s2":"#aa5555","absent":"#999999"}}]}

    def draw(self, attrs, output):
        return render(self.coords, attrs, self.config, self.root/output, "Example", "UMAP")

    def test_order_alignment_fixed_scale_and_exports(self):
        first=self.draw(self.attrs,"one")
        second=self.draw(self.attrs.iloc[::-1],"two")
        self.assertEqual(first,second)
        for kind,pages in first.items():
            name=pages[0]["path"]
            p=self.root/"one"/name
            with Image.open(p) as im:
                self.assertAlmostEqual(im.info["dpi"][0],300,delta=1)
                self.assertGreater(im.width,300)
            self.assertEqual(p.read_bytes(),(self.root/"two"/name).read_bytes())
            self.assertTrue(p.with_suffix(".pdf").is_file())

    def test_invalid_cells_and_unknown_category(self):
        for bad in [self.attrs.iloc[:2],self.attrs.rename(index={"a":"b"}),self.attrs.assign(sample="other")]:
            with self.assertRaises(ValueError):
                self.draw(bad,"bad")

    def test_technical_six_panel_order_scale_and_pagination(self):
        template = Path(__file__).resolve().parents[1] / "assets/reference_config.json"
        roles = json.loads(template.read_text())["context"]["technical_roles"]
        self.assertEqual(roles, ["nCount", "nFeature", "mitochondrial_percent", "ribosomal_percent",
                                 "soupx_removed_percent", "scrublet"])
        fields = [{"column": name, "label": name, "unit": "test"} for name in [*roles, "custom"]]
        fields[5].update(label="Scrublet score", unit="raw score (0–1)")
        data = pd.DataFrame({f["column"]: [2, 4, 7] for f in fields}, index=self.coords.index)
        data["scrublet"] = [.01, .25, .99]
        self.config = {"technical": fields}
        pages = self.draw(data.iloc[::-1], "full")["technical"]
        self.assertEqual([len(p["fields"]) for p in pages], [6, 1])
        self.assertEqual([f["column"] for f in pages[0]["fields"]], roles)
        self.assertTrue(pages[0]["caption"].endswith("Scrublet score"))
        np.testing.assert_allclose(pages[0]["fields"][5]["limits"], [.0148, .9752])
        row = PLOT_TOP + SIDE + 83
        with Image.open(self.root / "full" / pages[0]["path"]) as im:
            self.assertEqual(im.size, (3 * WIDTH, HEADER + 2 * row))
            x, y = 2 * WIDTH + PAD, HEADER + row + PLOT_TOP
            self.assertLess(im.crop((x, y, x + SIDE, y + SIDE)).getextrema()[0][0], 255)
        self.config = {"technical": fields[:4]}
        old = self.draw(data, "legacy")["technical"]
        self.assertEqual(len(old), 1)
        with Image.open(self.root / "legacy" / old[0]["path"]) as im:
            self.assertEqual(im.size, (2 * WIDTH, HEADER + 2 * row))

    def test_scrublet_reuse_and_invalid_sources(self):
        scores = pd.Series([.13, .44, .29], index=["b", "a", "c"], name="doublet_score")
        actual = capture_scrublet(["a", "b"], existing=scores)
        pd.testing.assert_series_equal(actual, pd.Series([.44, .13], index=["a", "b"], name="scrublet"))
        for bad in (scores.rename("scDblFinder.score"), scores.rename("scrublet_percentile"),
                    scores > .2, scores * 10, scores.iloc[:1], scores.mask(scores > .3),
                    scores.rename(index={"c": "a"})):
            with self.assertRaises(ValueError):
                capture_scrublet(["a", "b"], existing=bad)
        with self.assertRaisesRegex(ValueError, "Missing complete filtered"):
            capture_scrublet(["a"])

    def test_scrublet_full_capture_then_subset(self):
        try:
            import anndata as ad
            import scanpy  # noqa: F401 (optional dependency)
        except ImportError:
            self.skipTest("Scanpy required only for computing scores")
        from scipy.sparse import csr_matrix
        counts = np.random.default_rng(42).poisson(.7, size=(320, 700)).astype("int32")
        capture = ad.AnnData(csr_matrix(counts), obs=pd.DataFrame(index=[f"lib:{i}" for i in range(320)]))
        options = dict(expected_doublet_rate=.08, seed=42, threshold=.2, use_approx_neighbors=False,
                       n_prin_comps=10, verbose=False)
        ids = capture.obs_names[[10, 7, 60, 90, 77]]
        scores = capture_scrublet(ids, filtered=capture, **options)
        self.assertNotIn("doublet_score", capture.obs)
        self.assertTrue(scores.index.equals(ids) and scores.between(0, 1).all() and scores.nunique() > 1)
        capture.X = capture.X.astype(float) * .5
        with self.assertRaisesRegex(ValueError, "integer RNA counts"):
            capture_scrublet(ids, filtered=capture, **options)

    def test_limits(self):
        self.assertEqual(scale_limits(np.ones(20),[.01,.99]),[1.,1.])
        self.assertEqual(scale_limits([0.]*999+[3.],[.01,.99]),[0.,3.])
        with self.assertRaises(ValueError):
            scale_limits([0.,np.nan],[.01,.99])


if __name__=="__main__":
    unittest.main()

