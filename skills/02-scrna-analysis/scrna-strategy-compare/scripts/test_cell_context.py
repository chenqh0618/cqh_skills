import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from plot_cell_context import render, scale_limits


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

    def test_limits(self):
        self.assertEqual(scale_limits(np.ones(20),[.01,.99]),[1.,1.])
        self.assertEqual(scale_limits([0.]*999+[3.],[.01,.99]),[0.,3.])
        with self.assertRaises(ValueError):
            scale_limits([0.,np.nan],[.01,.99])


if __name__=="__main__":
    unittest.main()

