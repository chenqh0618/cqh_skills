import tempfile
import unittest
from pathlib import Path

import pandas as pd
from PIL import Image

from plot_cell_context import HEADER, PAD, PLOT_TOP, SIDE, WIDTH, font, heading_lines
from plot_signal_panels import KINDS, render


class SixPanelPlots(unittest.TestCase):
    def test_long_custom_signal_names_preserve_id_and_wrap_without_clipping(self):
        key = "REACTOME_METABOLISM_OF_NITRIC_OXIDE_NOS3_ACTIVATION_AND_REGULATION"
        lines = heading_lines(key)
        self.assertEqual("".join(lines), key)
        self.assertGreater(len(lines), 1)
        self.assertTrue(all(font(26, True).getlength(line) <= SIDE for line in lines))
        xy = pd.DataFrame({"x": [0, 2], "y": [1, 0]}, index=["a", "b"])
        with tempfile.TemporaryDirectory() as tmp:
            cfg = {"module": [{"unit": "pyUCell", "fields": [{"id": key}]}]}
            data = pd.DataFrame({key: [.2, .5]}, index=xy.index)
            page = render(xy, data, cfg, tmp, "Example")["module"][0]
            self.assertEqual(page["signals"], [key])
            with Image.open(Path(tmp) / page["path"]) as image:
                self.assertEqual(image.width, WIDTH)
                self.assertGreater(image.height, HEADER + PLOT_TOP + SIDE + 83)

    def test_layout_ids_scales_and_missing_evidence(self):
        ids = ["a", "b", "c", "d"]
        coords = pd.DataFrame([[0, 0], [0, 1], [1, 0], [1, 1]], index=ids)
        values = pd.DataFrame({f"s{i}": [0., .2, .5, 1.] for i in range(13)}, index=ids)
        counts = dict(zip(KINDS, [6, 7, 7, 13]))
        config = {kind: [{"unit": "score", "celltypes": ["AT2"],
                          "fields": [{"id": f"s{i}"} for i in range(n)]}] for kind, n in counts.items()}
        config["gene"][0]["fields"].append({"id": "missing", "reason": "Absent feature"})
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            result = render(coords, values.iloc[::-1], config, out, "Signals", "UMAP")
            row_height = PLOT_TOP + SIDE + 83
            for kind, n in counts.items():
                pages = [p for p in result[kind] if "path" in p]
                self.assertEqual([p["signals"] for p in pages],
                                 [[f"s{i}" for i in range(start, min(start + 6, n))] for start in range(0, n, 6)])
                for page in pages:
                    pic = out / page["path"]
                    self.assertTrue(pic.with_suffix(".pdf").is_file())
                    with Image.open(pic) as img:
                        cols=3 if len(page["signals"])==6 else 1
                        rows=2 if cols==3 else 1
                        self.assertEqual(img.size, (WIDTH * cols, HEADER + row_height * rows))
                        for slot in range(cols*rows):
                            x = PAD + (slot % cols) * WIDTH
                            y = HEADER + (slot // cols) * row_height + PLOT_TOP
                            colors = img.crop((x, y, x + SIDE, y + SIDE)).getextrema()
                            self.assertEqual(all(lo == hi == 255 for lo, hi in colors), slot >= len(page["signals"]))
                    self.assertEqual(page["celltypes"], ["AT2"])
            self.assertEqual(result["gene"][-1]["reason"], "Absent feature")
            self.assertNotIn("path", result["gene"][-1])
            self.assertEqual(result["module"][1]["fields"][0]["limits"], [0, 1])
            other = render(coords, values, {"gene": config["gene"]}, out / "reorder", "Signals", "UMAP")
            self.assertEqual(other["gene"], result["gene"])
            self.assertEqual((out / other["gene"][0]["path"]).read_bytes(),
                             (out / "reorder" / other["gene"][0]["path"]).read_bytes())
            with self.assertRaisesRegex(ValueError, "cell IDs"):
                render(coords, values.iloc[:2], config, out, "Signals")


if __name__ == "__main__":
    unittest.main()
