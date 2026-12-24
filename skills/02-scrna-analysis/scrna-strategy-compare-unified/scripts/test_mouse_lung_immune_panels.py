import hashlib
import json
import subprocess
import sys
import unittest
from pathlib import Path

from select_mouse_lung_panels import EPITHELIAL_PRESET, IMMUNE_PRESET, select_panels


class ImmunePanels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = json.loads(IMMUNE_PRESET.read_text(encoding="utf-8"))
        cls.base = list(cls.raw["by_celltype"])
        cls.fine = list(cls.raw["subsets"])

    def cli(self, *args, valid=True):
        cmd = [sys.executable, "-B", str(Path(__file__).with_name("select_mouse_lung_panels.py")), *args]
        run = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(run.returncode == 0, valid, run.stderr)
        return run.stdout

    def test_inventory_and_shared_definitions(self):
        raw = self.raw
        self.assertEqual((len(self.base), len(self.fine)), (12, 15))
        selected = select_panels(self.base)
        self.assertEqual([len(selected[k]) for k in ("genes", "modules", "expression_only")], [240, 135, 18])
        for k in ("genes", "modules", "expression_only"):
            self.assertEqual(list(selected[k]), list(raw[k]))
        # Lock ordering, membership, role and evidence links. The original epithelial snapshot is separate.
        fixed = {k: raw[k] for k in ("genes", "by_celltype", "subsets", "modules", "expression_only")}
        payload = json.dumps(fixed, ensure_ascii=False, separators=(",", ":")).encode()
        self.assertEqual(hashlib.sha256(payload).hexdigest(),
                         "2180cb641bf50215d07bdaa439692022a51b1a61e0c1ed9f3f3658a87d8befc9")
        ep = json.loads(EPITHELIAL_PRESET.read_text(encoding="utf-8"))
        self.assertEqual(raw["cellclass_identity"], ep["cellclass_identity"])
        self.assertEqual(raw["provenance"]["gene_set_release"]["gmt_sha256"],
                         ep["provenance"]["gene_set_release"]["gmt_sha256"])
        for name in raw["modules"].keys() & ep["modules"].keys():
            self.assertEqual(raw["modules"][name], ep["modules"][name])

    def test_every_type_and_source(self):
        for name in self.base + self.fine:
            panel = select_panels([name])
            info = panel["by_celltype"][name]
            self.assertEqual(list(info["gene_info"]), info["genes"])
            self.assertIn(info["identity_module"], info["modules"])
            self.assertTrue(info["lineage"]["summary"] and info["lineage"]["caution"])
            for key in ("genes", "modules", "expression_only"):
                self.assertEqual(info[key], list(panel[key]))
                self.assertEqual(len(info[key]), len(set(info[key])))
                if name in self.fine:
                    self.assertLessEqual(set(info[key]), set(self.raw["by_celltype"][info["parent"]][key]))
            for spec in [info["lineage"], *info["gene_info"].values(), *panel["modules"].values(),
                         *panel["expression_only"].values()]:
                self.assertTrue(spec["sources"])
                for ref in spec["sources"] + spec.get("context_sources", []):
                    source = panel["provenance"]["sources"][ref]
                    self.assertTrue(source["locator"] and source["model"])
                    if ref == "MAC_USER":
                        self.assertEqual(source["origin"], "user_supplied")
                        self.assertEqual(len(source["sha256"]), 64)
                    else:
                        self.assertTrue(source["url"].startswith("https://"))
            for key, item in panel["expression_only"].items():
                self.assertNotIn(key, panel["modules"])
                self.assertEqual(len(item["genes"]), 1)
                self.assertIn(item["genes"][0], panel["genes"])
        for key, item in self.raw["modules"].items():
            genes = item["genes"]
            self.assertTrue(2 <= len(genes) == len(set(genes)), key)
            self.assertTrue(all(g and g == g.strip() and not g.endswith(("+", "-")) for g in genes))
            self.assertFalse(set(genes).intersection(item["negative_context"]), key)
            self.assertTrue(item["label"] and item["interpretation"])

    def test_subsets_and_mixed_selection(self):
        am = select_panels(["AM"])
        self.assertEqual(am["by_celltype"]["AM"]["parent"], "Macrophage")
        self.assertNotIn("T_Th2", am["modules"])
        self.assertNotIn("IM_NAM_like", am["modules"])
        self.assertIn("Mac_injury", am["modules"])
        self.assertIn("IM_NAM_like", select_panels(["IM"])["modules"])
        self.assertNotIn("subsets", am)
        mixed = select_panels(["IM", "AT2", "GammaDelta_T"])
        self.assertEqual(list(mixed["by_celltype"]), ["IM", "AT2", "GammaDelta_T"])
        self.assertEqual(mixed["genes"].count("Cd74"), 1)
        for item in ("IM_MHCII", "AT2_surfactant", "T_gd17", "HALLMARK_INTERFERON_GAMMA_RESPONSE"):
            self.assertIn(item, mixed["modules"])
        self.assertEqual(len(mixed["cellclass_identity"]["panels"]), 7)
        for name in ("Lyz1_AT2", "IM_IL10", "T_IL17A"):
            self.assertIn(name, mixed["expression_only"])
        for bad in (["AM", "AM"], ["T_cell", "typo"], ["AT2", "AM", "unknown"]):
            with self.assertRaises(ValueError):
                select_panels(bad)

    def test_user_exports(self):
        self.assertEqual(json.loads(self.cli("--list"))["immune"], self.base)
        resolved = json.loads(self.cli("--immune"))
        self.assertEqual(resolved, select_panels(self.base))
        modules = json.loads(self.cli("--immune", "--format", "modules"))
        self.assertEqual(modules, {k: v["genes"] for k, v in self.raw["modules"].items()})
        rows = [line.split("\t") for line in self.cli("--immune", "--format", "gmt").splitlines()]
        self.assertEqual([r[0] for r in rows], list(modules))
        self.assertEqual({r[0]: r[2:] for r in rows}, modules)
        self.assertNotIn("Itgax", modules["IM_NAM_like"])
        for args in ((), ("--immune", "AT2"), ("--list", "AM"), ("--immune", "--list")):
            self.cli(*args, valid=False)


if __name__ == "__main__":
    unittest.main()
