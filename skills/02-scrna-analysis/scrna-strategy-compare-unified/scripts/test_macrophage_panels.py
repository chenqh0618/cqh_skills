"""Check the user formulas, their frozen mouse projection and the two export interfaces."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import unittest

from select_human_lung_panels import select_panels as human
from select_mouse_lung_panels import select_panels as mouse


class MacrophagePanels(unittest.TestCase):
    def test_import_from_unrelated_directory(self):
        for organism, expected in (("human", "Homo sapiens"), ("mouse", "Mus musculus")):
            script = Path(__file__).with_name(f"select_{organism}_lung_panels.py").resolve()
            code = """
import importlib.util, sys
spec = importlib.util.spec_from_file_location("panel", sys.argv[1])
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
print(module.select_panels(["AM"])["species"])
"""
            out = subprocess.check_output([sys.executable, "-I", "-B", "-c", code, str(script)], text=True)
            self.assertEqual(out.strip(), expected)

    def test_original_human_formulas(self):
        panel = human(["Macrophage"])
        self.assertEqual(panel["species"], "Homo sapiens")
        self.assertEqual(panel["by_celltype"]["Macrophage"]["identity_module"], "Mac_core")
        # Reconstruct the original user-supplied TSV without depending on the project.
        tsv = "module\tlabel\tgenes\n"
        for key, item in panel["modules"].items():
            if not key.startswith("Mac_Hs_M"):
                continue
            tsv += f"{key[-3:]}\t{item['label_zh']}\t{' '.join(item['genes'])}\n"
        expected = "6bc2a36a503873bb29ac10a384b3ba5e6ca83d9a48eb771d65a39982096fa17b"
        self.assertEqual(hashlib.sha256(tsv.encode()).hexdigest(), expected)
        self.assertEqual(panel["provenance"]["sources"]["MAC_USER"]["sha256"], expected)

    def test_mouse_projection(self):
        hs, mm = human(["Macrophage"]), mouse(["Macrophage"])
        self.assertEqual(mm["species"], "Mus musculus")
        self.assertEqual(hs["provenance"]["sources"]["MAC_USER"], mm["provenance"]["sources"]["MAC_USER"])
        mapping = mm["provenance"]["macrophage_orthology"]
        targets = mapping["targets"]
        user = {k: m for k, m in hs["modules"].items() if k.startswith("Mac_Hs_M")}
        self.assertEqual(set(targets), {g for m in user.values() for g in m["genes"]})
        self.assertEqual({g for g, v in targets.items() if not v}, {"CXCL8", "LILRB4"})
        self.assertEqual({g for g, v in targets.items() if len(v) > 1}, {"CXCL2", "CXCL3", "CCL2", "SERPINA1"})
        self.assertEqual(set(mapping["retained_with_multiple_human_genes"]), {"Ccl3", "Cxcl5", "Fabp5"})
        symbols = mapping["reference_symbols"]
        projected = {g: symbols.get(v[0], {}).get("symbol", v[0]) for g, v in targets.items() if len(v) == 1}
        members = []
        for key, spec in user.items():
            other = mm["modules"][key.replace("_Hs_", "_Mm_")]
            self.assertEqual(other["human_module"], key)
            self.assertEqual(other["label_zh"], spec["label_zh"])
            self.assertEqual(other["genes"], [projected[g] for g in spec["genes"] if g in projected])
            self.assertEqual(other["excluded_human_genes"], [g for g in spec["genes"] if g not in projected])
            members.extend(other["genes"])
        self.assertEqual((len(members), len(set(members))), (37, 33))
        self.assertEqual(mm["modules"]["Mac_Mm_M02"]["genes"], ["Tnf", "Ccl3"])
        self.assertEqual(mm["modules"]["Mac_Mm_M07"]["genes"], ["C1qa", "C1qb", "C1qc"])
        self.assertEqual(mm["modules"]["Mac_Mm_M08"]["genes"], ["Chit1", "Chil1", "Pla2g7", "Gpnmb", "Mmp9", "Spp1"])

    def test_entries_and_deduplication(self):
        expected = {"Macrophage": range(1, 12), "AM": [1, 2, 3, 6, 7, 9, 10, 11], "IM": range(2, 12)}
        for select, prefix, counts in [(human, "Mac_Hs_", [52, 43, 38]), (mouse, "Mac_Mm_", [69, 57, 54])]:
            combined = select(["IM", "AM", "Macrophage"])
            self.assertEqual(list(combined["by_celltype"]), combined["celltypes"])
            self.assertEqual(sum(k.startswith(prefix) for k in combined["modules"]), 11)
            for (name, numbers), count in zip(expected.items(), counts):
                keys = list(select([name])["modules"])
                self.assertEqual(keys, combined["by_celltype"][name]["modules"])
                self.assertEqual(len(keys), count)
                self.assertEqual([k for k in keys if k.startswith(prefix)], [f"{prefix}M{n:02d}" for n in numbers])
                for k in keys:
                    if k.startswith(prefix):
                        self.assertEqual(combined["modules"][k]["category"], "type_state")
        for select, prefix in ((human, "Mac_Hs_"), (mouse, "Mac_Mm_")):
            self.assertFalse(any(k.startswith(prefix) for k in select(["Monocyte", "AT2"])["modules"]))

    def test_human_cli(self):
        script = Path(__file__).with_name("select_human_lung_panels.py")

        def cli(*args, valid=True):
            run = subprocess.run([sys.executable, "-B", str(script), *args], capture_output=True, text=True)
            self.assertEqual(run.returncode, 0 if valid else 2, run.stderr)
            return run.stdout

        types = json.loads(cli("--list"))
        self.assertTrue({"Monocyte", "Macrophage"} <= set(types["immune"]))
        self.assertEqual([types["subsets"][k] for k in ("AM", "IM")], ["Macrophage"] * 2)
        self.assertEqual(json.loads(cli("--immune")), human(types["immune"]))
        full = json.loads(cli("AM", "IM"))
        self.assertEqual(full, human(["AM", "IM"]))
        sets = json.loads(cli("AM", "IM", "--format", "modules"))
        rows = [line.split("\t") for line in cli("AM", "IM", "--format", "gmt").splitlines()]
        self.assertEqual(sets, {k: v["genes"] for k, v in full["modules"].items()})
        self.assertEqual(list(sets), list(full["modules"]))
        self.assertEqual(rows, [[k, v["label"], *v["genes"]] for k, v in full["modules"].items()])
        for args in ((), ("AM", "AM"), ("Not_a_celltype",), ("--immune", "IM"), ("AM", "--list"), ("--list", "--immune")):
            cli(*args, valid=False)


if __name__ == "__main__":
    unittest.main()
