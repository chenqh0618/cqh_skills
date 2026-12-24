"""Offline checks of human lung evidence, exports and species boundaries."""
import copy
import csv
import hashlib
from itertools import combinations
import json
import subprocess
import sys
import unittest

import select_human_lung_panels as human
import select_mouse_lung_panels as mouse
from lung_panels import _combine


class HumanLungPanels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = {g: json.loads(path.read_text(encoding="utf-8")) for g, path in human.PANELS.items()}
        cls.full = human.select_panels([t for p in cls.raw.values() for t in p["by_celltype"]])

    def cli(self, *args, ok=True):
        run = subprocess.run([sys.executable, "-B", human.__file__, *args], text=True, capture_output=True)
        self.assertEqual(run.returncode, 0 if ok else 2, run.stderr)
        self.assertNotIn("Traceback", run.stderr)
        return run.stdout

    def test_inventory_and_order(self):
        expected = {"epithelial": (13, 2, 139, 71, 20), "immune": (10, 19, 211, 103, 33),
                    "stromal": (8, 2, 104, 63, 17), "endothelial": (6, 4, 76, 50, 13)}
        self.assertEqual(set(human.PANELS.values()), set(human.ASSETS.glob("human_lung_*.json")))
        listing = json.loads(self.cli("--list"))
        for group, counts in expected.items():
            panel = self.raw[group]
            self.assertEqual(panel["preset"], f"human_lung_{group}")
            self.assertEqual(panel["species"], "Homo sapiens")
            fields = "by_celltype", "subsets", "genes", "modules", "expression_only"
            self.assertEqual(tuple(len(panel[k]) for k in fields), counts)
            self.assertEqual(panel["cellclass_identity"], self.full["cellclass_identity"])
            self.assertEqual(list(panel["by_celltype"]), listing[group])
            result = json.loads(self.cli("--" + group))
            for k in ("genes", "modules", "expression_only", "by_celltype"):
                self.assertEqual(list(result[k]), list(panel[k]))
                self.assertEqual(result[k], panel[k])
            self.assertEqual(result["provenance"], panel["provenance"])
            for k, info in panel["subsets"].items():
                self.assertEqual(listing["subsets"][k], info["parent"])
            for k, v in panel["aliases"].items():
                self.assertEqual(listing["aliases"][k], v)
        self.assertEqual(len(self.full["cellclass_identity"]["panels"]), 6)
        self.assertEqual([len(self.full[k]) for k in ("celltypes", "genes", "modules", "expression_only")],
                         [37, 495, 231, 82])

    def test_each_entry_identity_members_and_sources(self):
        for raw in self.raw.values():
            sources = raw["provenance"]["sources"]
            self.assertIn(raw["cellclass_identity"]["source"], sources)
            for name in [*raw["by_celltype"], *raw["subsets"]]:
                with self.subTest(celltype=name):
                    out = human.select_panels([name])
                    entry = out["by_celltype"][name]
                    self.assertEqual(out["celltypes"], [name])
                    self.assertNotIn("subsets", out)
                    self.assertNotIn("aliases", out)
                    self.assertEqual(entry["modules"][0], entry["identity_module"])
                    identity = out["modules"][entry["identity_module"]]
                    self.assertEqual(identity["category"], "subtype" if "parent" in entry else "identity")
                    self.assertLessEqual(set(identity["genes"]), set(entry["genes"]))
                    self.assertEqual(list(entry["gene_info"]), entry["genes"])
                    self.assertTrue(entry["lineage"]["summary"] and entry["lineage"]["caution"])
                    for field in ("genes", "modules", "expression_only"):
                        self.assertEqual(entry[field], list(out[field]))
                        self.assertEqual(len(entry[field]), len(set(entry[field])))
                        if "parent" in entry:
                            self.assertLessEqual(set(entry[field]), set(raw["by_celltype"][entry["parent"]][field]))
                    for obj in (entry["lineage"], *entry["gene_info"].values()):
                        self.assertTrue(obj["sources"])
                        self.assertLessEqual(set(obj["sources"]), set(sources))
                    for single in out["expression_only"].values():
                        self.assertIn(single["genes"][0], out["genes"])

    def test_native_evidence_and_gene_sets(self):
        all_sets = {}
        for panel in self.raw.values():
            prov = panel["provenance"]
            self.assertNotIn("macrophage_orthology", prov)
            self.assertEqual(prov["gene_set_release"]["version"], "2026.2.Hs")
            curated = dict(panel["cellclass_identity"]["panels"])
            for name, item in [*panel["modules"].items(), *panel["expression_only"].items()]:
                genes = item["genes"]
                self.assertTrue(item["label"] and item["interpretation"] and item["sources"])
                self.assertLessEqual(set(item["sources"] + item.get("context_sources", [])), set(prov["sources"]))
                self.assertTrue(set(genes).isdisjoint(item["negative_context"]))
                self.assertTrue(all(g and g.strip() == g and not g.endswith(("+", "-")) for g in genes))
                self.assertEqual(len(genes), len(set(genes)))
                if name in panel["expression_only"]:
                    self.assertEqual(len(genes), 1)
                else:
                    self.assertGreaterEqual(len(genes), 2)
                self.assertFalse(name.startswith("Mac_Mm_"))
                if "collection" in item:
                    self.assertIn(item["collection"], ("H", "C5:GO:BP", "C2:CP:REACTOME"))
                    self.assertEqual(item["url"], "https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/" + name)
                    self.assertEqual(item["origin"], "official_human_msigdb")
                    all_sets[name] = genes
                else:
                    self.assertIn(item["origin"], ("curated_positive_marker_panel", "user_supplied"))
                    curated[name] = genes
            self.assertTrue(set(panel["expression_only"]).isdisjoint(panel["modules"]))
            evidence = prov["marker_evidence"]
            self.assertEqual(set(curated), set(evidence))
            for key, genes in curated.items():
                self.assertCountEqual([g for r in evidence[key] for g in r["genes"]], genes, key)
                for record in evidence[key]:
                    source = prov["sources"][record["source"]]
                    self.assertTrue(source["locator"] and source["model"])
                    if "entry" in record:
                        self.assertTrue(record["entry"].startswith("HLR1_"))
                        self.assertEqual(len(record["genes"]), len(record["ranks"]))
                        self.assertTrue(all(1 <= i <= 55 for i in record["ranks"]))
                    if "addresses" in record:
                        self.assertEqual(len(record["genes"]), len(record["addresses"]))
                        self.assertTrue(source["table_url"].startswith("https://"))
        self.assertEqual(len(all_sets), 84)
        payload = json.dumps(all_sets, sort_keys=True, separators=(",", ":")).encode()
        self.assertEqual(hashlib.sha256(payload).hexdigest(),
                         "77a19776fcefab9d554a62d8b8a731d069086a8e16826beaecb2413e6e64e24f")

    def test_validation_is_bound_to_scored_members(self):
        # Any change to the definitions requires revisiting the cohort check table.
        classes = self.full["cellclass_identity"]["panels"]
        scored = {k: m["genes"] for k, m in self.full["modules"].items()}
        payload = dict(genes=self.full["genes"], modules=scored, classes=classes)
        signature = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode())
        self.assertEqual(signature.hexdigest(), "fbdc1010d72464b0732384f6cf53a0593956125ad6bd939e67e42531879f0b9e")
        identities = {k: v["identity_module"] for p in self.raw.values()
                      for field in ("by_celltype", "subsets") for k, v in p[field].items()}
        table = human.ASSETS.parent / "references" / "human-lung-validation.tsv"
        with table.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        for row in rows:
            key = row["celltype"]
            expected = key if row["level"] == "class" else identities[key]
            self.assertEqual(row["identity"], expected)
            self.assertIn(expected, {*classes, *scored})
            self.assertTrue(0 <= float(row["q25"]) <= float(row["median_auc"]) <= float(row["q75"]) <= 1)
            self.assertGreaterEqual(min(int(row[k]) for k in ("positive", "comparison")), 3 * int(row["units"]))
        for level, count in (("class", 6), ("base", 30), ("subset", 9), ("label_check", 4)):
            self.assertEqual(len({r["celltype"] for r in rows if r["level"] == level}), count)

    def test_mixed_classes_and_release_counts(self):
        for size in range(2, len(self.raw)+1):
            for groups in combinations(self.raw, size):
                with self.subTest(groups=groups):
                    panels = [self.raw[k] for k in groups]
                    combined = human.select_panels([n for p in panels for n in p["by_celltype"]])
                    self.assertEqual(combined["preset"], "human_lung")
                    self.assertEqual(combined["components"], [p["preset"] for p in panels])
                    prov = combined["provenance"]
                    self.assertEqual(list(prov["by_component"]), combined["components"])
                    for p in panels:
                        self.assertEqual(prov["by_component"][p["preset"]],
                                         {k: v for k, v in p["provenance"].items() if k != "sources"})
                    for field in ("genes", "modules", "expression_only"):
                        ids = dict.fromkeys(i for p in panels for i in p[field])
                        self.assertEqual(list(combined[field]), list(ids))
                    for k, rec in prov["gene_set_release"]["verified_releases"].items():
                        n = sum(v.get("collection") == k.upper().replace(".", ":")
                                for v in combined["modules"].values())
                        self.assertEqual(rec["n_verified"], n)

    def test_exports_aliases_and_conflict_checks(self):
        types = ["AT2", "Club_secretory", "TRB_secretory", "AM", "DC", "VSMC", "aCap", "gCap"]
        full = json.loads(self.cli(*types))
        self.assertEqual(full["celltypes"], ["AT2", "Club", "TRB_secretory", "AM", "Dendritic_cell",
                                            "Vascular_smooth_muscle", "Aerocyte_capillary_EC", "General_capillary_EC"])
        self.assertEqual(list(full["by_celltype"]), full["celltypes"])
        sets = json.loads(self.cli(*types, "--format", "modules"))
        self.assertEqual(sets, {k: v["genes"] for k, v in full["modules"].items()})
        self.assertEqual(list(sets), list(full["modules"]))
        rows = [r.split("\t") for r in self.cli(*types, "--format", "gmt").splitlines()]
        self.assertEqual(rows, [[k, v["label"], *v["genes"]] for k, v in full["modules"].items()])
        self.assertNotIn("Mac_Hs_M08", sets)
        self.assertNotIn("SMC_airway", sets)
        self.assertEqual(json.loads(self.cli("--epithelial", "--immune", "--stromal", "--endothelial")), self.full)
        for args in [("aCap", "CAP2"), ("Club", "Club_secretory"), ("--immune", "--immune"),
                     ("--epithelial", "AM"), ("--list", "--endothelial"), ("DC1",), ("Mac_Mm_M08",)]:
            self.cli(*args, ok=False)
        with self.assertRaises(ValueError):
            _combine([self.raw["immune"], json.loads(mouse.IMMUNE_PRESET.read_text(encoding="utf-8"))])
        changed = copy.deepcopy(self.raw["immune"])
        changed["modules"]["IEG"]["genes"].append("INVALID")
        with self.assertRaises(ValueError):
            _combine([changed, self.raw["epithelial"]])


if __name__ == "__main__":
    unittest.main()
