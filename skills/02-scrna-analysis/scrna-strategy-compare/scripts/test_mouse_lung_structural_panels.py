"""Structural mouse lung panels and the shared selector contract."""
import copy
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import unittest

from select_mouse_lung_panels import PANELS, PRESET, _combine, select_panels


class StructuralPanels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = {k: json.loads(path.read_text(encoding="utf-8")) for k, path in PANELS.items()}

    def cli(self, *args, valid=True):
        cmd = [sys.executable, "-B", str(Path(__file__).with_name("select_mouse_lung_panels.py")), *args]
        run = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(run.returncode == 0, valid, run.stderr)
        self.assertNotIn("Traceback", run.stderr)
        return run.stdout

    def test_legacy_mouse_access(self):
        self.assertEqual(PRESET, PANELS["epithelial"])
        self.assertEqual(PRESET.read_bytes(), PRESET.with_name("mouse_lung.json").read_bytes())
        legacy = select_panels(["AT2", "AM"])
        for key in ("related_pmids", "symbol_notes", "review_date", "symbol_reference"):
            self.assertEqual(legacy["provenance"][key], self.raw["immune"]["provenance"][key])

    def test_preset_names_and_class_exports(self):
        expected = {
            "stromal": ["Alveolar_fibroblast", "Adventitial_fibroblast", "Myofibroblast",
                        "Pericyte", "Smooth_muscle", "Mesothelial"],
            "endothelial": ["Arterial_EC", "Venous_EC", "Aerocyte_capillary_EC",
                            "General_capillary_EC", "Lymphatic_EC"],
        }
        listing = json.loads(self.cli("--list"))
        for key, panel in self.raw.items():
            self.assertEqual(panel["preset"], "mouse_lung_" + key)
            self.assertEqual(PANELS[key].name, panel["preset"] + ".json")
            self.assertEqual(listing[key], list(panel["by_celltype"]))
            self.assertEqual(panel["cellclass_identity"], self.raw["epithelial"]["cellclass_identity"])
            full = json.loads(self.cli("--" + key))
            self.assertEqual(full, select_panels(listing[key]))
            self.assertEqual(full["provenance"], panel["provenance"])
            for field in ("genes", "modules", "expression_only"):
                self.assertEqual(list(full[field]), list(panel[field]))
        for key, names in expected.items():
            self.assertEqual(listing[key], names)
        self.assertEqual((len(self.raw["stromal"]["subsets"]), len(self.raw["endothelial"]["subsets"])), (5, 2))
        for name, target in listing["aliases"].items():
            self.assertEqual(select_panels([name]), select_panels([target]))
            with self.assertRaises(ValueError):
                select_panels([name, target])
        self.assertEqual(listing["subsets"]["Vascular_smooth_muscle"], "Smooth_muscle")
        self.assertEqual(listing["subsets"]["Systemic_venous_EC"], "Venous_EC")

    def test_source_closure_and_parent_projections(self):
        for group in ("stromal", "endothelial"):
            d = self.raw[group]
            src = d["provenance"]["sources"]
            for k in d["provenance"]["context_sources"]:
                self.assertIn(k, src)
            self.assertEqual(len(d["cellclass_identity"]["panels"]), 7)
            self.assertTrue(set(d["modules"]).isdisjoint(d["expression_only"]))
            for name in [*d["by_celltype"], *d["subsets"]]:
                selected = select_panels([name])
                entry = selected["by_celltype"][name]
                self.assertNotIn("subsets", selected)
                self.assertNotIn("aliases", selected)
                self.assertTrue(entry["lineage"]["summary"] and entry["lineage"]["caution"])
                self.assertEqual(entry["genes"], list(entry["gene_info"]))
                ident = selected["modules"][entry["identity_module"]]
                self.assertIn(ident["category"], ("identity", "subtype"))
                self.assertLessEqual(set(ident["genes"]), set(entry["genes"]))
                for field in ("genes", "modules", "expression_only"):
                    self.assertEqual(entry[field], list(selected[field]))
                    self.assertEqual(len(entry[field]), len(set(entry[field])))
                    if "parent" in entry:
                        self.assertLessEqual(set(entry[field]), set(d["by_celltype"][entry["parent"]][field]))
                for obj in [entry["lineage"], *entry["gene_info"].values(), *selected["modules"].values(),
                            *selected["expression_only"].values()]:
                    self.assertTrue(obj["sources"])
                    for ref in obj["sources"] + obj.get("context_sources", []):
                        item = src[ref]
                        self.assertTrue(item["model"] and item["locator"] and item["url"].startswith("https://"))
                for item in selected["expression_only"].values():
                    self.assertEqual(len(item["genes"]), 1)
                    self.assertIn(item["genes"][0], entry["genes"])

    def test_exports_and_official_membership(self):
        hashes = {"stromal": "acada2ec28203a062da7e0e5caf99312ee57fafc06e803c0871e0aabaac02290",
                  "endothelial": "e754eba13212903682af39057d434371bfbd573ab8f260d9999b0421047de2d3"}
        for group, expected in hashes.items():
            d = self.raw[group]
            modules = json.loads(self.cli("--" + group, "--format", "modules"))
            gmt = [line.split("\t") for line in self.cli("--" + group, "--format", "gmt").splitlines()]
            self.assertEqual(list(modules), [r[0] for r in gmt])
            self.assertEqual(modules, {r[0]: r[2:] for r in gmt})
            for k, item in d["modules"].items():
                genes = item["genes"]
                self.assertEqual(modules[k], genes)
                self.assertTrue(item["interpretation"] and item["label"])
                self.assertTrue(2 <= len(genes) == len(set(genes)))
                self.assertTrue(set(genes).isdisjoint(item["negative_context"]))
                self.assertFalse(any(g.endswith(("+", "-")) or g.strip() != g for g in genes))
            official = {k: m["genes"] for k, m in d["modules"].items() if m["origin"].startswith("official")}
            self.assertEqual(len(official), 37)
            payload = json.dumps(official, sort_keys=True, separators=(",", ":")).encode()
            self.assertEqual(hashlib.sha256(payload).hexdigest(), expected)
            self.assertEqual(d["provenance"]["gene_set_release"]["version"], "2026.1.Mm")

    def test_subtypes_and_states(self):
        self.assertIn("SMC_airway", select_panels(["Smooth_muscle"])["modules"])
        self.assertNotIn("SMC_vascular", select_panels(["ASMC"])["modules"])
        systemic = select_panels(["Systemic_venous_EC"])
        self.assertNotIn("EC_pulmonary_venous", systemic["modules"])
        self.assertEqual(systemic["by_celltype"]["Systemic_venous_EC"]["identity_module"], "EC_systemic_venous")
        self.assertIn("EC_sCap_like", systemic["modules"])
        self.assertEqual(systemic["modules"]["EC_systemic_context"]["category"], "type_state")
        for name, identity in (("CAP1", "EC_gCap"), ("aCap", "EC_aCap"), ("LEC", "EC_lymphatic"),
                               ("VSMC", "SMC_vascular"), ("SCMF", "MyoF_septal")):
            spec = next(iter(select_panels([name])["by_celltype"].values()))
            self.assertEqual(spec["identity_module"], identity)
        for name in ("Fib_Cthrc1", "EC_iCAP_like", "EC_EndMT_like", "EC_LEC_valve"):
            with self.assertRaises(ValueError):
                select_panels([name])

    def test_mixed_provenance_by_component(self):
        scoped = {"review_date", "curation", "symbol_reference", "review_scope", "symbol_notes"}
        for size in range(2, len(self.raw) + 1):
            for groups in combinations(self.raw, size):
                with self.subTest(groups=groups):
                    panels = [self.raw[g] for g in groups]
                    mixed = select_panels([next(iter(p["by_celltype"])) for p in panels])
                    self.assertEqual(mixed["preset"], "mouse_lung")
                    self.assertEqual(mixed["components"], [p["preset"] for p in panels])
                    prov = mixed["provenance"]
                    for key in scoped:
                        values = [p["provenance"][key] for p in panels if key in p["provenance"]]
                        if values and all(v == values[0] for v in values):
                            self.assertEqual(prov[key], values[0])
                        else:
                            self.assertNotIn(key, prov)
                    self.assertEqual(list(prov["by_component"]), mixed["components"])
                    for panel in panels:
                        expected = {k: v for k, v in panel["provenance"].items() if k != "sources"}
                        self.assertEqual(prov["by_component"][panel["preset"]], expected)
                    for field in ("sources", "related_pmids"):
                        combined = {}
                        for panel in panels:
                            combined.update(panel["provenance"].get(field, {}))
                        self.assertEqual(prov[field], combined)

    def test_mixed_selection_and_conflicts(self):
        mixed = select_panels(["aCap", "AM", "AT2", "VSMC"])
        self.assertEqual(mixed["celltypes"], ["Aerocyte_capillary_EC", "AM", "AT2", "Vascular_smooth_muscle"])
        self.assertEqual(mixed["components"], list(mixed["provenance"]["by_component"]))
        self.assertEqual(len(mixed["components"]), 4)
        self.assertEqual(mixed["genes"].count("Car4"), 1)
        for key in ("EC_aCap", "AM_mature", "AT2_surfactant", "SMC_vascular"):
            self.assertIn(key, mixed["modules"])
        all_classes = json.loads(self.cli("--stromal", "--endothelial", "--epithelial", "--immune"))
        fields = ("celltypes", "genes", "modules", "expression_only")
        self.assertEqual([len(all_classes[k]) for k in fields], [29, 540, 270, 72])
        for m in all_classes["modules"].values():
            self.assertLessEqual(set(m["sources"] + m.get("context_sources", [])), set(all_classes["provenance"]["sources"]))
        rel = all_classes["provenance"]["gene_set_release"]
        self.assertTrue(rel["attribution"] and rel["license_url"])
        n = sum(r["n_verified"] for r in rel["verified_releases"].values())
        self.assertEqual(n, sum(m["origin"].startswith("official") for m in all_classes["modules"].values()))
        edited = copy.deepcopy(self.raw["stromal"])
        edited["modules"]["IEG"]["genes"].append("Acta2")
        with self.assertRaises(ValueError):
            _combine([edited, self.raw["immune"]])
        for args in (("--stromal", "--stromal"), ("--endothelial", "ASMC"), ("--list", "--stromal"),
                     ("CAP1", "gCap"), ("AM", "Unknown_EC")):
            self.cli(*args, valid=False)


if __name__ == "__main__":
    unittest.main()
