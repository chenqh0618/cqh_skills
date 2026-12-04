import hashlib
import json
import unittest

from select_mouse_lung_panels import PRESET, select_panels


class MouseLungPanels(unittest.TestCase):
    def test_panel_definitions_and_order(self):
        preset = json.loads(PRESET.read_text(encoding="utf-8"))
        # Lists of pairs capture display order as well as IDs, members and source assignments.
        definitions = {
            "genes": preset["genes"],
            "by_celltype": list(preset["by_celltype"].items()),
            "modules": list(preset["modules"].items()),
            "expression_only": list(preset["expression_only"].items()),
            "cellclass": list(preset["cellclass_identity"]["panels"].items()),
        }
        encoded = json.dumps(definitions, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
        self.assertEqual(hashlib.sha256(encoded).hexdigest(),
                         "8bbc58d867bfd9a49d795cf2496287d8b936cb2c32a6bdb6e6d757d97fd03944")
        resolved = select_panels(list(preset["by_celltype"]))
        self.assertEqual((len(resolved["genes"]), len(resolved["modules"]), len(resolved["expression_only"])), (98, 45, 6))
        self.assertEqual(len(resolved["cellclass_identity"]["panels"]), 7)

    def test_sources_resolve_within_the_preset(self):
        preset = json.loads(PRESET.read_text(encoding="utf-8"))
        sources = preset["provenance"]["sources"]
        for kind in ("modules", "expression_only"):
            for signal_id, definition in preset[kind].items():
                self.assertFalse(set(definition["sources"]).difference(sources), signal_id)
        for entry in preset["by_celltype"].values():
            self.assertIn(entry["identity_module"], entry["modules"])
            for gene in entry["genes"]:
                self.assertFalse(set(entry["gene_info"][gene]["sources"]).difference(sources), gene)
        identity_source = sources[preset["cellclass_identity"]["source"]]
        self.assertEqual(identity_source["origin"], "skill_curated_marker_panel")

    def test_reference_template_leaves_preset_open(self):
        template = json.loads(PRESET.with_name("reference_config.json").read_text(encoding="utf-8"))
        self.assertIsNone(template["panels"]["preset"])
        self.assertIsNone(template["input"]["species"])
        self.assertIsNone(template["input"]["tissue"])

    def test_selected_types(self):
        at2 = select_panels(["AT2"])
        self.assertEqual((len(at2["genes"]), len(at2["modules"])), (29, 21))
        self.assertIn("Lyz1", at2["genes"])
        self.assertNotIn("Lyz1_AT2", at2["modules"])
        self.assertTrue(set(at2["modules"]["PATS"]["genes"]).isdisjoint(at2["modules"]["ADI"]["genes"]))
        mixed = select_panels(["AT2", "Club"])
        self.assertEqual(list(mixed["by_celltype"]), ["AT2", "Club"])
        self.assertIn("Club_secretory", mixed["modules"])
        self.assertNotIn("Basal_core", mixed["modules"])
        self.assertEqual(mixed["genes"].count("Ager"), 1)
        for bad in ([], ["AT2", "AT2"], ["unknown"]):
            with self.assertRaises(ValueError):
                select_panels(bad)


if __name__ == "__main__":
    unittest.main()
