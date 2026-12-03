import hashlib
import json
import unittest

from select_mouse_lung_panels import PRESET, select_panels


class MouseLungPanels(unittest.TestCase):
    def test_all_e96_members_and_order(self):
        # This digest was independently computed from E96's gene, panel and member TSVs.
        source = json.loads(PRESET.read_text())
        evidence = {}
        for name, entry in source["by_celltype"].items():
            genes = [[g, entry["gene_info"][g]["group"], entry["gene_info"][g]["sources"]] for g in entry["genes"]]
            evidence[name] = {"genes": genes}
            for kind in ("modules", "expression_only"):
                records = []
                for signal in entry[kind]:
                    spec = source[kind][signal]
                    records.append([signal, spec["genes"], spec["e96_matched_genes"], spec["e96_missing_genes"],
                                    spec["e96_symbol_mapping"], spec["negative_context"], spec["sources"], spec["label"],
                                    spec["origin"], spec["tier"], spec["category"], spec["interpretation"]])
                    self.assertTrue(set(spec["sources"]) <= source["provenance"]["sources"].keys())
                evidence[name][kind] = records
            self.assertIn(entry["identity_module"], entry["modules"])
        encoded = json.dumps(evidence, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
        self.assertEqual(hashlib.sha256(encoded).hexdigest(), "9ef95744873e9afb18f8d520cb370f4c878f6467326803f40e1becbb4cafa531")
        resolved = select_panels(list(evidence))
        self.assertEqual((len(resolved["genes"]), len(resolved["modules"]), len(resolved["expression_only"])), (98, 45, 6))
        self.assertEqual(len(resolved["cellclass_identity"]["panels"]), 7)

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
