import json
from pathlib import Path
import subprocess
import sys
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "lookup.py"


def lookup(*args):
    output = subprocess.check_output([sys.executable, "-I", str(SCRIPT), *args])
    return json.loads(output)


class LookupTest(unittest.TestCase):
    def test_at2_process_keeps_original_and_correction_together(self):
        hits = lookup("module", "表活", "--celltype", "AT2")["modules"]
        self.assertIn("EPI_004", {row["module_id"] for row in hits})
        module, = lookup("module", "EPI_004", "--celltype", "AT2")["modules"]
        member, = module["members"]
        self.assertEqual((member["human_symbol"], member["mouse_symbols"], member["role"]),
                         ("LPCAT1", "Lpcat1", "core"))
        sources = {row["source_id"]: row for row in module["sources"]}
        correction = sources["PMID:20407208"]["correction_record_ids"]
        self.assertEqual(sources[correction]["source_type"], "published_correction")
        self.assertIn("UNI_P14", {row["related_module_id"] for row in module["relationships"]})

    def test_ambiguous_human_name_can_be_resolved_by_stable_id(self):
        hit = lookup("gene", "TAZ", "--species", "human")
        self.assertEqual(hit["resolution"], "ambiguous")
        self.assertFalse(hit["modules"])
        matches = {r["human_symbol"]: r for r in hit["candidates"]}
        self.assertEqual(set(matches), {"TAFAZZIN", "WWTR1"})
        self.assertIn("previous_symbols", matches["TAFAZZIN"]["matched_fields"])
        self.assertIn("alias_symbols", matches["WWTR1"]["matched_fields"])
        for symbol, match in matches.items():
            resolved = lookup("gene", match["hgnc_id"], "--species", "human")
            self.assertEqual(resolved["resolution"], "resolved")
            self.assertEqual({r["human_symbol"] for r in resolved["candidates"]}, {symbol})

    def test_orthology_preserves_expansion_low_support_and_many_to_one(self):
        scd, = lookup("gene", "SCD", "--species", "human")["candidates"]
        self.assertEqual(set(scd["mouse_symbols"].split(";")), {"Scd1", "Scd2", "Scd3", "Scd4"})
        scd5, = lookup("gene", "SCD5", "--species", "human")["candidates"]
        self.assertEqual((scd5["mouse_symbols"], scd5["mouse_mapping_status"]),
                         ("", "unmapped_or_low_support"))
        self.assertEqual(lookup("gene", "Gm8091", "--species", "mouse")["resolution"], "no_match")
        hit = lookup("gene", "Glud1", "--species", "mouse")
        self.assertEqual(hit["resolution"], "resolved")
        self.assertEqual({r["human_symbol"] for r in hit["candidates"]}, {"GLUD1", "GLUD2"})
        self.assertEqual({r["human_symbol"] for m in hit["modules"] for r in m["matched_members"]},
                         {"GLUD1", "GLUD2"})

    def test_cell_candidates_use_only_indexed_parents(self):
        self.assertFalse(lookup("cell", "T_cell")["modules"])
        self.assertEqual(len(lookup("cell", "T_cell", "--include-general")["modules"]), 232)
        hit = lookup("cell", "Alveolar_macrophage")
        self.assertEqual(hit["cell"]["parent_candidate_terms"], "Macrophage")
        context = {r["module_id"]: r["cell_context"] for r in hit["modules"]}
        self.assertEqual(context["IMM_007"], "class_context")
        hits = lookup("gene", "Lpcat1", "--species", "mouse", "--celltype", "T_cell")
        self.assertEqual({m["module_id"] for m in hits["modules"]}, {"UNI_P14"})

    def test_response_regulator_has_its_own_gene_role(self):
        hits = lookup("gene", "NFE2L2", "--species", "human")["modules"]
        response = next(row for row in hits if row["module_id"] == "RESP_001")
        self.assertEqual(response["scoring_role"], "transcriptional_response")
        self.assertNotIn("NFE2L2", response["gene_set_human"].split(";"))
        member, = response["matched_members"]
        self.assertEqual(member["role"], "response_regulator_annotation")


if __name__ == "__main__":
    unittest.main()
