# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp>=1.12,<2", "openpyxl>=3.1,<4", "pypdfium2>=4.30,<6", "Pillow>=10"]
# ///
"""Offline regression tests for the bundled model helper and literature viewers."""

import io
import json
import os
from contextlib import redirect_stdout
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import MagicMock, patch
from urllib.request import urlopen

import openpyxl

READING = Path(__file__).resolve().parents[1] / "skills" / "04-paper-reading"
sys.path[:0] = [
    str(READING / "curated-dataset-viewer" / "viewer"),
    str(READING / "citation-checker" / "scripts"),
]
import codex_model
from server import Service, main, result_arguments
from web import export_file


class ModelTest(unittest.TestCase):
    def test_inherited_model_cache_key_can_be_used_for_inference(self):
        captured = []

        def child(args, **kwargs):
            captured.extend(args)
            Path(args[args.index("-o") + 1]).write_text('{"ok":true}')
            return MagicMock(returncode=0)

        with (
            patch.object(
                codex_model, "_config", return_value={"model": "my-codex-model"}
            ),
            patch.object(codex_model.subprocess, "Popen", side_effect=child),
        ):
            model = codex_model.cache_model("inherit")
            self.assertEqual(
                json.loads(codex_model.generate("sensitive paper text", model)),
                {"ok": True},
            )
        self.assertEqual(captured[captured.index("--model") + 1], "my-codex-model")
        self.assertNotIn("sensitive paper text", captured)
        self.assertEqual(captured[-1], "-")


class ViewerTest(unittest.TestCase):
    def setUp(self):
        self.tmp = self.enterContext(TemporaryDirectory())
        self.root = Path(self.tmp)
        self.enterContext(
            patch.dict(os.environ, PLUGIN_DATA=str(self.root / "plugin-data"))
        )
        self.service = Service("dataset")
        self.addCleanup(self.service.browser.close)
        self.output = self.root / "output.json"

    def open(self, name="output.json"):
        return self.service.execute(
            "open_run", {"artifactDir": self.tmp, "dataFile": name}
        )["runId"]

    def test_standalone_input_uses_sibling_evidence(self):
        extraction = self.root / "extraction.json"
        extraction.write_text('{"references":[]}')
        for name in ("verification.json", "fact_check.json", "manuscript.md"):
            (self.root / name).touch()
        self.assertEqual(result_arguments("citations", extraction), {
            "artifactDir": self.tmp, "extractionPath": "extraction.json",
            "verificationPath": "verification.json", "factCheckPath": "fact_check.json",
            "manuscriptPath": "manuscript.md",
        })
        (self.root / "manuscript.pdf").touch()
        self.assertNotIn("manuscriptPath", result_arguments("citations", extraction))
        self.assertEqual(result_arguments("dataset", extraction), {
            "artifactDir": self.tmp, "dataFile": "extraction.json",
        })
        with self.assertRaisesRegex(ValueError, "does not exist"):
            result_arguments("dataset", self.root / "missing.json")

    def test_standalone_command_prints_a_live_browser_url(self):
        self.output.write_text('[{"quantity": 11}]')
        config = self.root / "settings.json"
        config.write_text(json.dumps({"artifactDir": self.tmp, "dataFile": self.output.name}))
        for option, path in [("--open", self.output), ("--open-config", config)]:
            with self.subTest(option=option):
                output = io.StringIO()

                def inspect():
                    url = output.getvalue().strip()
                    self.assertTrue(url.startswith("http://127.0.0.1:"))
                    with urlopen(url + "state", timeout=5) as response:
                        self.assertEqual(json.load(response)["tables"][0]["rows"], [{"quantity": 11}])

                with patch.object(sys, "argv", ["server.py", "dataset", option, str(path)]), \
                        patch("server.Event") as event, redirect_stdout(output):
                    event.return_value.wait.side_effect = inspect
                    main()
                    event.return_value.wait.assert_called_once()

    def test_pending_outputs_and_explicit_reload(self):
        rid = self.open()

        def records():
            return self.service.get_run(rid).snapshot()["tables"][0]["rows"]

        self.assertEqual(records(), [])
        self.output.write_text('[{"value":1}]')
        stamp = self.output.stat()
        self.assertEqual(records(), [{"value": 1}])
        self.output.write_text('[{"value":2}]')
        os.utime(self.output, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        self.service.execute("update_run", {"runId": rid, "reload": True})
        self.assertEqual(records(), [{"value": 2}])

    def test_isolation_invalid_updates_and_closed_runs(self):
        one, two = self.open(), self.open("second.json")
        with self.assertRaises(ValueError):
            self.service.execute("get_state", {})
        with self.assertRaises(ValueError):
            self.service.execute(
                "update_run", {"runId": one, "dataFile": "../outside.json"}
            )
        self.assertEqual(self.service.get_run(one).config["dataFile"], "output.json")
        self.service.execute("set_view", {"runId": two, "search": "other"})
        self.assertEqual(self.service.get_run(one).view["search"], "")
        self.service.execute("clear_run", {"runId": two})
        with self.assertRaises(ValueError):
            self.service.get_run(two)

    def test_verifier_absolute_sources_and_exports(self):
        note = self.root / "source.txt"
        note.write_text("Measurements")
        rows = [
            {"quantity": 3, "comment": "=1+1", "provenance": {"file_path": str(note)}}
        ]
        self.output.write_text(json.dumps({"status": "completed", "answer": rows}))
        run = self.service.get_run(self.open())
        source = run.snapshot()["files"][str(note)]
        self.assertEqual(source["file"], "source.txt")
        self.assertEqual(run.source_path(source["id"]), note)
        self.assertIsNone(run.source(str(self.root.parent / "other.txt")))
        self.assertIsNone(run.source("../other.txt"))
        options = {
            "table": "output.json",
            "columns": ["quantity", "comment"],
            "indices": [0],
            "format": "xlsx",
        }
        file, _, _ = export_file(run, options)
        book = openpyxl.load_workbook(io.BytesIO(file))
        self.assertEqual(book.active["A2"].value, 3)
        self.assertEqual(book.active["B2"].data_type, "s")
        book.close()

    def test_review_marks_follow_finding_and_manuscript(self):
        audit = Service("citations")
        self.addCleanup(audit.browser.close)
        data = {"references": [{"id": "ref-1", "title": "A paper"}]}
        self.output.write_text(json.dumps(data))
        rid = audit.execute(
            "load_audit", {"artifactDir": self.tmp, "extractionPath": "output.json"}
        )["runId"]
        run = audit.get_run(rid)
        key = run.snapshot()["references"][0]["key"]
        run.review(key, True)
        self.assertEqual(
            audit.execute("get_state", {"runId": rid})["state"]["reviewedItems"][
                "references"
            ],
            ["ref-1"],
        )
        self.output.write_text(
            json.dumps({"references": [{"id": "ref-1", "title": "Another study"}]})
        )
        self.assertEqual(run.snapshot()["reviewed"], [])


if __name__ == "__main__":
    unittest.main()
