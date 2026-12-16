"""Exercise the upload CLI against simulated rclone responses, without Drive access."""

import contextlib
import hashlib
import io
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


SCRIPT = Path(__file__).resolve().parents[1] / "skills/08-utilities/gdrive-upload/scripts/upload.py"


class DriveUploadTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.source = Path(tmp.name) / "表达 [1].rds"
        self.source.write_bytes(b"abc")
        self.output = self.source.with_suffix(".json")
        self.project = dict(Name="project", ID="target", IsDir=True)
        self.file = dict(Name=self.source.name, ID="new", IsDir=False, Size=3,
                         Hashes={"MD5": hashlib.md5(b"abc", usedforsecurity=False).hexdigest()})
        self.folders = {None: [dict(Name="data", ID="data-id", IsDir=True)],
                        "data-id": [self.project], "target": []}
        self.writes = []

    def rclone(self, args, **kwargs):
        self.assertEqual(args[0], "rclone")
        self.assertTrue(kwargs["check"])
        if args[1] == "listremotes":
            return subprocess.CompletedProcess(args, 0, stdout="gdrive: drive\n")
        flag = "--drive-root-folder-id"
        parent = args[args.index(flag) + 1] if flag in args else None
        if args[1] == "lsjson":
            return subprocess.CompletedProcess(args, 0, stdout=json.dumps(self.folders[parent]))
        self.assertEqual(args[1], "copyto")
        self.assertEqual(args[2:4], [str(self.source.resolve()), "gdrive:" + self.source.name])
        self.assertEqual(parent, "target")
        self.assertIn("--ignore-existing", args)
        self.writes.append(args)
        self.folders[parent].append(self.file)
        return subprocess.CompletedProcess(args, 0)

    def invoke(self, action="upload", expected="target", fails=False):
        argv = [str(SCRIPT), action, str(self.source), "data/project", "--folder-id", expected,
                "--output", str(self.output)]
        with patch.object(sys, "argv", argv), patch("subprocess.run", self.rclone), \
                contextlib.redirect_stdout(io.StringIO()):
            if fails:
                with self.assertRaises(SystemExit) as exc:
                    runpy.run_path(str(SCRIPT), run_name="__main__")
                self.assertNotEqual(exc.exception.code, 0)
            else:
                runpy.run_path(str(SCRIPT), run_name="__main__")
        return json.loads(self.output.read_text())

    def test_upload_readback_and_idempotence(self):
        receipt = self.invoke()
        self.assertEqual(receipt["status"], "verified_after_copy")
        self.assertEqual(receipt["file_id"], "new")
        self.assertFalse(receipt["sha256_verified"])
        self.output.unlink()
        self.file["Hashes"]["SHA-256"] = hashlib.sha256(b"abc").hexdigest()
        receipt = self.invoke()
        self.assertTrue(receipt["sha256_verified"])
        self.assertEqual(receipt["status"], "already_identical")
        self.assertEqual(len(self.writes), 1)

    def test_check_missing_is_read_only(self):
        self.assertEqual(self.invoke("check")["status"], "absent")
        self.assertFalse(self.writes)

    def test_wrong_folder_id(self):
        self.assertEqual(self.invoke(expected="another", fails=True)["status"], "error")
        self.assertFalse(self.writes)

    def test_ambiguous_folder(self):
        self.folders["data-id"].append(dict(self.project, ID="other"))
        self.invoke(fails=True)
        self.assertFalse(self.writes)

    def test_existing_different_content(self):
        self.folders["target"].append(dict(self.file, Hashes={"md5": "different"}))
        self.invoke(fails=True)
        self.assertFalse(self.writes)

    def test_ambiguous_filename(self):
        self.folders["target"].extend([self.file, dict(self.file, ID="other")])
        self.invoke(fails=True)
        self.assertFalse(self.writes)

    def test_failed_readback_is_not_retried(self):
        self.file["Hashes"]["SHA-256"] = "mismatch"
        self.assertEqual(self.invoke(fails=True)["status"], "error")
        self.assertEqual(len(self.writes), 1)
