"""Offline tests of the Cubox release mirror using a temporary destination."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import sync_cubox as cubox


def skill(number):
    return f"---\nname: cubox\nversion: {number}\n---\n\n# Test skill\n".encode()


class CuboxSyncTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dest = Path(tmp.name) / "cubox"
        self.release = {"tag_name": "v1.0.9", "prerelease": False, "draft": False}
        self.sha = "1" * 40
        self.blobs = {f"skills/cubox/{name}": b"reference" for name in cubox.FILES}
        self.blobs["LICENSE"] = (cubox.DEST / "LICENSE").read_bytes()
        self.blobs["skills/cubox/SKILL.md"] = skill("1.0.8")
        self.tree = [
            dict(path=path, type="blob", mode="100644", sha=path, size=len(data))
            for path, data in self.blobs.items()
        ]
        api = patch.object(cubox, "api", side_effect=self.request)
        self.api = api.start()
        self.addCleanup(api.stop)
        cubox.sync(self.dest)
        self.before = self.contents()
        self.release["tag_name"] = "v1.0.10"
        self.sha = "2" * 40
        self.blobs["skills/cubox/SKILL.md"] = skill("1.0.10")

    def request(self, path, media="json"):
        if path == "releases/latest":
            return json.dumps(self.release).encode()
        if path == "commits/refs/tags/" + self.release["tag_name"]:
            return self.sha.encode()
        if path == f"git/trees/{self.sha}?recursive=1":
            return json.dumps({"tree": self.tree, "truncated": False}).encode()
        self.assertTrue(path.startswith("git/blobs/"))
        return self.blobs[path.removeprefix("git/blobs/")]

    def contents(self):
        return {p.relative_to(self.dest).as_posix(): p.read_bytes()
                for p in self.dest.rglob("*") if p.is_file()}

    def assert_rejected(self):
        with self.assertRaises(ValueError):
            cubox.sync(self.dest)
        self.assertEqual(self.before, self.contents())

    def test_upgrade_and_repeat(self):
        self.assertIn(b"v1.0.9", self.before["SOURCE.md"])
        self.assertIn(b"1.0.8", self.before["SOURCE.md"])
        cubox.sync(self.dest)
        updated = self.contents()
        self.assertEqual(updated["SKILL.md"], skill("1.0.10"))
        self.assertIn(self.sha.encode(), updated["SOURCE.md"])
        self.api.reset_mock()
        cubox.sync(self.dest)
        self.assertEqual(self.api.call_count, 2)
        self.assertEqual(updated, self.contents())

    def test_unstable_downgraded_or_retargeted_release(self):
        for change in ({"draft": True}, {"prerelease": True}, {"tag_name": "v1.1.0-rc1"},
                       {"tag_name": "v1.0.7"}, {"tag_name": "v1.0.9"}):
            with self.subTest(change=change), patch.dict(self.release, change):
                self.assert_rejected()

    def test_license_and_skill_checks(self):
        for replacing in ({"LICENSE": b"changed"},
                          {"skills/cubox/SKILL.md": skill("1.0.7")},
                          {"skills/cubox/SKILL.md": skill("1.0.11")},
                          {"skills/cubox/SKILL.md": b"invalid"}):
            with self.subTest(replacing=replacing), patch.dict(self.blobs, replacing):
                self.assert_rejected()

    def test_extra_missing_or_symlinked_file(self):
        self.tree.append({"path": "skills/cubox/new.sh", "type": "blob"})
        self.assert_rejected()
        self.tree.pop()
        self.tree[0]["mode"] = "120000"
        self.assert_rejected()
        self.tree.pop(0)
        self.assert_rejected()
