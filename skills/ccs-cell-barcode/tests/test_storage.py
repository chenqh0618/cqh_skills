"""Ownership, locks, free-space limits and interrupted cleanup."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from run_storage import (OWNER, check_root, check_space, clean_scratch, open_run,
                         output_lock, start_scratch, work_path)


class StorageTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        self.root = base / "ssd"
        self.root.mkdir()
        self.out = base / "out"
        self.cfg = {"output_dir": str(self.out), "scratch_root": str(self.root),
                    "execution": {"ssd_reserve_bytes": 100}}
        self.work = work_path(self.cfg)
        self.out.mkdir()
        self.run = open_run(self.cfg, "signature", {}, False)
        env = patch.dict(os.environ)
        env.start()
        self.addCleanup(env.stop)

    def test_lock_and_low_space(self):
        with output_lock(self.out):
            with self.assertRaisesRegex(ValueError, "in use"), output_lock(self.out):
                pass
        with patch("run_storage.shutil.disk_usage") as usage:
            usage.return_value.free = 110
            with self.assertRaisesRegex(OSError, "Insufficient"):
                check_space(self.cfg, 11)
            self.assertEqual(check_space(self.cfg, 10), 110)
        with self.assertRaisesRegex(ValueError, "disjoint"):
            check_root({**self.cfg, "scratch_root": str(self.out)})

    def test_foreign_directory_and_symlink_refused(self):
        self.work.mkdir()
        sentinel = self.work / "other-data"
        sentinel.write_text("untouched")
        for operation in (start_scratch, clean_scratch):
            with self.assertRaisesRegex(ValueError, "belong"):
                operation(self.cfg, self.run)
        other = self.root / "other"
        self.work.rename(other)
        self.work.symlink_to(other, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "symlink"):
            clean_scratch(self.cfg, self.run)
        self.assertEqual((other / sentinel.name).read_text(), "untouched")

    def test_interrupted_cleanup_retries_with_owner_marker(self):
        start_scratch(self.cfg, self.run)
        (self.work / "chunk").mkdir()
        neighbor = self.root / "another-run"
        neighbor.mkdir()
        (neighbor / "keep").touch()
        (self.work / "link").symlink_to(neighbor, target_is_directory=True)
        with patch("run_storage.shutil.rmtree", side_effect=OSError("interrupted")):
            with self.assertRaises(OSError):
                clean_scratch(self.cfg, self.run)
        self.assertTrue((self.work / OWNER).exists())
        run = json.loads((self.out / "state/run.json").read_text())
        self.assertEqual(run["scratch_state"], "cleaning")
        clean_scratch(self.cfg, run)
        self.assertFalse(self.work.exists())
        self.assertTrue((neighbor / "keep").exists())
        clean_scratch(self.cfg, run)

    def test_interruption_after_unlinking_marker(self):
        start_scratch(self.cfg, self.run)
        self.run["scratch_state"] = "cleaning"
        (self.work / OWNER).unlink()
        clean_scratch(self.cfg, self.run)
        self.assertFalse(self.work.exists())
