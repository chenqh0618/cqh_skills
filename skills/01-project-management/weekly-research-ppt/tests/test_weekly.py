import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE

SKILL = Path(__file__).resolve().parents[1]
SCRIPTS = SKILL / "scripts"
sys.path.insert(0, str(SCRIPTS))
from collect import local_time, period


def run(script, *args, cwd=None, check=True):
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPTS / script), *map(str, args)],
        cwd=cwd,
        text=True,
        capture_output=True,
        check=check,
    )


def jsonl(stdout):
    return [json.loads(line) for line in stdout.splitlines()]


class PeriodTests(unittest.TestCase):
    def test_week_boundaries_and_last_n_days(self):
        now = local_time("2027-01-01T10:00:00+08:00")

        def bounds(when):
            w = period(when, None, None, now)
            return str(w.start), str(w.end)

        self.assertEqual(bounds("最近一周"), ("2026-12-28", "2027-01-03"))
        self.assertEqual(bounds("上周"), ("2026-12-21", "2026-12-27"))
        self.assertEqual(bounds("过去十天"), ("2026-12-23", "2027-01-01"))
        w = period(None, "2026-11-30", "2026-12-02", now)
        self.assertTrue(w.contains(local_time("2026-11-29T16:00:00Z")))
        self.assertFalse(w.contains(local_time("2026-12-02T16:00:00Z")))
        self.assertFalse(period(None, None, None, now).contains(local_time("2027-01-01T11:00:00+08:00")))


class DiscoveryTests(unittest.TestCase):
    def test_large_log_transformed_table_is_a_file_lead(self):
        from collect import JOURNAL, has_journal_structure

        self.assertIsNone(JOURNAL.search("catalog_current.jsonl"))
        self.assertIsNotNone(JOURNAL.search("activity_log.jsonl"))

        with tempfile.TemporaryDirectory() as tmp:
            matrix = Path(tmp) / "log_transcription_quotients.txt"
            with matrix.open("wb") as out:
                out.write(b"\t".join([b"sample"] * 2000))
                out.truncate(8_000_000)
            self.assertFalse(has_journal_structure(matrix, matrix.stat().st_size))
            journal = Path(tmp) / "run_history.tsv"
            with journal.open("wb") as out:
                out.write(b"timestamp\trun\tstatus\n")
                out.truncate(8_000_000)
            self.assertTrue(has_journal_structure(journal, journal.stat().st_size))

    def test_interrupted_inventory_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            index = Path(tmp) / "partial.jsonl"
            index.write_text(json.dumps({"kind": "period"}) + "\n")
            result = run("collect.py", "--summarize", index, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(jsonl(result.stdout)[-1]["kind"], "coverage_issue")

    def test_dated_notes_git_session_and_duplicate_provenance(self):
        with tempfile.TemporaryDirectory() as name:
            home = Path(name) / "account"
            repo = home / "projects" / "study"
            repo.mkdir(parents=True)
            when = ["--as-of", "2026-12-04T10:00:00+08:00"]
            notes = repo / "RUNNING.md"
            notes.write_text("2026-11-28 计划\n2026-12-01 运行完成\n2026-12-08 后续修订\n")
            later = local_time("2026-12-09T09:00:00+08:00").timestamp()
            os.utime(notes, (later, later))
            stamp = local_time("2026-12-02T08:00:00+08:00").timestamp()
            current = repo / "summary.tsv"
            current.write_text("count\n2\n")
            os.utime(current, (stamp, stamp))
            other = home / "sync" / current.name
            other.parent.mkdir()
            other.write_bytes(current.read_bytes())
            os.utime(other, (stamp, stamp))
            os.link(current, repo / "other_name.tsv")
            (home / "projects-link").symlink_to(home / "projects", target_is_directory=True)
            loose = home / "investigation.org"
            loose.write_text("2026-12-03 调研\n")
            os.utime(loose, (later, later))
            for args in (
                ["init", "-q"],
                ["add", "RUNNING.md"],
                [
                    "-c",
                    "user.name=Example",
                    "-c",
                    "user.email=local@example.invalid",
                    "commit",
                    "-qm",
                    "dated run",
                ],
            ):
                subprocess.run(
                    ["git", "-C", str(repo), *args],
                    check=True,
                    env={
                        **os.environ,
                        "GIT_AUTHOR_DATE": "2026-12-01T10:00:00+08:00",
                        "GIT_COMMITTER_DATE": "2026-12-01T10:00:00+08:00",
                    },
                )
            sess = home / ".codex/archived_sessions/rollout-old.jsonl"
            sess.parent.mkdir(parents=True)
            events = [
                {
                    "timestamp": "2026-11-27T09:00:00Z",
                    "type": "session_meta",
                    "payload": {"id": "period-crossing", "cwd": str(repo)},
                },
                {
                    "timestamp": "2026-11-29T15:59:00Z",
                    "type": "event_msg",
                    "payload": {"type": "user_message", "message": "之前"},
                },
                {
                    "timestamp": "2026-11-29T16:00:00Z",
                    "type": "event_msg",
                    "payload": {"type": "agent_message", "message": "周一的调研"},
                },
                {
                    "timestamp": "2026-12-04T03:00:00Z",
                    "type": "event_msg",
                    "payload": {"type": "agent_message", "message": "截止后"},
                },
            ]
            sess.write_text("\n".join(json.dumps(e) for e in events) + "\n")
            os.utime(sess, (stamp, stamp))
            claude = home / ".claude/projects/demo/only.jsonl"
            claude.parent.mkdir(parents=True)
            claude.write_text(
                json.dumps(
                    {
                        "type": "assistant",
                        "timestamp": "2026-12-03T04:00:00Z",
                        "sessionId": "claude-only",
                        "cwd": str(repo),
                        "message": {"content": [{"type": "text", "text": "比较资料来源"}]},
                    }
                )
                + "\n"
            )
            rows = jsonl(run("collect.py", "--home", home, *when).stdout)
            self.assertEqual(
                {v["session"] for v in rows if v["kind"] == "session"}, {"period-crossing", "claude-only"}
            )
            refs = [v for v in rows if v["kind"] == "file"]
            self.assertEqual(
                next(v for v in refs if v["path"] == str(notes))["dated_lines"], {"2026-12-01": 2}
            )
            self.assertTrue(any(v["path"] == str(loose) for v in refs))
            self.assertTrue(any(v["kind"] == "commit" and v["subject"] == "dated run" for v in rows))
            self.assertEqual(sum(v["kind"] == "alias" for v in rows), 1)
            self.assertEqual(sum("same_content_as" in v for v in refs), 1)
            self.assertEqual(
                [v["text"] for v in jsonl(run("collect.py", "--read-session", sess, *when).stdout)],
                ["周一的调研"],
            )
            idx = Path(name) / "index.jsonl"
            idx.write_text("\n".join(json.dumps(v) for v in rows))
            summary = jsonl(run("collect.py", "--summarize", idx).stdout)
            self.assertTrue(any(v["kind"] == "unit" and "first_line" in v for v in summary))
            empty = jsonl(
                run(
                    "collect.py", "--home", home, "--start", "2020-01-01", "--end", "2020-01-02", *when
                ).stdout
            )
            self.assertFalse(
                any(v["kind"] in {"session", "file", "commit", "other_files", "data_files"} for v in empty)
            )


class DeckTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        doc = (SKILL / "references/report-format.md").read_text()
        self.report = json.loads(doc.split("```json\n", 1)[1].split("\n```", 1)[0])
        self.spec = self.folder / "report.json"

    def build(self):
        self.spec.write_text(json.dumps(self.report, ensure_ascii=False))
        return Path(run("build_report.py", self.spec, cwd=self.folder).stdout.strip())

    def test_validated_documented_contract_and_atomic_version(self):
        a = self.build()
        original = a.read_bytes()
        b = self.build()
        self.assertNotEqual(a, b)
        self.assertEqual(a.read_bytes(), original)
        self.assertTrue(b.stem.endswith("_v02"))
        with ZipFile(a) as z:
            self.assertIsNone(z.testzip())
        prs = Presentation(a)
        names = [s.slide_layout.name for s in prs.slides]
        self.assertEqual(names.count("周报｜研究背景"), 1)
        self.assertEqual(names.count("周报｜方法流程"), 1)
        self.assertEqual(names.count("周报｜证据对照"), 1)
        self.assertEqual(names.count("周报｜结论与行动"), 1)
        self.assertNotIn("周报｜下一步行动", names)
        conclusion = prs.slides[names.index("周报｜结论与行动")]
        self.assertIn("轴标和图例可辨", " ".join(s.text for s in conclusion.shapes if s.has_text_frame))
        self.assertTrue(all(s.notes_slide.notes_text_frame.text for s in prs.slides))
        self.assertIn(
            "slideLayout5.xml", prs.slides[names.index("周报｜方法流程")].notes_slide.notes_text_frame.text
        )
        self.assertTrue(any(s.has_table for slide in prs.slides for s in slide.shapes))
        self.assertNotIn("起始日期", prs.slides[0].shapes[1].text)

    def test_full_images_numbered_sources_and_no_partial_output(self):
        from PIL import Image

        ch = self.report["chapters"][0]
        for name, size in [("tall.png", (200, 600)), ("wide.png", (800, 250))]:
            Image.new("RGB", size, "#447788").save(self.folder / name)
        ch["results"].append(
            {
                "layout": "pair",
                "title": "形状对照",
                "lead": "原图比例",
                "takeaway": "完整保留两个图框中的图像。",
                "sources": ["原始图 A / 页 1", "原始图 B / 页 2"],
                "images": [
                    {"path": "tall.png", "caption": "纵向图"},
                    {"path": "wide.png", "caption": "横向图"},
                ],
            }
        )
        ch["actions"].append({"task": "核查图注", "done": "单位有出处"})
        ch["work"] = [
            {"label": f"核对项目 {i}", "status": "已查", "sources": [f"source-{i}"]} for i in range(14)
        ]
        output = self.build()
        prs = Presentation(output)
        pair = next(s for s in prs.slides if s.slide_layout.name == "周报｜双图对照")
        pics = [s for s in pair.shapes if s.shape_type == MSO_SHAPE_TYPE.PICTURE]
        self.assertEqual(len(pics), 2)
        for pic in pics:
            w, h = pic.image.size
            self.assertAlmostEqual(pic.width / pic.height, w / h, places=4)
            self.assertEqual((pic.crop_top, pic.crop_bottom, pic.crop_left, pic.crop_right), (0, 0, 0, 0))
        self.assertIn("周报｜下一步行动", [s.slide_layout.name for s in prs.slides])
        index_pages = [
            s
            for s in prs.slides
            if any(sh.name == "w.title" and sh.text.startswith("本期工作索引") for sh in s.shapes)
        ]
        self.assertGreater(len(index_pages), 1)
        for s in index_pages:
            t = next(sh.table for sh in s.shapes if sh.has_table)
            for row in list(t.rows)[1:]:
                i = row.cells[1].text.split()[-1]
                self.assertIn(f"source-{i}", s.notes_slide.notes_text_frame.text)
        (self.folder / "tall.png").unlink()
        self.assertNotEqual(run("build_report.py", self.spec, cwd=self.folder, check=False).returncode, 0)
        self.assertEqual(list(self.folder.glob("*.pptx")), [output])

    def test_empty_window_still_reports_coverage(self):
        self.report["chapters"] = []
        self.report["coverage"] = [{"scope": "隔离项目", "detail": "逐项核查后没有在期记录。"}]
        prs = Presentation(self.build())
        self.assertEqual(len(prs.slides), 2)
        self.assertIn("未找到", next(s.text for s in prs.slides[1].shapes if s.name == "w.title"))
        self.assertTrue(
            any(sh.has_table and "隔离项目" in sh.table.cell(1, 0).text for sh in prs.slides[1].shapes)
        )


if __name__ == "__main__":
    unittest.main()
