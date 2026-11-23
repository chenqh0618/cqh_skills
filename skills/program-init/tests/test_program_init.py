import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import tomllib
import unittest

SKILL = Path(__file__).resolve().parents[1]
ENV = {**os.environ, "CLAUDECODE": "1"}


class ProgramInitTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="program-init-test-")
        self.addCleanup(self.temp.cleanup)
        self.project = Path(self.temp.name) / "project space & # quote'"
        self.project.mkdir()

    def scaffold(self, *args, ok=True):
        result = subprocess.run([sys.executable, str(SKILL / "scripts/scaffold.py"), str(self.project), *args],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode == 0, ok, result.stdout + result.stderr)
        return result

    def units(self, *args, ok=True, env=ENV):
        result = subprocess.run([sys.executable, str(self.project / ".project/units.py"), *args],
                                capture_output=True, text=True, env=env)
        self.assertEqual(result.returncode == 0, ok, result.stdout + result.stderr)
        return json.loads(result.stdout) if ok else result.stdout + result.stderr

    def new(self, name="exampleUnit", upstream=(), hypotheses=()):
        args = ["new", name, "--question", "测试问题"]
        if upstream:
            args += ["--upstream", *upstream]
        for text in hypotheses:
            args += ["--hypothesis", text]
        result = self.units(*args)
        return result["created"], Path(result["path"])

    def complete(self, ident):
        """Fill the documents the way an agent would, then mark the unit completed."""
        unit = self.path(ident)
        abstract = unit / "ABSTRACT.md"
        abstract.write_text(abstract.read_text().replace("（待填写）", "已填："))
        (unit / "outputs/fig.png").write_bytes(b"png")
        for name in ("method.html", "results.html"):
            report = unit / "reports" / name
            text = re.sub(r'<p class="todo">.*?</p>', '<p>正文 <img src="../outputs/fig.png"></p>',
                          report.read_text(), flags=re.S)
            report.write_text(text)
        self.units("start", ident)
        self.units("finish", ident, "--status", "completed")

    def path(self, ident):
        result = subprocess.run([sys.executable, str(self.project / ".project/units.py"), "path", ident],
                                capture_output=True, text=True, check=True)
        return Path(result.stdout.strip())

    def dashboard(self):
        text = (self.project / "UNITS.html").read_text()
        payload = re.search(r'<script type="application/json" id="data">(.*?)</script>', text, re.S)[1]
        return json.loads(payload)

    # ── scaffold ──

    def test_scaffold_creates_skeleton_and_preserves_existing_files(self):
        (self.project / ".gitignore").write_text("# user rule\ncustom.tmp\n")
        (self.project / ".claude/agents").mkdir(parents=True)
        (self.project / ".claude/agents/custom.md").write_text("custom role")
        self.scaffold("--domain", "scrna", "--env-mode", "shared")
        self.assertEqual((self.project / ".claude/agents/custom.md").read_text(), "custom role")
        ignore = (self.project / ".gitignore").read_text()
        self.assertIn("# user rule\ncustom.tmp\n", ignore)
        self.assertIn(str(self.project), (self.project / "CLAUDE.md").read_text())
        self.assertEqual((self.project / "AGENTS.md").resolve(), self.project / "CLAUDE.md")
        for name in ("explore", "results", "_archived", "mgmt/PLAN.md", ".project/WORKFLOW.md",
                     ".project/templates/reports/report.css", "UNITS.md", "HYPOTHESES.md", ".git"):
            self.assertTrue((self.project / name).exists(), name)
        role = tomllib.loads((self.project / ".codex/agents/reviewer.toml").read_text())
        self.assertEqual(role["name"], "reviewer")
        self.assertIn("scrna", (self.project / "mgmt/PROJECT.md").read_text())
        self.assertIn("`shared`", (self.project / ".project/DEPENDENCIES.md").read_text())
        self.assertEqual(self.dashboard()["units"], [])
        self.assertFalse(list(self.project.glob(".program-init-*")))

    def test_scaffold_refuses_conflicts_without_partial_output(self):
        (self.project / "results").mkdir()
        (self.project / "results/keep.txt").write_text("mine")
        result = self.scaffold(ok=False)
        self.assertIn("results", result.stderr)
        self.assertEqual(sorted(p.name for p in self.project.iterdir()), ["results"])
        self.assertEqual((self.project / "results/keep.txt").read_text(), "mine")

    def test_dashboard_indexes_full_question_and_conclusion_for_search(self):
        self.scaffold()
        _, unit = self.new("markerPanel")
        self.assertEqual(self.dashboard()["units"][0]["conclusion"], "")
        abstract = unit / "ABSTRACT.md"
        text = abstract.read_text().replace("测试问题", "测试问题\n如何比较时间点？")
        text = re.sub(r"(?m)^（待填写）一两句：.*$", "结果汇总\n\n两个时点方向一致。", text)
        abstract.write_text(text)
        self.units("index")
        record = self.dashboard()["units"][0]
        self.assertEqual(record["question"], "测试问题\n如何比较时间点？")
        self.assertEqual(record["conclusion"], "结果汇总\n\n两个时点方向一致。")
        self.assertNotIn("两个时点方向一致", (self.project / "UNITS.md").read_text())

    def test_git_tracks_unit_sources_in_each_stage(self):
        keep = {"scripts/nested/run.py", "config/nested/settings.yaml", "ABSTRACT.md", "AS_RUN.md", "hypotheses.toml"}
        skip = {"logs/run.log", "reports/method.html", "outputs/summary.tsv", "work/temp.txt", "notes.md",
                "scripts/__pycache__/cached.pyc", "config/input.h5ad"}
        parent = self.project
        old_rules = "/explore/E[0-9]*/\n/results/E[0-9]*/\n/_archived/E[0-9]*/\n"
        for mode in ("fresh", "existing", "legacy"):
            with self.subTest(mode=mode):
                self.project = parent / mode
                self.project.mkdir()
                if mode != "fresh":
                    rules = old_rules
                    if mode == "legacy":
                        rules = "# BEGIN program-init managed ignores\n" + rules + "# END program-init managed ignores\n"
                    (self.project / ".gitignore").write_text(rules + "*.private\n!fixture.h5ad\n")
                self.scaffold()
                for stage in ("explore", "results", "_archived"):
                    unit = Path(stage, "E01_example")
                    for name in keep | skip | {"config/local.private"}:
                        path = self.project / unit / name
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.touch()
                    files = subprocess.check_output(["git", "ls-files", "--others", "--exclude-standard", "--", str(unit)],
                                                    cwd=self.project, text=True).splitlines()
                    expected = keep if mode != "fresh" else keep | {"config/local.private"}
                    self.assertEqual(set(files), {str(unit / name) for name in expected})
                if mode != "fresh":
                    (self.project / "fixture.h5ad").touch()
                    files = subprocess.check_output(["git", "ls-files", "--others", "--exclude-standard", "--", "fixture.h5ad"],
                                                    cwd=self.project, text=True)
                    self.assertEqual(files.strip(), "fixture.h5ad")

    # ── units ──

    def test_new_unit_layout_numbering_and_agent_detection(self):
        self.scaffold()
        ident, unit = self.new("firstLook")
        self.assertEqual(ident, "E01")
        self.assertTrue(unit.name.startswith("E01_firstLook_") and unit.name.endswith("_claude"))
        self.assertEqual(unit.parent.name, "explore")
        for name in ("ABSTRACT.md", "AS_RUN.md", "scripts", "logs", "outputs", "reports/method.html",
                     "reports/results.html"):
            self.assertTrue((unit / name).exists(), name)
        self.assertFalse((unit / "hypotheses.toml").exists())
        self.assertNotIn("{{", (unit / "reports/method.html").read_text())
        bare = {k: v for k, v in os.environ.items() if k != "CLAUDECODE" and not k.startswith("CODEX_")}
        self.assertIn("--agent", self.units("new", "noHost", "--question", "q", ok=False, env=bare))
        self.assertIn("camelCase", self.units("new", "Bad_Name", "--question", "q", ok=False))
        self.assertIn("Unknown upstream", self.units("new", "child", "--question", "q", "--upstream", "E09", ok=False))

    def test_lifecycle_publish_archive_restore_and_gates(self):
        self.scaffold()
        first, _ = self.new("base")
        second, _ = self.new("child", upstream=[first])
        self.assertIn("completed", self.units("publish", first, "--reason", "r", ok=False))
        self.units("start", first)
        self.units("finish", first, "--status", "completed")
        self.assertIn("todo", self.units("publish", first, "--reason", "r", ok=False))
        self.complete(first)
        preview = self.units("publish", first, "--reason", "用户确认")
        self.assertFalse(preview["apply"])
        self.assertEqual(self.path(first).parent.name, "explore")
        # A script that hard-codes the old location is reported before the move.
        script = self.path(second) / "scripts/run.py"
        script.write_text(f"open('explore/{self.path(first).name}/outputs/fig.png')\n")
        preview = self.units("publish", first, "--reason", "用户确认")
        self.assertEqual(preview["path_references"], [script.relative_to(self.project).as_posix()])
        self.units("publish", first, "--reason", "用户确认", "--apply")
        published = self.path(first)
        self.assertEqual(published.parent.name, "results")
        meta = tomllib.loads(re.search(r"```toml\n(.*?)```", (published / "ABSTRACT.md").read_text(), re.S)[1])
        self.assertEqual((meta["status"], meta["decision"]["action"], meta["decision"]["reason"]),
                         ("completed", "published", "用户确认"))
        self.assertEqual(self.units("check", first), {first: []})
        # Numbering counts all three locations; archive is blocked by an unfinished dependant.
        self.assertIn(second, self.units("archive", first, "--reason", "r", ok=False))
        self.units("archive", second, "--reason", "放弃", "--apply")
        self.assertEqual(self.path(second).parent.name, "_archived")
        self.assertIn("Restore", self.units("start", second, ok=False))
        self.assertEqual(self.new("third")[0], "E03")
        self.units("archive", first, "--reason", "被替代", "--replacement", "E03", "--apply")
        self.units("restore", first, "--apply")
        self.assertEqual(self.path(first).parent.name, "explore")
        stages = {u["id"]: u["stage"] for u in self.dashboard()["units"]}
        self.assertEqual(stages, {"E01": "active", "E02": "archived", "E03": "active"})

    def test_publish_refuses_archived_upstream_and_flags_unpublished(self):
        self.scaffold()
        first, _ = self.new("base")
        second, _ = self.new("child", upstream=[first])
        self.complete(first)
        self.complete(second)
        self.assertEqual(self.units("publish", second, "--reason", "r")["unpublished_upstream"], [first])
        self.units("archive", first, "--reason", "r", "--apply")
        self.assertIn("archived", self.units("publish", second, "--reason", "r", ok=False))
        self.assertIn("archived upstream", self.units("start", second, ok=False))

    def test_hypotheses_render_and_aggregate_only_published_units(self):
        self.scaffold()
        first, one = self.new("alpha", hypotheses=["H01: 比例下降", "无编号假说"])
        second, two = self.new("beta", hypotheses=["H01: 比例下降"])
        self.assertIn("假说-证据", (one / "reports/results.html").read_text())
        self.assertTrue((one / "reports/hypothesis.html").is_file())
        self.assertIn("暂无已发表", (self.project / "HYPOTHESES.md").read_text())
        for unit, verdict in ((one, "supported"), (two, "refuted")):
            path = unit / "hypotheses.toml"
            text = path.read_text().replace('verdict = "untested"', f'verdict = "{verdict}"', 1)
            path.write_text(text + '\n[[hypothesis.evidence]]\ndirection = "support"\n'
                            'summary = "证据 <b>一</b>"\nsource = "outputs/fig.png"\n')
        self.complete(first)
        self.complete(second)
        self.units("publish", first, "--reason", "r", "--apply")
        project = (self.project / "HYPOTHESES.md").read_text()
        self.assertIn("| H01 | 支持 |", project)
        self.assertIn("E01（未编号）", project)
        self.assertNotIn("E02", project)
        page = (self.path(first) / "reports/hypothesis.html").read_text()
        self.assertIn("证据 &lt;b&gt;一&lt;/b&gt;", page)
        self.assertIn('src="../outputs/fig.png"', page)
        self.units("publish", second, "--reason", "r", "--apply")
        self.assertIn("| H01 | 部分支持 |", (self.project / "HYPOTHESES.md").read_text())
        groups = {g["key"]: g for g in self.dashboard()["hypotheses"]}
        self.assertEqual((groups["H01"]["verdict"], len(groups["H01"]["members"])), ("mixed", 2))

    def test_invalid_metadata_and_handwritten_indexes_fail_clearly(self):
        self.scaffold()
        ident, unit = self.new("alpha", hypotheses=["h"])
        toml = unit / "hypotheses.toml"
        good = toml.read_text()
        toml.write_text(good.replace('"untested"', '"maybe"'))
        self.assertIn("verdict", self.units("index", ok=False))
        toml.write_text(good)
        abstract = unit / "ABSTRACT.md"
        text = abstract.read_text()
        abstract.write_text(text.replace("upstream = []", 'upstream = ["E01"]'))
        self.assertIn("upstream", self.units("index", ok=False))
        abstract.write_text(text)
        (self.project / "UNITS.md").write_text("# my own notes\n")
        self.assertIn("Not a generated file", self.units("index", ok=False))
        self.assertEqual((self.project / "UNITS.md").read_text(), "# my own notes\n")


if __name__ == "__main__":
    unittest.main()
