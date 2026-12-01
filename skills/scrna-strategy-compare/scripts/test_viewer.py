#!/usr/bin/env python3
"""Behavioral tests for the manifest renderer; optional Node DOM execution."""
from __future__ import annotations

from copy import deepcopy
from html.parser import HTMLParser
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from urllib.parse import unquote

from build_viewer import build, prepare_manifest


class Scripts(HTMLParser):
    def __init__(self, page):
        super().__init__()
        self.blocks = {}
        self.current = None
        self.feed(page)

    def handle_starttag(self, tag, attrs):
        if tag == "script":
            self.current = dict(attrs).get("id")
            self.blocks[self.current] = ""

    def handle_data(self, data):
        if self.current is not None:
            self.blocks[self.current] += data

    def handle_endtag(self, tag):
        if tag == "script":
            self.current = None


class ViewerTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="scrna-viewer-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.source = self.root / "manifest.json"
        self.output = self.root / "html/viewer.html"
        self.counter = 0
        self.data = {
            "title": "自定义细胞集 <check>",
            "description": "7 genes / 4 modules / non-Cartesian strategies",
            "notes": ["Read the actual scores; PATS/ADI may share the same panel."],
            "axes": [
                {"key": "method-key", "label": "策略", "values": ["custom", "SCT"]},
                {"key": "pc", "label": "PC", "values": [15, 25]},
                {"key": "min_dist", "label": "min.dist", "values": [0.25, 0.6]},
            ],
            "records": [
                {"id": "r1", "params": {"method-key": "custom", "pc": 15, "min_dist": 0.25},
                 "views": {"UMAP": self.view(2, 1, 2), "tSNE": self.view(2, 1, 1)}},
                {"id": "r2", "params": {"method-key": "custom", "pc": 25, "min_dist": 0.6},
                 "views": {"UMAP": self.view(1, 2, 1)}},
                {"id": "r3", "params": {"method-key": "SCT", "pc": 25, "min_dist": 0.6},
                 "views": {"tSNE": self.view(0, 2, 1)}},
                {"id": "failed", "params": {"method-key": "SCT", "pc": 15, "min_dist": 0.25},
                 "status": "failed", "reason": "Too few cells for requested dimensions", "views": {}},
            ],
        }

    def test_context_only_and_legacy_views(self):
        record = self.data["records"][0]
        record["views"]["UMAP"] = {"metadata": [self.image()], "cluster": [self.image()]}
        self.write()
        data, _ = prepare_manifest(self.source, self.output)
        self.assertTrue(data["records"][0]["views"]["UMAP"]["metadata"])
        self.assertEqual(data["records"][0]["views"]["UMAP"]["gene"], [])
        self.assertEqual(data["records"][2]["views"]["tSNE"]["technical"], [])

    def image(self):
        self.counter += 1
        relative = f"figures/map {self.counter} #图.svg"
        path = self.root / relative
        path.parent.mkdir(exist_ok=True)
        path.write_text('<svg xmlns="http://www.w3.org/2000/svg" width="80" height="60"><rect width="80" height="60" fill="white"/><circle cx="40" cy="30" r="10" fill="#096e67"/></svg>')
        return {"path": relative, "caption": f"page {self.counter}"}

    def view(self, gene, module, cluster):
        return {"gene": [self.image() for _ in range(gene)],
                "module": [self.image() for _ in range(module)],
                "cluster": [self.image() for _ in range(cluster)]}

    def write(self):
        self.source.write_text(json.dumps(self.data, ensure_ascii=False))

    def add_f1_fixture(self):
        r1, r2 = self.data["records"][:2]
        r1["views"]["UMAP"]["gene"][1]["signals"] = ["Ager"]
        r1["views"]["tSNE"]["gene"][0]["signals"] = ["Ager"]
        r2["views"]["UMAP"]["module"][1]["signals"] = ["Mature AT1"]
        self.data["f1_targets"] = [
            dict(signal_type="gene", signal="Ager", branch="r1", resolution=.4,
                 cluster="3", f1=.625, same_f1_branches=2),
            dict(signal_type="module", signal="AT1_mature", label="Mature AT1",
                 branch="r2", resolution=.2, cluster="0", f1=.375),
            dict(signal_type="gene", signal="Absent", reason="无高信号细胞"),
        ]

    def add_knn_fixture(self):
        self.data["records"][1]["views"]["UMAP"]["gene"][0]["signals"] = ["Ager"]
        self.data["knn_targets"] = [
            dict(signal_type="gene", signal="Ager", branch="r2", k=20, purity=.6, baseline=.11, same_purity_branches=2),
            dict(signal_type="module", signal="AT1_mature", label="Mature AT1", reason="高信号细胞不足"),
        ]

    def test_knn_targets_without_cluster(self):
        self.add_knn_fixture()
        self.write()
        data=prepare_manifest(self.source,self.output)[0]
        self.assertEqual(data["knn_targets"][0]["pages"],{"UMAP":0})
        self.assertNotIn("f1_targets",data)
        original=self.data["knn_targets"][0]
        for change in ({"baseline":1.1},{"purity":-1},{"k":0},{"same_purity_branches":0},{"resolution":.2}):
            with self.subTest(change=change):
                self.data["knn_targets"][0]={**original,**change}
                self.write()
                with self.assertRaises(ValueError):prepare_manifest(self.source,self.output)

    def test_f1_pages_and_invalid_targets(self):
        self.add_f1_fixture()
        self.write()
        targets = prepare_manifest(self.source, self.output)[0]["f1_targets"]
        self.assertEqual(targets[0]["pages"], {"UMAP": 1, "tSNE": 0})
        self.assertEqual(targets[1]["pages"], {"UMAP": 1})
        self.assertNotIn("branch", targets[2])
        original = self.data["f1_targets"][0]
        for override in [{"branch": "failed"}, {"branch": "nonexistent"}, {"f1": 1.1},
                         {"same_f1_branches": 0}, {"label": "missing"}]:
            with self.subTest(override=override):
                self.data["f1_targets"][0] = {**original, **override}
                self.write()
                with self.assertRaises(ValueError):
                    prepare_manifest(self.source, self.output)
        self.data["f1_targets"][0] = original
        self.data["records"][0]["views"]["UMAP"]["gene"][0]["signals"] = ["Ager"]
        self.write()
        with self.assertRaisesRegex(ValueError, "expected one"):
            prepare_manifest(self.source, self.output)

    def test_paths_schema_and_pagination(self):
        # A name that stays inside the delivery keeps its escaped URL.
        self.output = self.root / "viewer.html"
        self.write()
        report = build(self.source, self.output)
        self.assertEqual(report["records"], 4)
        self.assertEqual(report["image_references"], self.counter)
        page = self.output.read_text()
        self.assertNotIn("data:image/", page)
        blocks = Scripts(page).blocks
        payload = json.loads(blocks["viewer-data"])
        self.assertEqual(len(payload["records"][0]["views"]["UMAP"]["gene"]), 2)
        for record in payload["records"]:
            for view in record["views"].values():
                for pages in view.values():
                    for p in pages:
                        self.assertTrue((self.output.parent / unquote(p["path"])).is_file())
                        self.assertIn("%23", p["path"])
        self.assertEqual(payload["axes"][1]["values"], ["15", "25"])

    def test_external_assets_and_tables_travel_with_output(self):
        self.write()
        table = self.root / "指标 #1.tsv"
        table.write_text("unit\tvalue\na\t1\n")
        evidence = self.root / "evidence.json"
        evidence.write_text(json.dumps({"coverage":"example","tasks":[{"title":"task","note":"note","rows":[]}],
                                       "links":[{"label":"data","path":table.name}]}))
        prepare_manifest(self.source, self.output, evidence)
        self.assertFalse(self.output.parent.exists())
        build(self.source, self.output, evaluation=evidence)
        data = json.loads(Scripts(self.output.read_text()).blocks["viewer-data"])
        def delivered(url):
            path = (self.output.parent / unquote(url)).resolve()
            self.assertTrue(path.is_relative_to(self.output.parent.resolve()), url)
            self.assertTrue(path.is_file())
            return path
        img = data["records"][0]["views"]["UMAP"]["gene"][0]["path"]
        self.assertEqual(delivered(img).read_bytes(), (self.root/self.data["records"][0]["views"]["UMAP"]["gene"][0]["path"]).read_bytes())
        linked = delivered(data["evaluation"]["links"][0]["path"])
        self.assertEqual(linked.name, table.name)
        self.assertEqual(linked.read_bytes(), table.read_bytes())

    def test_duplicate_parameter_combinations_rejected(self):
        item = deepcopy(self.data["records"][0]); item["id"] = "another"
        self.data["records"].append(item); self.write()
        with self.assertRaisesRegex(ValueError, "duplicate parameter combination"):
            prepare_manifest(self.source, self.output)

    def test_symlink_to_external_source_survives_relocation(self):
        self.output.parent.mkdir()
        link = self.output.parent / "linked_figures"
        link.symlink_to(self.root / "figures", target_is_directory=True)
        image = self.data["records"][0]["views"]["UMAP"]["gene"][0]
        original = self.root / image["path"]
        image["path"] = str(link.relative_to(self.root) / original.name)
        self.write()
        build(self.source, self.output)
        moved = self.root / "moved"
        self.output.parent.rename(moved)
        (self.root / "figures").rename(self.root / "upstream_offline")
        payload = json.loads(Scripts((moved / self.output.name).read_text()).blocks["viewer-data"])
        url = payload["records"][0]["views"]["UMAP"]["gene"][0]["path"]
        target = (moved / unquote(url)).resolve()
        self.assertTrue(target.is_relative_to(moved))
        self.assertEqual(target.read_bytes(), (self.root / "upstream_offline" / original.name).read_bytes())

    def test_missing_file_fails_without_overwriting_output(self):
        self.write(); build(self.source, self.output)
        before = self.output.read_bytes()
        (self.root / self.data["records"][0]["views"]["UMAP"]["gene"][0]["path"]).unlink()
        with self.assertRaisesRegex(ValueError, "missing or empty image"):
            build(self.source, self.output, replace=True)
        self.assertEqual(before, self.output.read_bytes())

    def test_intentional_updates(self):
        self.write(); build(self.source, self.output)
        with self.assertRaisesRegex(ValueError, "output exists"):
            build(self.source, self.output)
        self.data["title"] = "Updated"; self.write()
        build(self.source, self.output, replace=True)
        self.assertIn("<title>Updated</title>", self.output.read_text())

    def test_failed_branch_cannot_show_stale_images(self):
        self.data["records"][-1]["views"] = self.data["records"][0]["views"]
        self.write()
        with self.assertRaisesRegex(ValueError, "stale figures"):
            prepare_manifest(self.source, self.output)

    def test_fixed_result_without_axes(self):
        self.data["axes"] = []
        self.data["records"] = self.data["records"][:1]
        self.data["records"][0]["params"] = {}
        self.write()
        build(self.source, self.output)
        self.assertEqual(json.loads(Scripts(self.output.read_text()).blocks["viewer-data"])["axes"], [])

    def test_script_text_and_nonlocal_links(self):
        self.data["title"] = '</script><img src=x onerror=alert(1)>'
        for view in self.data["records"][0]["views"].values():
            view["technical"] = [self.image()]
            view["metadata"] = [self.image()]
        self.write(); build(self.source, self.output)
        blocks = Scripts(self.output.read_text()).blocks
        self.assertEqual(len(blocks), 2)
        self.assertEqual(json.loads(blocks["viewer-data"])["title"], self.data["title"])
        p = self.data["records"][0]["views"]["UMAP"]["gene"][0]
        for url in ("https://example.com/x.png", "data:image/png;base64,AAA", "/tmp/x.png"):
            p["path"] = url; self.write()
            with self.assertRaisesRegex(ValueError, "local and relative"):
                prepare_manifest(self.source, self.output)

    @unittest.skipUnless(shutil.which("node"), "Node unavailable: interactive DOM execution not tested")
    def test_real_generated_script_events(self):
        for view in self.data["records"][0]["views"].values():
            view["technical"] = [self.image()]
            view["metadata"] = [self.image()]
        for mode in ("none","f1","both","knn"):
            with self.subTest(mode=mode):
                if mode == "f1":self.add_f1_fixture()
                if mode == "both":self.add_knn_fixture()
                if mode == "knn":del self.data["f1_targets"]
                self.write(); build(self.source, self.output, replace=mode!="none")
                blocks = Scripts(self.output.read_text()).blocks
                bundle = self.root / "test-bundle.json"
                bundle.write_text(json.dumps({"data": blocks["viewer-data"], "runtime": blocks["viewer-runtime"]}))
                result = subprocess.run(["node", str(Path(__file__).with_name("test_viewer_dom.cjs")), str(bundle)],
                                        capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("PASS", result.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
