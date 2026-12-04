"""Keep the published catalog and the code distributed in standalone skills in sync."""

from pathlib import Path
import re
import unittest


ROOT = Path(__file__).resolve().parents[1]
SKILLS = ROOT / "skills"


class CatalogTest(unittest.TestCase):
    def test_each_skill_has_one_catalog_entry_and_no_external_links(self):
        entries = sorted(SKILLS.rglob("SKILL.md"))
        names = [p.parent.name for p in entries]
        self.assertTrue(entries)
        self.assertEqual(len(names), len(set(names)))
        listed = re.findall(
            r"^\| \[[^\]]+\]\((skills/[^)]+/SKILL\.md)\) \|",
            (ROOT / "README.md").read_text(), re.M,
        )
        self.assertCountEqual(listed, [p.relative_to(ROOT).as_posix() for p in entries])
        for entry in entries:
            with self.subTest(skill=entry.parent.name):
                root = entry.parent
                self.assertEqual(len(entry.relative_to(SKILLS).parts), 3)
                frontmatter = entry.read_text().split("---", 2)[1]
                self.assertRegex(frontmatter, rf"(?m)^name: {re.escape(root.name)}$")
                self.assertFalse(root.is_symlink())
                for link in (p for p in root.rglob("*") if p.is_symlink()):
                    self.assertTrue(link.exists() and link.resolve().is_relative_to(root.resolve()), link)

    def test_shared_components_are_complete_standalone_copies(self):
        reading = SKILLS / "04-paper-reading"
        download = SKILLS / "05-literature-search" / "paper-finder"
        for src in (reading / "citation-checker", download):
            self.assertTrue((src / "scripts/codex_model.py").is_file())
        self.assertEqual(
            (reading / "citation-checker/scripts/codex_model.py").read_bytes(),
            (download / "scripts/codex_model.py").read_bytes(),
        )

        left = reading / "citation-check-viewer/viewer"
        right = reading / "curated-dataset-viewer/viewer"

        def payload(folder):
            return {p.name: p.read_bytes() for p in folder.iterdir() if p.is_file()}

        files = payload(left)
        self.assertTrue({"server.py", "model.py", "web.py", "index.html", "app.js", "style.css"} <= files.keys())
        self.assertEqual(files, payload(right))


if __name__ == "__main__":
    unittest.main()
