# /// script
# requires-python = ">=3.10"
# dependencies = ["markdown-it-py==4.4.0", "pyyaml==6.0.5"]
# ///
"""Installs every folder of skills/ as a user would, and checks the installed copies: uv run tests/test_skills.py

Needs Node.js 22.20 or newer. The installer decides which SKILL.md is valid, so this file does not repeat its rules."""
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest
from urllib.parse import unquote

from markdown_it import MarkdownIt
import yaml

ROOT = Path(__file__).resolve().parent.parent
NAMES = sorted(p.name for p in (ROOT / "skills").iterdir() if p.is_dir())


def links(page):
    """Targets of the links and pictures on a Markdown page."""
    for block in MarkdownIt().enable("table").parse(page.read_text(encoding="utf-8")):
        for part in block.children or []:
            target = part.attrGet("href") or part.attrGet("src")
            if target:
                yield target


class SkillFolders(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        run = subprocess.run(["npx", "--yes", "skills@1.13.1", "add", str(ROOT), "--skill", "*", "--agent", "claude-code", "--copy", "-y"],
                             cwd=temp.name, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             encoding="utf-8", env=os.environ | {"DISABLE_TELEMETRY": "1", "NO_COLOR": "1"})
        cls.output = "\nThe installer said:\n" + run.stdout
        if run.returncode:
            raise RuntimeError(cls.output)
        cls.installed = sorted((Path(temp.name).resolve() / ".claude" / "skills").iterdir())

    def test_every_skill_installs_under_its_folder_name(self):
        self.assertEqual([p.name for p in self.installed], NAMES,
                         "the installer skipped a skill or renamed it: check the header of its SKILL.md" + self.output)

    def test_header(self):
        for skill in self.installed:
            with self.subTest(skill=skill.name):
                h = yaml.safe_load((skill / "SKILL.md").read_text(encoding="utf-8").split("\n---", 1)[0])
                self.assertEqual(h["name"], skill.name, "the name in SKILL.md must equal the folder")
                self.assertRegex(skill.name, r"^[a-z0-9]+(-[a-z0-9]+)*$")
                self.assertLessEqual(len(h["description"]), 1024, "the description is too long")
                self.assertEqual(h.get("license"), "MIT")

    def test_links_stay_inside_the_skill(self):
        # Only the folder itself is copied, so a link out of it breaks on the user's computer.
        for skill in self.installed:
            with self.subTest(skill=skill.name):
                for page in skill.rglob("*.md"):
                    for link in links(page):
                        path = unquote(link.split("#")[0])
                        if not path or re.match(r"[a-z]+:", path):
                            continue
                        target = (page.parent / path).resolve()
                        self.assertTrue(target.is_relative_to(skill) and target.exists(), f"{page.name}: {link}")

    def test_listed_in_readme(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for name in NAMES:
            with self.subTest(skill=name):
                self.assertTrue(f"](skills/{name}/SKILL.md)" in readme, "add a row to the skill table in README.md")

    def test_scripts_have_tests(self):
        for name in NAMES:
            with self.subTest(skill=name):
                skill = ROOT / "skills" / name
                if (skill / "scripts").exists() or (skill / "tests").exists():
                    self.assertTrue((skill / "scripts" / "run.sh").is_file(), "CI starts scripts/run.sh --test")
                    self.assertTrue(list((skill / "tests").glob("test_*.py")), "scripts need tests/test_*.py")


if __name__ == "__main__":
    unittest.main()
