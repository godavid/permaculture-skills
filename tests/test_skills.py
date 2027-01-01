# /// script
# requires-python = ">=3.10"
# dependencies = ["markdown-it-py==4.4.0", "pyyaml==6.0.5"]
# ///
"""Every folder in skills/ can be installed on its own, and the README lists it: uv run tests/test_skills.py"""
from pathlib import Path
import re
import unittest

from markdown_it import MarkdownIt
import yaml

ROOT = Path(__file__).resolve().parent.parent
SKILLS = sorted(p for p in (ROOT / "skills").iterdir() if p.is_dir())


def header(skill):
    """The YAML between the two `---` at the top of SKILL.md."""
    return yaml.safe_load(re.match(r"---\n(.*?)\n---\n", (skill / "SKILL.md").read_text(encoding="utf-8"), re.S)[1])


def links(page):
    """Targets of the links and pictures on a Markdown page."""
    for block in MarkdownIt().enable("table").parse(page.read_text(encoding="utf-8")):
        for part in block.children or []:
            target = part.attrGet("href") or part.attrGet("src")
            if target:
                yield target


class SkillFolders(unittest.TestCase):
    def test_header(self):
        for skill in SKILLS:
            with self.subTest(skill=skill.name):
                self.assertTrue((skill / "SKILL.md").is_file(), "SKILL.md is missing")
                h = header(skill)
                self.assertRegex(skill.name, r"^[a-z0-9]+(-[a-z0-9]+)*$")
                self.assertEqual(h.get("name"), skill.name, "the name must equal the folder")
                self.assertTrue(0 < len(h.get("description", "")) <= 1024, "the description needs 1 to 1024 characters")
                self.assertEqual(h.get("license"), "MIT")

    def test_listed_in_readme(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for skill in SKILLS:
            with self.subTest(skill=skill.name):
                self.assertTrue(f"](skills/{skill.name}/SKILL.md)" in readme, "add a row to the skill table in README.md")

    def test_links_stay_inside_the_skill(self):
        # An installer copies one folder, so a link out of it breaks on the user's computer.
        for skill in SKILLS:
            with self.subTest(skill=skill.name):
                for page in skill.rglob("*.md"):
                    for link in links(page):
                        path = link.split("#")[0]
                        if not path or re.match(r"[a-z]+:", path):
                            continue
                        target = (page.parent / path).resolve()
                        self.assertTrue(target.is_relative_to(skill) and target.exists(), f"{page.name}: {link}")

    def test_scripts_have_tests(self):
        for skill in SKILLS:
            with self.subTest(skill=skill.name):
                if (skill / "scripts").exists() or (skill / "tests").exists():
                    self.assertTrue((skill / "scripts" / "run.sh").is_file(), "CI starts scripts/run.sh --test")
                    self.assertTrue(list((skill / "tests").glob("test_*.py")), "scripts need tests/test_*.py")


if __name__ == "__main__":
    unittest.main()
