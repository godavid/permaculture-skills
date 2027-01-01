"""Every folder in skills/ can be installed on its own, and the README lists it: python3 -m unittest discover tests"""
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parent.parent
SKILLS = sorted(p for p in (ROOT / "skills").iterdir() if p.is_dir())


def header(skill):
    """The `key: value` lines between the two `---` at the top of SKILL.md."""
    block = re.match(r"---\n(.*?)\n---\n", (skill / "SKILL.md").read_text(encoding="utf-8"), re.S)
    return dict(line.split(": ", 1) for line in block[1].splitlines() if ": " in line) if block else {}


class SkillFolders(unittest.TestCase):
    def test_header(self):
        for skill in SKILLS:
            with self.subTest(skill=skill.name):
                self.assertTrue((skill / "SKILL.md").is_file(), "SKILL.md is missing")
                h = header(skill)
                for value in h.values():  # the part of YAML that needs no parser
                    self.assertRegex(value, r"^\w", "start the value with a letter, without quotes")
                    self.assertNotRegex(value, r":\s|:$|\s#", "': ' and ' #' have a meaning in YAML; write it otherwise")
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
                    text = page.read_text(encoding="utf-8")
                    for link in re.findall(r"\]\(\s*<?([^)>\s]+)", text) + re.findall(r"(?m)^ {0,3}\[[^\]]+\]:\s*<?([^>\s]+)", text):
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
