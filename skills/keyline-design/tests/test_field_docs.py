"""The texts of the skill describe the field tools as the scripts are: names, options, files, links."""
import argparse
import importlib
from pathlib import Path
import re

import pytest

SKILL = Path(__file__).resolve().parent.parent
SCRIPTS = SKILL / "scripts"
PAGES = [SKILL / "SKILL.md", *sorted((SKILL / "references").glob("*.md"))]
FIELD_TOOLS = ["plan_io", "check_alley_width", "export_guidance", "assign_species", "draw_planting",
               "area_table", "terrain_accuracy", "measure_level"]
NOT_TESTED = "not tested on a real display"


def prose(text):
    """The text without fenced and inline code, where a `](` is not a link."""
    return re.sub(r"`[^`\n]*`", "", re.sub(r"```.*?```", "", text, flags=re.S))


def field_sections():
    """{script: text of its `### \\`script\\`` part} of the "Field outputs" section of steps.md."""
    text = (SKILL / "references" / "steps.md").read_text(encoding="utf-8")
    found = re.search(r"^## Field outputs\n(.*?)(?=^## |\Z)", text, flags=re.M | re.S)
    assert found, 'references/steps.md needs a section "## Field outputs"'
    parts = re.split(r"^### `(\w+)`.*\n", found[1], flags=re.M)
    return dict(zip(parts[1::2], parts[2::2]))


def options_of(script, monkeypatch):
    """The option strings that the parser of the script accepts."""
    seen = []

    def stop(self, args=None, namespace=None):
        seen.append(self)
        raise SystemExit(0)

    monkeypatch.setattr(argparse.ArgumentParser, "parse_args", stop)
    with pytest.raises(SystemExit):
        importlib.import_module(script).main([])
    return set(seen[0]._option_string_actions)


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_every_named_script_exists(page):
    for name in re.findall(r"run\.sh\s+(\w+)", page.read_text(encoding="utf-8")):
        assert (SCRIPTS / f"{name}.py").is_file(), f"{page.name} runs a script that does not exist: {name}"


def test_steps_describe_all_field_tools():
    sections = field_sections()
    assert list(sections) == FIELD_TOOLS
    for name, text in sections.items():
        assert re.search(rf"^bash <skill>/scripts/run\.sh {name} ", text, flags=re.M), f"{name}: no command"
        assert "Exit codes" in text, f"{name}: no exit codes"
        assert re.search(r"<name>-[a-z]", text), f"{name}: no output file"


@pytest.mark.parametrize("name", FIELD_TOOLS)
def test_options_and_files_are_those_of_the_script(name, monkeypatch):
    text = field_sections()[name]
    accepted = options_of(name, monkeypatch)
    named = set(re.findall(r"(?<![\w-])--[a-z][a-z-]*", text))
    assert named, f"{name}: the section gives no option"
    assert named <= accepted, f"{name} does not accept: {sorted(named - accepted)}"
    source = (SCRIPTS / f"{name}.py").read_text(encoding="utf-8")
    for stem in set(re.findall(r"<name>(-[a-z]+(?:-[a-z]+)*)", text)):
        assert stem in source, f"{name} writes or reads no file named <name>{stem}"


def test_the_assistant_is_told_about_the_field_outputs():
    text = (SKILL / "SKILL.md").read_text(encoding="utf-8")
    for name in FIELD_TOOLS:
        assert f"`{name}`" in text, f"SKILL.md does not offer {name}"
    assert "DRAFT" in text and "do-not-rip" in text


def test_options_in_the_offer_are_those_of_the_script(monkeypatch):
    rows = re.findall(r"^\|[^|\n]*\| `(\w+)` \|(.*)\|$", (SKILL / "SKILL.md").read_text(encoding="utf-8"), flags=re.M)
    assert [name for name, _ in rows] == FIELD_TOOLS
    for name, say in rows:
        named = set(re.findall(r"(?<![\w-])--[a-z][a-z-]*", say))
        assert named <= options_of(name, monkeypatch), f"SKILL.md, {name}: {sorted(named)}"


def test_figures_and_columns_are_those_of_the_scripts():
    sections = {name: " ".join(text.split()) for name, text in field_sections().items()}
    export, draw, level, accuracy = (importlib.import_module(name) for name in (
        "export_guidance", "draw_planting", "measure_level", "terrain_accuracy"))
    assert f"{export.CLEARANCE_M:g} m clear" in sections["export_guidance"]
    assert f"more than {draw.MAX_SHEETS} sheets" in sections["draw_planting"]
    papers = list(draw.PAPER)
    assert f"`{papers[0]}` to `{papers[-1]}`" in sections["draw_planting"]
    assert f"`{','.join(level.CSV_FIELDS)}`" in sections["measure_level"]
    assert f"(default {level.STEP_M:g})" in sections["measure_level"]
    assert f"{accuracy.SLOPE_FLOOR_PCT:g} %" in sections["terrain_accuracy"]
    assert "`bundle.design_margin_pct`" in sections["terrain_accuracy"]


@pytest.mark.parametrize("page", ["SKILL.md", "references/steps.md"])
def test_not_tested_on_a_display_is_said(page):
    text = " ".join((SKILL / page).read_text(encoding="utf-8").split())
    assert NOT_TESTED in text.lower()
    assert "guidance-export.md)" in text, "link references/guidance-export.md"


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_relative_links_stay_inside_the_skill(page):
    for link in re.findall(r"\]\(([^)\s]+)\)", prose(page.read_text(encoding="utf-8"))):
        path = link.split("#")[0]
        if not path or re.match(r"[a-z]+:", path):
            continue
        target = (page.parent / path).resolve()
        assert target.is_relative_to(SKILL) and target.exists(), f"{page.name}: {link}"
