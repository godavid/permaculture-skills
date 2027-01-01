"""Read the verified release and measure the actual row chords on each trial."""
import json
import math

import pytest
from shapely.geometry import LineString, box

import check_stake_spans as spans
from conftest import run_it, write_blocks, write_config, write_rows
from test_stake_out import b_project, field_csv, write_guide_line


def test_joining_stakes_can_cut_across_a_bend(project, tmp_path, capsys):
    p = b_project(project, valley_x=175., cell=2.)
    write_config(p, {"pattern.row_spacing_m": 25., "metrics.row_spacing_tol_m": .5,
                     "stakeout.stake_spacing_m": 20.})
    write_blocks(p, [box(-60., 170., 60., 220.)], mode="bundle")
    write_rows(p, [LineString([(-8, 200), (0, 202), (8, 200)]),
                   LineString([(-.5, 176), (.5, 176)])], mode="bundle", k=[0, 1])
    write_guide_line(p, 100.)
    assert run_it(p, "stake_out") == 0
    issued = json.loads((p.path_of.report_dir / "09-stakeout.json").read_text())
    assert any("1 row pair below the minimum gap" in text for text in issued["remarks"])
    assert issued["config"]["pattern.row_spacing_m"]["value"] == 25.
    before = p.path_of.stakeout_csv.read_bytes()
    target = tmp_path / "spans.json"
    spans.main(["--config", str(p.config), "--tolerance", ".1", "--target", str(target)])
    result = json.loads(target.read_bytes())["trials"]
    original = result["original"]["row_clearance"]
    # The step 09 writer rounds metric fields to four decimal places.
    detail, = original["conflicts"]
    assert issued["row_clearance"] == dict(original, conflicts=[dict(detail, planned_m=round(detail["planned_m"], 4))])
    assert (original["rows"], original["staked_rows"]) == (2, 1)
    pair, = original["conflicts"]
    assert pair["a"] == "A-k-0" and pair["b"] == "A-k-1"
    assert pair["a_spans"] == [1] and pair["b_spans"] == []
    assert pair["planned_m"] > pair["limit_m"] == 24.5
    assert pair["chords_m"] == pytest.approx(24.)
    assert result["kink"]["row_clearance"]["conflicts"] == []
    targeted = result["row_gaps"]
    assert targeted["point_count"] == result["original"]["point_count"] + 1
    assert targeted["added_chainages_m"] == {"A-k-0": [pytest.approx(math.hypot(8., 2.))]}
    assert targeted["row_clearance"]["conflicts"] == []
    text = capsys.readouterr().out
    assert "Row pairs below their minimum gap: 1" in text
    assert "No change to the stake sheet." in text
    assert p.path_of.stakeout_csv.read_bytes() == before

    # The second row has no stakes. Deselecting it should not erase the warning
    # from a comparison with the released sheet.
    write_rows(p, [LineString([(-8, 200), (0, 202), (8, 200)]),
                   LineString([(-.5, 176), (.5, 176)])], mode="bundle", k=[0, 1], selected=[1, 0])
    with pytest.raises(ValueError, match="complete row layer"):
        spans.verification(p.config, True, .1)
    assert p.path_of.stakeout_csv.read_bytes() == before


def test_guidelines_are_not_tree_rows(project):
    p = b_project(project, cell=2.)
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert "row_clearance" not in json.loads((p.path_of.report_dir / "04-stakeout.json").read_text())
    result = spans.verification(p.config, False, .1)
    assert all("row_clearance" not in trial for trial in result["trials"].values())


def test_row_on_a_guideline_keeps_its_planned_curve(project):
    row = LineString([(-8, 200), (0, 202), (8, 200)])
    p = b_project(project, valley_x=175., cell=2., line=row)
    write_config(p, {"pattern.row_spacing_m": 25., "metrics.row_spacing_tol_m": .5,
                     "stakeout.stake_spacing_m": 20.})
    write_blocks(p, [box(-60., 170., 60., 220.)], mode="bundle")
    write_rows(p, [row, LineString([(-.5, 176), (.5, 176)])], mode="bundle")
    write_guide_line(p, 100.)
    assert run_it(p, "stake_out") == 0
    result = spans.verification(p.config, True, .1)
    gap = result["trials"]["original"]["row_clearance"]
    assert gap == {"rows": 2, "staked_rows": 0, "conflicts": []}
    issued = json.loads((p.path_of.report_dir / "09-stakeout.json").read_text())
    assert gap == issued["row_clearance"]
    assert any("No row has its own stakes" in text for text in issued["remarks"])


@pytest.mark.parametrize("spacing", [25., 25.000123])
def test_field_check_after_threshold_change_with_unused_wedge(project, spacing):
    p = b_project(project, cell=2.)
    write_config(p, {"pattern.row_spacing_m": spacing, "bundle.foreign_spacing_in_bundle_build": False,
                     "bundle.wedge_min_spacing_m": float("nan")})
    write_blocks(p, [box(-60., 170., 60., 220.)], mode="bundle")
    write_rows(p, [LineString([(-8, 200), (8, 200)]), LineString([(-8, 175), (8, 175)])], mode="bundle")
    write_guide_line(p, 100.)
    assert run_it(p, "stake_out") == 0
    metrics = field_csv(p, .02)
    write_config(p, {"stakeout.dem_deviation_flag_m": .111})
    assert run_it(p, "stake_out", "--field", metrics) == 0
    write_config(p, {"guidelines.skew_pct": .5})
    assert run_it(p, "stake_out") != 0


def test_existing_shortfall_does_not_recommend_the_drawing(project):
    p = b_project(project, cell=2.)
    write_config(p, {"pattern.row_spacing_m": 25., "metrics.row_spacing_tol_m": .5})
    write_blocks(p, [box(-60., 170., 60., 230.)], mode="bundle")
    write_rows(p, [LineString([(-8, y), (8, y)]) for y in (200, 175, 174)], mode="bundle")
    write_guide_line(p, 100.)
    assert run_it(p, "stake_out") == 0
    issued = json.loads((p.path_of.report_dir / "09-stakeout.json").read_text())
    pair, = issued["row_clearance"]["conflicts"]
    assert pair["planned_m"] == pair["chords_m"] == 1.
    assert pair["a_spans"] == pair["b_spans"] == []
    assert any("already too close" in t for t in issued["remarks"])
    assert all("Follow the planned curves" not in t for t in issued["remarks"])
