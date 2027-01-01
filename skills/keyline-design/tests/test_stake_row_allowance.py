"""Horizontal placement allowances for selected row pairs after step 09."""
import json
import math

import pytest
from shapely import LineString, box

import check_stake_spans as spans
import stake_clearance
from conftest import run_it, write_blocks, write_config, write_rows
from test_stake_clearance import config, rows
from test_stake_out import b_project, write_guide_line


def issued(project, first, second, *, guide=None, mode="bundle", k=(0, 0)):
    p = b_project(project, valley_x=175., cell=2., line=guide or LineString([(-8, 250), (8, 250)]))
    write_config(p, {"pattern.row_spacing_m": 25., "metrics.row_spacing_tol_m": .5,
                     "stakeout.stake_spacing_m": 20.})
    write_blocks(p, [box(-60., 170., 60., 260.)], mode=mode)
    write_rows(p, [first, second], mode=mode, id=["A", "B"], k=list(k))
    write_guide_line(p, 100.)
    assert run_it(p, "stake_out") == 0
    return p


@pytest.mark.parametrize("coincident", [True, False])
def test_raise_gap_once_per_row_with_its_own_stakes_and_keep_the_extra_point(project, coincident):
    a = LineString([(-8, 200), (0, 202), (8, 200)])
    b = LineString([(-.5, 175), (.5, 175)])
    p = issued(project, a, b, guide=b if coincident else None)
    nominal = spans.verification(p.config, True, .1)
    assert nominal == spans.verification(p.config, True, .1, row_allowance=0)
    assert "row_allowance_m" not in nominal and "row_gaps" not in nominal["trials"]

    report = spans.verification(p.config, True, .1, row_allowance=.75)
    assert report["row_allowance_m"] == .75 and report["radius_m"] is None
    trials = report["trials"]
    for mode, old in nominal["trials"].items():
        assert "row_allowance" not in old
        assert trials[mode]["row_clearance"] == old["row_clearance"]
        assert trials[mode]["row_clearance"]["conflicts"] == []
        assert "row_allowance" in trials[mode]
    allowance = trials["original"]["row_allowance"]
    assert allowance["staked_rows"] == (1 if coincident else 2)
    pair, = allowance["conflicts"]
    assert pair["minimum_m"] == 24.5
    assert pair["limit_m"] == (25.25 if coincident else 26.)
    assert pair["a_spans"] == [1] and pair["b_spans"] == ([] if coincident else [1])
    assert pair["chords_m"] == 25. < pair["limit_m"] < pair["planned_m"]
    split = trials["row_gaps"]
    assert split["added_chainages_m"] == {"A": [pytest.approx(math.hypot(8, 2))]}
    assert split["row_allowance"]["conflicts"] == split["row_clearance"]["conflicts"] == []


def test_drawing_falls_short_and_cli_reports_it_without_a_proposal(project, capsys):
    a = LineString([(-8, 200), (8, 200)])
    b = LineString([(-8, 175), (8, 175)])
    p = issued(project, a, b, k=(0, 1))
    target = p.root_dir / "gaps.json"
    assert run_it(p, "check_stake_spans", "--tolerance", ".1", "--row-allowance", ".6", "--target", target,
                  "--minimum-spacing", "1", "--together", "3", "--movement", ".05") == 0
    report = json.loads(target.read_bytes())
    assert report["radius_m"] == .05 and report["row_allowance_m"] == .6
    trials = report["trials"]
    assert "row_gaps" not in trials
    assert trials["original"]["row_clearance"]["conflicts"] == []
    pair, = trials["original"]["row_allowance"]["conflicts"]
    assert pair["chords_m"] == pair["planned_m"] == 25. < pair["limit_m"]
    assert "movement" in trials["with_movement"]
    assert all(t["row_allowance"]["conflicts"] == [pair] for t in trials.values())
    assert "Row pairs below the limit with a 0.6 m allowance per staked row: 1." in capsys.readouterr().out


def test_unstaked_pair_keeps_the_wedge_limit_and_step_07_roundoff_still_applies():
    frame = rows(*(LineString([(0, y), (8, y)]) for y in [0., 4.4999995, 6.4999975]))
    frame["k"] = [0, 1, 2]
    frame["block_id"] = ["one", "one", "two"]
    gap = stake_clearance.check(frame, stake_clearance.limits(config(foreign=True), frame),
                                {"A": frame.geometry.iloc[0]}, allowance=.5)
    pair, = gap["conflicts"]
    assert (pair["a"], pair["b"]) == ("B", "C")
    assert pair["minimum_m"] == pair["limit_m"] == 2.


def test_unavailable_row_check_keeps_other_measurements(project):
    a = LineString([(-8, 200), (8, 200)])
    p = issued(project, a, LineString([(0, 175), (2, 177), (2, 175), (0, 177)]), k=(0, 1))
    trials = spans.verification(p.config, True, .1, row_allowance=.5)["trials"]
    assert "row_gaps" not in trials
    for trial in trials.values():
        assert trial["row_clearance"] == trial["row_allowance"] == {"unavailable": "Row B must be a simple open line."}
        assert trial["point_count"] > 0


@pytest.mark.parametrize("mode,coincident", [("curved", False), ("bundle", True)])
def test_need_bundle_and_a_separately_staked_row(project, mode, coincident):
    a = LineString([(-8, 200), (8, 200)])
    p = issued(project, a, LineString([(-8, 175), (8, 175)]), mode=mode, guide=a if coincident else None, k=(0, 1))
    with pytest.raises(ValueError, match="--row-allowance"):
        spans.verification(p.config, True, .1, row_allowance=.5)


def test_invalid_allowances_leave_no_output(project):
    p = issued(project, LineString([(-8, 200), (8, 200)]), LineString([(-8, 175), (8, 175)]))
    target = p.root_dir / "gaps.json"
    for value in ("nan", "inf", "-1", "1e308"):
        assert run_it(p, "check_stake_spans", "--tolerance", ".1", "--row-allowance", value, "--target", target) == 1
        assert not target.exists()
    for bad in (True, "1", 10**400):
        with pytest.raises(ValueError, match="--row-allowance"):
            spans.verification(p.config, True, .1, row_allowance=bad)


def test_guidelines_have_no_row_pairs(project):
    p = b_project(project, cell=5.)
    assert run_it(p, "stake_out", "--guidelines") == 0
    with pytest.raises(ValueError, match="step 09"):
        spans.verification(p.config, False, .1, row_allowance=.1)
