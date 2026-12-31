"""Acceptance tests of `draw_guidelines.py` (step 04).

The inputs are written onto the synthetic surface by the conftest helpers: on surface (a) the
valleys are at x = 0 and x = ±239, the ridges at x = ±120, the catchment of the middle valley is
|x| ≤ 120; the keypoint is (0; 330).
"""
import json
import math

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, Point, box

import common as k
from conftest import (run_it, write_workable_area, write_ridge_lines, write_excluded, write_config, write_keypoints,
                      write_layer, write_valley_distance, write_valley_lines, write_catchments)

VALLEYS = [LineString([(0, 480), (0, 20)]), LineString([(-239, 499), (-239, 1)]),
           LineString([(239, 499), (239, 1)])]
RIDGES = [LineString([(-120, 480), (-120, 20)]), LineString([(120, 480), (120, 20)])]
FULL_DECISION = {"keypoints": ["V1-A1"], "keyline_length": "shared",
                 "guideline_directions": {"KV1-C": "down"}}


def a_project(project, d0=10.0, decisions=None):
    """Surface (a) with the step 03 output: valleys, ridges, catchment, workable area, valley
    distance and the keypoint candidates (in the neighbouring valleys A1 is at (±239; 330))."""
    p = project("a", d0=d0, decisions=decisions)
    write_valley_lines(p, VALLEYS)
    write_ridge_lines(p, RIDGES)
    write_catchments(p, [box(-120, 0, 120, 500)], ["V1"])
    write_workable_area(p)
    write_valley_distance(p, lines=VALLEYS)
    write_keypoints(p, [Point(0, 330), Point(-239, 330), Point(239, 330)],
                 id=["V1-A1", "V2-A1", "V3-A1"], valley_id=["V1", "V2", "V3"])
    return p


def lines(p):
    df = k.read_gpkg(p.path_of.guidelines, "start_lines")
    return {r.id: r for r in df.itertuples()}


def test_a_strong_keyline(project):
    p = a_project(project, decisions=FULL_DECISION)
    assert run_it(p, "draw_guidelines") == 0
    v = lines(p)
    assert set(v) == {"KV1", "KV1-C", "BR1", "BR2"}

    # valley_shape: the ends are where the curvature changes sign, |x| = 40 ± 5 m
    va = v["KV1"]
    assert va.variant == "valley_shape" and va.type_name == "keyline"
    x = shapely.get_coordinates(k.local_geom(va.geometry))[[0, -1], 0]
    assert sorted(np.abs(x)) == pytest.approx([40.0, 40.0], abs=5.0)
    assert x[0] * x[-1] < 0

    # shared: contour deviation ≤ 0.05 m, and both neighbouring valleys are in keyline position
    shared = v["KV1-C"]
    m = k.sampling_step(p.surface, shared.geometry, 1.0)
    assert np.nanmax(np.abs(m["z"] - shared.z_m)) <= 0.05
    met = k.read_gpkg(p.path_of.guidelines, "shared_intersections")
    assert sorted(met.valley_id) == ["V2", "V3"]
    assert (met.guideline_id == "KV1-C").all()
    assert np.abs(met.dz_m).max() <= 0.1
    assert (met.keyline_position == 1).all()

    # q90, prediction, estimated block depth (experiment statements 1, 2 and 6)
    assert shared.q90_per_km == pytest.approx(1.62, abs=0.15)
    assert shared.predicted_down_ok == 1 and shared.predicted_up_ok == 0
    assert shared.d_estimated_m == pytest.approx(6.0, abs=1.5)
    assert shared.proposed_direction == "both"
    assert "up:" in shared.warning            # the prediction for the suggested "up" is bad
    assert shared.stakeout_status == "plan"
    assert (shared.anchor_x, shared.anchor_y) == pytest.approx(k.level_coords(0.0, 330.0))

    # below_ridge: suggested upward, reaches the neighbouring valleys
    for ridge_id in ("BR1", "BR2"):
        g = v[ridge_id]
        assert g.type_name == "below_ridge" and g.proposed_direction == "up"
        xs = sorted(np.abs(shapely.get_coordinates(k.local_geom(g.geometry))[[0, -1], 0]))
        assert xs == pytest.approx([0.0, 239.0], abs=2.0)


def test_a_gentle_q90(project):
    p = a_project(project, d0=4.0, decisions=FULL_DECISION)
    assert run_it(p, "draw_guidelines") == 0
    assert lines(p)["KV1-C"].q90_per_km == pytest.approx(0.66, abs=0.07)


def test_no_output_without_decision(project):
    p = a_project(project)
    assert run_it(p, "draw_guidelines") == 3
    assert not p.path_of.guidelines.exists()


def test_both_variants_without_length_and_direction_decision(project, capsys):
    p = a_project(project, decisions={"keypoints": ["V1-A1"]})
    assert run_it(p, "draw_guidelines") == 3
    v = lines(p)
    assert {v["KV1"].variant, v["KV1-C"].variant} == {"valley_shape", "shared"}
    output = capsys.readouterr().out
    assert "decisions.keyline_length" in output and "decisions.guideline_directions" in output


def test_two_runs_are_identical(project):
    p = a_project(project, decisions=FULL_DECISION)
    assert run_it(p, "draw_guidelines") == 0
    first = k.file_hash(p.path_of.guidelines)
    assert run_it(p, "draw_guidelines") == 0
    assert k.file_hash(p.path_of.guidelines) == first
    status = k.read_status(p.cfg)["steps"]["04-guidelines"]
    assert status["status"] == "done"


def test_bad_input(project):
    p = a_project(project, decisions=FULL_DECISION)
    write_config(p, decisions={"keypoints": ["V9-A1"]})
    assert run_it(p, "draw_guidelines") == 1
    write_config(p, decisions={"keypoints": ["V1-A1"]})
    p.path_of.valley_distance_raster.unlink()
    assert run_it(p, "draw_guidelines") == 1


def test_decision_forms(project):
    """For a keyline `guideline_directions` must name the variant given by `keyline_length`
    (references/steps.md); the `keyline_length` table is keyed by the base id of the keyline."""
    p = a_project(project, decisions={**FULL_DECISION, "guideline_directions": {"KV1": "down"}})
    assert run_it(p, "draw_guidelines") == 1
    write_config(p, decisions={"keyline_length": {"KV1": "valley_shape"}})
    assert run_it(p, "draw_guidelines") == 0
    write_config(p, decisions={"keyline_length": {"KV1-C": "shared"}})
    assert run_it(p, "draw_guidelines") == 1


def test_guideline_skewed(project):
    """`b` plane slope (9%), guide point (0; 250), 0.5% skew: at x = 100 the guideline runs
    0.5 m lower (Δy = 0.5 / 0.09), and downward is suggested (M-10)."""
    p = project("b", config={"guidelines.skew_pct": 0.5},
                decisions={"guide_points": ["GP1"], "guideline_directions": {"GL1": "down"}})
    write_valley_lines(p, [VALLEYS[0]])
    write_ridge_lines(p, [])
    write_catchments(p, [], [])
    write_workable_area(p)
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_keypoints(p, [])
    write_layer(p, "keypoint", "guide_point_candidates", [Point(0, 250)], id="GP1",
             method="lowest", z_m=100.0)
    assert run_it(p, "draw_guidelines") == 0
    v = lines(p)
    assert set(v) == {"GL1"}
    guideline = v["GL1"]
    assert guideline.type_name == "guideline" and guideline.proposed_direction == "down"
    assert guideline.skew_pct == pytest.approx(0.5)
    g = k.local_geom(guideline.geometry).intersection(LineString([(100, 0), (100, 500)]))
    assert g.y == pytest.approx(250.0 - 0.5 / 0.09, abs=0.1)
    assert not math.isnan(guideline.q90_per_km)


def test_identical_below_ridge_lines_are_merged(project):
    """The lowest points (y = 250) of two mirrored ridges (x = ±120) are equally high. If the
    middle valley line starts below the contour of the two points (y = 200), the contour does not
    cross it, so both ridges would give the same line (BR1 = BR2). One is kept, the second ridge
    goes into the `merged_below_ridge` report field."""
    import json
    p = a_project(project, decisions=FULL_DECISION)
    write_valley_lines(p, [LineString([(0, 200), (0, 20)])] + VALLEYS[1:])
    write_ridge_lines(p, [LineString([(-120, 480), (-120, 250)]),
                       LineString([(120, 480), (120, 250)])])
    run_it(p, "draw_guidelines")
    ridge_contours = [r for r in lines(p).values() if r.type_name == "below_ridge"]
    assert len(ridge_contours) == 1, [r.id for r in ridge_contours]
    ridge_contour = ridge_contours[0]
    g = k.local_geom(ridge_contour.geometry)
    assert g.bounds[0] < -120 and g.bounds[2] > 120          # runs across both ridges
    report = json.loads((p.path_of.report_dir / "04-guidelines.json").read_text(encoding="utf-8"))
    merged = report["merged_below_ridge"]
    assert list(merged) == [ridge_contour.id] and len(merged[ridge_contour.id]) == 1
    assert merged[ridge_contour.id][0] != ridge_contour.source_id


# --- Stable ids, scope of the contour condition, end of the output -------------------------------

def test_line_ident():
    import draw_guidelines as output
    assert output.line_ident("keyline", "V5") == "KV5"
    assert output.line_ident("guideline", "GP2") == "GL2"
    assert output.line_ident("guideline", "RE1") == "GL-RE1"
    assert output.line_ident("below_ridge", "G17") == "BR17"


def test_stable_ids_after_removing_a_keypoint(project):
    """A keyline id comes from the valley of the keypoint (V3-A1 → KV3), independent of the order
    of the decision list: after removing a keypoint the ids and geometry of the other lines do not
    change, and an old decision points to the same line."""
    p = a_project(project, decisions={"keypoints": ["V1-A1", "V2-A1", "V3-A1"]})
    assert run_it(p, "draw_guidelines") == 3
    before = lines(p)
    assert {"KV1", "KV1-C", "KV2", "KV2-C", "KV3", "KV3-C"} <= set(before)
    assert before["KV3"].source_id == "V3-A1" and before["KV2"].source_id == "V2-A1"
    write_config(p, decisions={"keypoints": ["V2-A1", "V3-A1"], "keyline_length": "valley_shape",
                           "guideline_directions": {"KV3": "down"}})
    assert run_it(p, "draw_guidelines") == 0
    after = lines(p)
    assert "KV1" not in after and after["KV3"].source_id == "V3-A1"
    assert after["KV3"].geometry.equals(before["KV3"].geometry)
    assert after["KV2"].source_id == "V2-A1"
    # A below_ridge id is that of its ridge (G1 → BR1, G2 → BR2).
    assert {r.source_id: i for i, r in after.items() if r.type_name == "below_ridge"} == \
        {"G1": "BR1", "G2": "BR2"}


def test_two_keypoints_in_one_valley_is_an_error(project):
    p = a_project(project)
    write_keypoints(p, [Point(0, 330), Point(0, 300)], id=["V1-A1", "V1-B"], valley_id="V1")
    write_config(p, decisions={"keypoints": ["V1-A1", "V1-B"]})
    assert run_it(p, "draw_guidelines") == 1


def test_contour_condition_applies_to_chosen_lines_only(project):
    """The contour condition (code 2) applies to chosen lines only; the deviation of the other
    lines is information. Here the tolerance is 0, so every line exceeds it."""
    import json
    p = a_project(project, decisions=FULL_DECISION)
    write_config(p, {"guidelines.contour_tol_m": 0.0})
    assert run_it(p, "draw_guidelines") == 2
    report = json.loads((p.path_of.report_dir / "04-guidelines.json").read_text(encoding="utf-8"))
    assert report["contour_bad"] == ["KV1-C"]
    assert set(report["contour_bad_not_decided"]) == {"KV1", "BR1", "BR2"}
    assert report["decided_lines"] == ["KV1-C"]
    # If only the lines not chosen exceed the tolerance, the code is 0.
    write_config(p, {"guidelines.contour_tol_m": 0.05})
    assert run_it(p, "draw_guidelines") == 0


def test_simplification_shrinks_to_the_tolerance(project):
    """If the simplified line deviates more than the tolerance, the simplification tolerance is
    halved; the deviation of the written line stays within the limit. Surface `a`, the contour of
    the keypoint (y = 330)."""
    import draw_guidelines as output
    p = project("a", d0=10)
    level = float(p.surface.z_xy(*k.level_coords(0.0, 330.0)))
    v = k.contour_through_point(p.surface, *k.level_coords(0.0, 330.0))
    large = output.level_deviation(p.surface, v.simplify(2.0, preserve_topology=True), level)
    assert large > 0.05
    line, e, t = output.simplify_line(p.surface, v, level, 2.0, 0.05)
    assert e <= 0.05 and t < 2.0
    assert output.level_deviation(p.surface, line, level) == pytest.approx(e)


def test_todo_and_left_out_point_at_end_of_output(project, capsys):
    """Every stop and unmet condition is at the end of the output, in one place: the missing
    decision keys with an example, and the reason of the keypoint left out (outside the workable
    area)."""
    p = a_project(project, decisions={"keypoints": ["V1-A1", "V2-A1"]})
    write_workable_area(p, box(-200, 1, 200, 499))       # V2-A1 (x = −239) stays outside
    assert run_it(p, "draw_guidelines") == 3
    output = capsys.readouterr().out.rstrip().splitlines()
    finish_end = output[output.index("=" * 72):]
    assert finish_end[-1] == "Step 04 stopped (decision needed) (3)."
    assert any(s.startswith("Not met: V2-A1: the keypoint is not on the workable area") for s in finish_end)
    assert any("without_keypoint" in s for s in finish_end)
    assert any(s.strip().startswith("keyline_length = { value = { KV1 = ") for s in finish_end)
    assert any(s.strip().startswith("guideline_directions = { value = { KV1-C = ") for s in finish_end)


def _excluded_keypoint_project(project, on_workable_area, decisions=FULL_DECISION):
    """Surface (a), keypoint V1-A1 (0; 330) inside the excluded strip of an outer layer (road)
    (x −15…15, y 320…340), another excluded patch (building, x 60…80) in the way of the keyline."""
    p = a_project(project, decisions=decisions)
    road_strip, building = box(-15, 320, 15, 340), box(60, 300, 80, 360)
    excluded = shapely.union_all([k.level_geom(road_strip), k.level_geom(building)])
    write_workable_area(p, p.boundary.difference(excluded), local=False)
    write_excluded(p, [road_strip, building])
    write_keypoints(p, [Point(0, 330), Point(-239, 330), Point(239, 330)],
                 id=["V1-A1", "V2-A1", "V3-A1"], valley_id=["V1", "V2", "V3"],
                 on_workable_area=[on_workable_area, True, True])
    return p, k.level_geom(road_strip), k.level_geom(building)


def test_keyline_from_a_keypoint_kept_in_an_excluded_area(project, capsys):
    """A keypoint that step 03 marked workable (`on_workable_area` = 1) but that lies in an
    excluded area (`in_excluded_strip` or `decisions.keypoint_in_excluded_area`): the keyline
    starts from the keypoint and runs through its excluded area; other excluded areas (the
    building) still cut it. The length inside the excluded area is in the report and output."""
    p, road_strip, building = _excluded_keypoint_project(project, True)
    assert run_it(p, "draw_guidelines") == 0
    v = lines(p)
    assert {"KV1", "KV1-C"} <= set(v)
    P = shapely.Point(k.level_coords(0.0, 330.0))
    for i in ("KV1", "KV1-C"):
        assert v[i].geometry.distance(P) <= p.cell, i
        assert v[i].geometry.intersection(road_strip).length > 25.0, i
        assert v[i].geometry.intersection(building.buffer(-0.5)).length == 0.0, i
    report = json.loads((p.path_of.report_dir / "04-guidelines.json").read_text(encoding="utf-8"))
    o = {x["id"]: x for x in report["lines"]}
    for i in ("KV1", "KV1-C"):                       # the contour curving in the valley: > 30 m
        assert o[i]["in_excluded_area_m"] == pytest.approx(
            v[i].geometry.intersection(road_strip).length, abs=0.1), i
    assert report["left_out"] == []
    finish_end = capsys.readouterr().out.split("=" * 72)[-1]
    assert "keypoint V1-A1 is in an excluded area" in finish_end


def test_touching_excluded_area_next_to_keypoint_still_cuts(project):
    """Only the excluded polygon containing the keypoint joins the clip area: a touching
    neighbour (the exclusion reasons are disjoint but touch), within one cell of the keypoint,
    still cuts the keyline."""
    p, _, _ = _excluded_keypoint_project(project, True)
    road_strip, neighbor = box(-15, 320, 0.5, 340), box(0.5, 322, 45, 338)   # the keypoint is x = 0
    excluded = shapely.union_all([k.level_geom(road_strip), k.level_geom(neighbor)])
    write_workable_area(p, p.boundary.difference(excluded), local=False)
    write_excluded(p, [road_strip, neighbor])
    assert run_it(p, "draw_guidelines") == 0
    v = lines(p)
    sz = k.level_geom(neighbor).buffer(-0.5)
    for i in ("KV1", "KV1-C"):
        assert v[i].geometry.intersection(sz).length == 0.0, i


def test_keypoint_in_excluded_area_without_flag_is_left_out(project, capsys):
    """If step 03 marked the keypoint as not workable (`on_workable_area` = 0), there is no
    keyline and the point is left out."""
    p, _, _ = _excluded_keypoint_project(project, False,
                                   decisions={"keypoints": ["V1-A1"], "keyline_length": "shared"})
    assert run_it(p, "draw_guidelines") == 3
    assert "KV1" not in lines(p) and "KV1-C" not in lines(p)
    finish_end = capsys.readouterr().out.split("=" * 72)[-1]
    assert "V1-A1: the keypoint is not on the workable area" in finish_end


def test_malformed_decision_does_not_overwrite_output(project, capsys):
    """With a malformed decision (code 1) `guidelines.gpkg` is not rewritten: the check runs
    before writing. The error message also names the keypoint left out."""
    p = a_project(project, decisions=FULL_DECISION)
    assert run_it(p, "draw_guidelines") == 0
    before = set(lines(p))
    write_config(p, decisions={"keypoints": ["V1-A1", "V2-A1"],
                           "guideline_directions": {"KV1-C": "down", "KV9-C": "down"}})
    capsys.readouterr()
    assert run_it(p, "draw_guidelines") == 1
    assert set(lines(p)) == before                 # KV2 was not added: not rewritten
    # The reason of the point left out is in the error: V2-A1 outside, the decision naming KV2-C bad.
    write_workable_area(p, box(-200, 1, 200, 499))
    write_config(p, decisions={"guideline_directions": {"KV1-C": "down", "KV2-C": "down"}})
    capsys.readouterr()
    assert run_it(p, "draw_guidelines") == 1
    output = capsys.readouterr()
    text_value = output.out + output.err
    assert "unknown guideline: KV2-C" in text_value
    assert "V2-A1: the keypoint is not on the workable area" in text_value
    assert set(lines(p)) == before


def test_output_summarises_below_ridge_lines(project, capsys):
    """The keyline gets a detail line, a `below_ridge` not chosen only the summary; the block
    depth warning appears once, in the final block; the JSON holds every line."""
    p = a_project(project, decisions=FULL_DECISION)
    write_config(p, {"pattern.row_spacing_m": 100.0})          # every line's block depth is smaller
    assert run_it(p, "draw_guidelines") == 0
    output = capsys.readouterr().out.splitlines()
    assert any(s.startswith("KV1-C (keyline, shared") for s in output)
    assert not any(s.startswith(("BR1 (", "BR2 (")) for s in output)
    assert sum(s.startswith("Not detailed: 2 lines (2 below_ridge)") for s in output) == 1
    warn_mask = [s for s in output if "smaller than the row spacing" in s]
    assert len(warn_mask) == 1 and output.index(warn_mask[0]) > output.index("=" * 72)
    assert "4 of 4 lines: KV1, KV1-C; 2 more lines" in warn_mask[0]
    report = json.loads(p.path_of.report_dir.joinpath("04-guidelines.json").read_text(encoding="utf-8"))
    ridge_contours = {o["id"]: o for o in report["lines"] if o["type_name"] == "below_ridge"}
    assert set(ridge_contours) == {"BR1", "BR2"}
    assert all("q90_per_km" in o and "min_R_m" in o and o["d_below_row_spacing"] for o in ridge_contours.values())


def test_chosen_below_ridge_gets_a_detail_line(project, capsys):
    decision = {**FULL_DECISION, "guideline_directions": {"KV1-C": "down", "BR1": "up"}}
    p = a_project(project, decisions=decision)
    assert run_it(p, "draw_guidelines") == 0
    output = capsys.readouterr().out.splitlines()
    assert any(s.startswith("BR1 (below_ridge") for s in output)
    assert not any(s.startswith("BR2 (") for s in output)
    assert any(s.startswith("Not detailed: 1 lines (1 below_ridge)") for s in output)
