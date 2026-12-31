"""Acceptance tests of step 07 (`measure_rows.py`).

The inputs are made by the functions of `common` and the helpers of conftest: the rows are
contours offset with `common.shift`, clipped to the block. The expected numbers come from the
control tables (experiments 1, 2, 6, 7).
"""
import json
import math

import numpy as np
import pyogrio
import pytest
import shapely
from shapely.geometry import LineString, box

import common as k
from conftest import (write_blocks, write_decision, write_headlands, run_it, write_ridge_lines, write_guidelines,
                      write_excluded, write_rows, write_valley_distance, write_valley_lines)

VALLEY = LineString([(0, 500), (0, 0)])
RIDGES = [LineString([(x, 500), (x, 0)]) for x in (-120, 120)]
A_BLOCK = box(-120, 0, 120, 500)
C_BLOCK = box(-200, 0, 200, 500)


def write_input(p, block, valleys=(VALLEY,), ridges=tuple(RIDGES),
               valley_dist=lambda x, y: np.abs(x)):
    """Every input of step 07 except the rows (in local coordinates)."""
    write_valley_lines(p, list(valleys))
    write_ridge_lines(p, list(ridges))
    write_excluded(p, [])
    write_valley_distance(p, valley_dist)
    write_guidelines(p, [LineString([(-100, 330), (100, 330)])])
    write_blocks(p, [block])
    write_headlands(p, [])


def offset_rows(p, y0, dists, direction, block):
    """The contour through (0; y0) offset by the given distances, clipped to the block (the longest
    piece), in projected coordinates."""
    f = p.surface
    v = k.contour_through_point(f, *k.level_coords(0.0, y0))
    return [k.pieces(k.shift(f, v, d, direction)[0].intersection(k.level_geom(block)))[0]
            for d in dists]


def metrics_items(p):
    df = k.read_gpkg(p.path_of.metrics, "row_metrics_items")
    return {r.row_id: r for r in df.itertuples()}


def reasons(r):
    return set(r.reasons.split(";")) if r.reasons else set()


# --- Acceptance tests --------------------------------------------------------------------------

def test_a_strong_keyline_downslope(project):
    p = project("a", d0=10)
    write_input(p, A_BLOCK)
    write_rows(p, offset_rows(p, 330.0, [25.0, 50.0, 75.0], "down", A_BLOCK), k=[1, 2, 3],
           local=False)
    assert run_it(p, "measure_rows") == 2
    m = metrics_items(p)
    assert set(m) == {"A-i-1", "A-i-2", "A-i-3"}
    for r in m.values():
        assert r.valley_crossing_count == 1 and r.valley_crossing_bad_count == 0
    r = m["A-i-1"]
    assert r.p90_pct == pytest.approx(2.13, abs=0.15)
    assert r.correct_ratio == pytest.approx(0.35, abs=0.05)
    assert r.passed == 0 and r.accepted == 0
    # The correct ratio is informative (default 0): the 0.35 of the textbook keyline pattern is not
    # a fault (experiment 1, M-E4); the failing water direction condition is the valley crossing.
    assert "p90" in reasons(r) and "correct_ratio" not in reasons(r)
    assert "valley_crossing" not in reasons(r)
    # the spacing from the parallel offset is 25 m (pattern.row_spacing_m of the fixture)
    assert m["A-i-2"].row_spacing_min_m == pytest.approx(25.0, abs=0.05)
    assert m["A-i-2"].row_spacing_max_m == pytest.approx(25.0, abs=0.05)
    # the report gives the reason and number per row
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    s1 = next(s for s in mark["rows"] if s["row_id"] == "A-i-1")
    assert s1["reason_numbers"]["p90"]["threshold_pct"] == 1.0
    assert s1["reason_numbers"]["p90"]["measured_pct"] == pytest.approx(r.p90_pct, abs=1e-3)
    assert mark["open_decision"] == "deviations_accepted"
    assert mark["config"]["metrics.p90_max_pct"]["basis"] == "Experiment"
    status = json.loads(p.path_of.status.read_text(encoding="utf-8"))
    assert status["steps"]["07-measure"]["status"] == "failed"
    # segments and collection points were made (experiment 1: water collects on the valley side)
    segments = k.read_gpkg(p.path_of.metrics, "row_segments")
    assert set(segments.direction) <= {"correct", "neutral", "bad"} and len(segments) > 100
    assert len(k.read_gpkg(p.path_of.metrics, "collect_points")) >= 1
    block_table = k.read_gpkg(p.path_of.metrics, "block_summary")
    assert list(block_table.block_id) == ["A"] and block_table.passed_length_ratio[0] == 0.0


def test_a_strong_keyline_upslope(project):
    p = project("a", d0=10)
    write_input(p, A_BLOCK)
    write_rows(p, offset_rows(p, 330.0, [25.0, 50.0, 75.0], "up", A_BLOCK), k=[1, 2, 3],
           local=False)
    assert run_it(p, "measure_rows") == 2
    m = metrics_items(p)
    for r in m.values():
        assert r.valley_crossing_bad_count >= 1
        assert "valley_crossing" in reasons(r)
    assert m["A-i-1"].correct_ratio == pytest.approx(0.62, abs=0.05)


def test_c_strong_50_m(project):
    p = project("c", ds=0.05)
    write_input(p, C_BLOCK, valleys=(), ridges=(), valley_dist=lambda x, y: np.full_like(x, np.nan))
    write_rows(p, offset_rows(p, 250.0, [50.0], "down", C_BLOCK), k=[2], local=False)
    run_it(p, "measure_rows")
    r = metrics_items(p)["A-i-2"]
    assert r.p90_pct == pytest.approx(1.04, abs=0.05)


def test_b_flat_slope_passes(project):
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_rows(p, offset_rows(p, 250.0, [25.0], "down", C_BLOCK), k=[1], local=False)
    assert run_it(p, "measure_rows") == 0
    r = metrics_items(p)["A-i-1"]
    assert r.p90_pct <= 0.01
    assert r.neutral_ratio == 1.0
    assert math.isnan(r.correct_ratio)
    assert r.passed == 1 and r.reasons in ("", None)


def test_self_intersecting_row_and_acceptance(project):
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    straight = LineString([(-150, 250), (150, 250)])
    # The loop is 100 m from the straight line (the spacing search reaches 2 · 25 m), so that it
    # does not count in the spacing of the straight row (spacing is measured independent of blocks).
    loop_ring = LineString([(0, 360), (100, 360), (100, 370), (50, 350), (50, 380)])
    write_rows(p, [straight, loop_ring], k=[0, 5])
    assert run_it(p, "measure_rows") == 2
    r = metrics_items(p)["A-i-5"]
    assert r.simple == 0 and r.passed == 0 and "self_intersection" in reasons(r)
    assert metrics_items(p)["A-i-0"].passed == 1

    write_decision(p, "deviations_accepted", [{"row_id": "A-i-5", "reason": "test: manual stakeout"}])
    assert run_it(p, "measure_rows") == 0
    r = metrics_items(p)["A-i-5"]
    assert r.accepted == 1 and r.passed == 0
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    assert mark["plan"]["accepted_count"] == 1 and mark["plan"]["noncompliant_count"] == 0
    assert mark["open_decision"] is None


# --- More tests --------------------------------------------------------------------------------

def test_row_spacing_outside_tolerance(project):
    """Three contour rows on surface b with 25 m and 26 m between them: 26 m is outside 25 ± 0.5 m,
    so the two rows concerned fail and the first does not."""
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_rows(p, [LineString([(-150, y), (150, y)]) for y in (250, 275, 301)], k=[0, 1, 2])
    assert run_it(p, "measure_rows") == 2
    m = metrics_items(p)
    assert m["A-i-0"].row_spacing_min_m == pytest.approx(25.0, abs=1e-3)
    assert m["A-i-0"].passed == 1
    assert m["A-i-1"].row_spacing_max_m == pytest.approx(26.0, abs=1e-3)
    assert "row_spacing" in reasons(m["A-i-1"]) and "row_spacing" in reasons(m["A-i-2"])


def test_forbidden_headland(project):
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_headlands(p, [box(100, 200, 200, 300)])
    write_rows(p, [LineString([(-150, 250), (150, 250)])], k=[0])
    assert run_it(p, "measure_rows") == 2
    r = metrics_items(p)["A-i-0"]
    assert "banned" in reasons(r) and r.passed == 0


def test_headland_boundary_is_not_forbidden(project):
    """A row lying on the headland boundary of the neighbouring block only touches the strip: not
    forbidden (step 06 too measures with a polygon shrunk by 0.01 m)."""
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_headlands(p, [box(-150, 250, 150, 260)])
    write_rows(p, [LineString([(-150, 250), (150, 250)])], k=[0])
    assert run_it(p, "measure_rows") == 0
    r = metrics_items(p)["A-i-0"]
    assert "banned" not in reasons(r) and r.passed == 1


def test_acceptance_in_one_form_only(project):
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_rows(p, [LineString([(-150, 250), (150, 250)])], k=[0])
    for bad in (["A-i-0"], {"A-i-0": "reason"}, [{"row_id": "A-i-0", "reason": ""}]):
        write_decision(p, "deviations_accepted", bad)
        assert run_it(p, "measure_rows") == 1


def test_missing_turning_radius_needs_decision(project):
    p = project("b", config={"equipment.min_turning_radius_m": float("nan")})
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_rows(p, [LineString([(-150, 250), (150, 250)])], k=[0])
    assert run_it(p, "measure_rows") == 3
    assert p.path_of.metrics.exists()


def test_two_runs_identical(project):
    p = project("a", d0=10)
    write_input(p, A_BLOCK)
    write_rows(p, offset_rows(p, 330.0, [25.0, 50.0], "down", A_BLOCK), k=[1, 2], local=False)

    def snapshot():
        output = {}
        for r in k.gpkg_layers(p.path_of.metrics):
            df = pyogrio.read_dataframe(p.path_of.metrics, layer=r)
            geom = [shapely.to_wkb(g) for g in df.geometry] if "geometry" in df else []
            output[r] = (df.drop(columns="geometry", errors="ignore").to_json(), geom)
        output["report"] = (p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8")
        return output

    run_it(p, "measure_rows")
    first = snapshot()
    run_it(p, "measure_rows")
    assert snapshot() == first
    assert set(first) >= {"row_metrics_items", "row_segments", "collect_points", "block_summary"}


def test_bad_input(project):
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    assert run_it(p, "measure_rows") == 1                      # no pattern.gpkg
    g = k.level_geom(LineString([(-150, 250), (150, 250)]))
    k.write_gpkg(p.path_of.pattern, "rows", [{"id": "A-i-0", "block_id": "A", "mode": "curved", "k": 0,
                                     "selected": True}], [g], "EPSG:3857")
    write_headlands(p, [])
    assert run_it(p, "measure_rows") == 1                      # wrong projection
    write_rows(p, [LineString([(-150, 250), (150, 250)])], block_id="Z", k=[0])
    assert run_it(p, "measure_rows") == 1                      # unknown block


def test_correct_ratio_limit_only_if_project_sets_it(project):
    """A value set in `metrics.correct_ratio_min` (e.g. 0.8, M-E4: Pavlov 70–80%) fails the row."""
    p = project("a", d0=10, config={"metrics.correct_ratio_min": 0.8})
    write_input(p, A_BLOCK)
    write_rows(p, offset_rows(p, 330.0, [25.0], "down", A_BLOCK), k=[1], local=False)
    run_it(p, "measure_rows")
    assert "correct_ratio" in reasons(metrics_items(p)["A-i-1"])


def test_threshold_sensitivity_in_report(project):
    """One run of step 07 reports the share of passed row length at the
    `metrics.sensitivity_thresholds_pct` limits; the share does not fall as the limit grows, and at
    the configured limit it equals `passed_length_ratio`."""
    p = project("a", d0=10)
    write_input(p, A_BLOCK)
    write_rows(p, offset_rows(p, 330.0, [25.0, 50.0, 75.0], "down", A_BLOCK), k=[1, 2, 3],
           local=False)
    run_it(p, "measure_rows")
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    e = mark["plan"]["threshold_sensitivity"]
    assert [x["threshold_pct"] for x in e] == [1.0, 1.5, 2.0, 3.0]
    a = [x["passed_length_ratio"] for x in e]
    assert a == sorted(a)
    assert e[0]["passed_length_ratio"] == pytest.approx(mark["plan"]["passed_length_ratio"])
    assert e[-1]["max_threshold_pct"] == pytest.approx(6.0)
    assert mark["blocks"][0]["threshold_sensitivity"][0]["threshold_pct"] == 1.0


# --- Spacing independent of blocks, repeated row, curved character -----------------------------

def test_row_spacing_12_m_at_block_boundary(project):
    """Two neighbouring blocks, both with rows 25 m apart, but at the block boundary the two outer
    rows are only 12 m apart. A measurement inside the block (k ± 1) would miss this; the
    block-independent one fails both boundary rows with `row_spacing`, the others pass."""
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_blocks(p, [box(-200, 190, 200, 231), box(-200, 231, 200, 275)])
    rows = [LineString([(-150, y), (150, y)]) for y in (200, 225, 237, 262)]
    write_rows(p, rows, block_id=["A", "A", "B", "B"], k=[0, 1, 0, 1],
           id=["A-i-0", "A-i-1", "B-i-0", "B-i-1"])
    assert run_it(p, "measure_rows") == 2
    m = metrics_items(p)
    for s in ("A-i-1", "B-i-0"):
        assert "row_spacing" in reasons(m[s]), s
        assert m[s].row_spacing_min_m == pytest.approx(12.0, abs=1e-3)
        assert m[s].row_spacing_bad_ratio == pytest.approx(1.0, abs=0.02)
    for s in ("A-i-0", "B-i-1"):
        assert "row_spacing" not in reasons(m[s]) and m[s].passed == 1, s
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    e = mark["plan"]["row_spacing_distribution"]
    assert e["p10_m"] == pytest.approx(12.0, abs=1e-3)
    assert e["p90_m"] == pytest.approx(25.0, abs=1e-3)
    assert e["within_tol_length_ratio"] == pytest.approx(0.5, abs=0.01)
    assert e["tight_length_ratio"] == pytest.approx(0.5, abs=0.01)
    s = next(x for x in mark["rows"] if x["row_id"] == "A-i-1")
    assert s["reason_numbers"]["row_spacing"]["tight_ratio"] == pytest.approx(1.0, abs=0.02)
    assert {b["block_id"]: b["row_spacing_distribution"]["p10_m"] for b in mark["blocks"]} == \
        pytest.approx({"A": 12.0, "B": 12.0}, abs=0.01)


def test_wide_spacing_and_outer_row(project):
    """A row whose next one is 30 m away on one side: the wide spacing (uncovered strip) fails too;
    a row beyond the search distance (2 · row spacing) does not count."""
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_rows(p, [LineString([(-150, y), (150, y)]) for y in (200, 230, 290)], k=[0, 1, 2])
    run_it(p, "measure_rows")
    m = metrics_items(p)
    assert "row_spacing" in reasons(m["A-i-0"]) and "row_spacing" in reasons(m["A-i-1"])
    assert m["A-i-1"].row_spacing_max_m == pytest.approx(60.0, abs=1e-3) or \
        m["A-i-1"].row_spacing_max_m == pytest.approx(30.0, abs=1e-3)
    # the row at 290 is 60 m away (> 50 m): it has no facing row and does not fail on spacing
    assert "row_spacing" not in reasons(m["A-i-2"])
    assert math.isnan(m["A-i-2"].row_spacing_p50_m)


def test_nearly_same_row_pair_in_report(project):
    """The same line as the row of two blocks: the report names the pair, and the unique row length is
    half."""
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_blocks(p, [box(-200, 200, 200, 250), box(-200, 150, 200, 200)])
    v = LineString([(-150, 200), (150, 200)])
    write_rows(p, [v, v], block_id=["A", "B"], k=[0, 0], id=["A-i-0", "B-i-0"])
    assert run_it(p, "measure_rows") == 2
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    assert [(x["row_a"], x["row_b"]) for x in mark["plan"]["nearly_same_row_pairs"]] == \
        [("A-i-0", "B-i-0")]
    assert mark["plan"]["unique_row_length_m"] == pytest.approx(300.0, abs=0.5)
    assert mark["plan"]["row_length_m"] == pytest.approx(600.0, abs=0.5)
    assert any("A-i-0 and B-i-0" in x for x in mark["warnings_list"])
    assert "row_spacing" in reasons(metrics_items(p)["A-i-0"])


def test_curved_character_summary(project):
    """A truly curved block (two row slots from one baseline) and a contour infill (one row) count
    separately in the plan summary."""
    p = project("b")
    write_input(p, C_BLOCK, valleys=(), ridges=())
    write_blocks(p, [box(-200, 190, 200, 240), box(-200, 240, 200, 300)],
             anchor_x=[650000.0, 650000.0], anchor_y=[250200.0, 250275.0])
    rows = [LineString([(-150, y), (150, y)]) for y in (200, 225, 275)]
    write_rows(p, rows, block_id=["A", "A", "B"], k=[0, 1, 0], d_m=[0.0, 25.0, 0.0],
           id=["A-i-0", "A-i-1", "B-i-0"])
    run_it(p, "measure_rows")
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    j = mark["plan"]["curved_character"]
    assert j["truly_curved"]["block_count"] == 1 and j["truly_curved"]["row_length_m"] == \
        pytest.approx(600.0, abs=0.5)
    assert j["contour_infill"]["block_count"] == 1
    assert {b["block_id"]: b["character_text"] for b in mark["blocks"]} == \
        {"A": "truly_curved", "B": "contour_infill"}


# --- Separate tree row and rip; foreign spacing ------------------------------------------------

def _tree_row_rip_input(p, rip_x1):
    """A bundle-pattern tree row on the flat `b` surface: x ∈ [−150; 0] on the contour (y = 250), then
    upwards on the parabola y = 250 + 0.002 · x² to x = 200 (the gradient grows outwards, p90 goes
    above 3%; the curve radius is ≥ 250 m). The rip is the part x ≤ rip_x1 of the tree row."""
    from conftest import write_guidelines as add_guidelines
    write_valley_lines(p, [])
    write_ridge_lines(p, [])
    write_excluded(p, [])
    write_valley_distance(p, lambda x, y: np.abs(x))
    add_guidelines(p, [LineString([(-100, 330), (100, 330)])])
    write_headlands(p, [])
    write_blocks(p, [box(-200, 150, 220, 400)], mode="bundle", guideline_id="-", direction="-", id=["K1"])
    xs = np.linspace(-150, 200, 351)
    tree_row = LineString(np.column_stack([xs, 250 + 0.002 * np.clip(xs, 0, None) ** 2]))
    write_rows(p, [tree_row], block_id="K1", mode="bundle", k=[0], id=["K1-k0"])
    xs = xs[xs <= rip_x1]
    rip = LineString(np.column_stack([xs, 250 + 0.002 * np.clip(xs, 0, None) ** 2]))
    k.write_gpkg(p.path_of.pattern, "rips", [{"id": "K1-k0-S1", "row_id": "K1-k0", "block_id": "K1",
                                      "k": 0, "length_m": rip.length}],
              [k.level_geom(rip)], p.crs)
    return tree_row, rip


@pytest.mark.parametrize("fs, rip_x1, expected_code, expected_reasons", [
    (False, 50, 2, {"p90"}),     # off, the tree row (the row) carries the gradient: fails
    (True, 50, 0, set()),        # separate: the rip (x ≤ 50) is gentle, the tree row is informative
    (True, 200, 2, {"p90"}),     # the rip runs on the steep part too: the rip fails
])
def test_tree_row_rip_measurement(project, fs, rip_x1, expected_code, expected_reasons):
    """With a separate tree row and rip, step 07 measures the water rule (here p90) on the rip
    pieces, not on the tree row; the failing reason of the rip goes into the reasons of the row."""
    p = project("b", config={"metrics.p90_max_pct": 3.0, "metrics.max_max_pct": 15.0,
                             "bundle.separate_tree_row_and_rip": fs})
    _tree_row_rip_input(p, rip_x1)
    assert run_it(p, "measure_rows") == expected_code
    assert reasons(metrics_items(p)["K1-k0"]) - {"short row"} == expected_reasons
    mark = json.loads((p.path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    if fs:
        sm = k.read_gpkg(p.path_of.metrics, "rip_metrics_items")
        assert list(sm["rip_id"]) == ["K1-k0-S1"]
        assert bool(sm["passed"].iloc[0]) == (not expected_reasons)
        assert mark["plan"]["tree_row_rip"]["rip_count"] == 1
        assert metrics_items(p)["K1-k0"].p90_pct > 3.0   # the tree row gradient is informative
    else:
        assert "tree_row_rip" not in mark["plan"]
        assert "rip_metrics_items" not in k.gpkg_layers(p.path_of.metrics)


def test_rip_off_the_tree_row_is_an_error(project):
    """The rip is part of the tree row: if it runs 1 m beside it, exit code 1."""
    p = project("b", config={"bundle.separate_tree_row_and_rip": True})
    _, rip = _tree_row_rip_input(p, 50)
    k.write_gpkg(p.path_of.pattern, "rips", [{"id": "K1-k0-S1", "row_id": "K1-k0", "block_id": "K1",
                                      "k": 0, "length_m": rip.length}],
              [k.level_geom(LineString(np.asarray(rip.coords) + [0.0, 1.0]))], p.crs)
    assert run_it(p, "measure_rows") == 1


@pytest.mark.parametrize("l3, expected_failing", [(True, set()), (False, {"K1-k1", "K2-k0"})])
def test_foreign_spacing_in_bundle_build_measurement(project, l3, expected_failing):
    """L3: between every pair of different bundles the minimum spacing is
    bundle.wedge_min_spacing_m (12.5 m), without the infill mark too (the K2 row 15 m from the outer
    K1 row); off, the full rule: both fail."""
    p = project("b", config={"bundle.wedge_min_spacing_m": 12.5, "bundle.foreign_spacing_in_bundle_build": l3})
    write_input(p, box(-200, 150, 200, 300), valleys=(), ridges=())
    write_blocks(p, [box(-200, 150, 200, 300)] * 2, mode="bundle", guideline_id="-", direction="-",
             id=["K1", "K2"])
    write_rows(p, [LineString([(-150, y), (150, y)]) for y in (200, 225, 240)],
           block_id=["K1", "K1", "K2"], mode="bundle", k=[0, 1, 0],
           id=["K1-k0", "K1-k1", "K2-k0"])
    assert run_it(p, "measure_rows") == (2 if expected_failing else 0)
    m = metrics_items(p)
    assert {s for s, r in m.items() if "row_spacing" in reasons(r)} == expected_failing
