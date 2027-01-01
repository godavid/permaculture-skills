"""Separate synthetic checks of pass trimming, loss accounting and valley flags."""
import json

import geopandas as gpd
import pytest
from shapely.geometry import LineString, box

import common as k
import draw_passes as m
import draw_variant as v
from conftest import run_it
from test_draw_guidelines import a_project


def row_pair(a):
    return gpd.GeoDataFrame([
        {"id": str(i), "block_id": "A", "k": i, "geometry": g}
        for i, g in enumerate([a, a.offset_curve(25, quad_segs=16)])], crs="EPSG:32633")


def test_rim_remeasure_and_length_balance():
    g = LineString([(0, 0), (200, 0)])
    rim = box(95, 2.998, 105, 20).boundary
    log = {}
    a, b = m.cut_rim(g, rim, 3, log)
    assert min(a.distance(rim), b.distance(rim)) >= 3
    assert a.length + b.length + log["rim_remeasure"]["length_m"] == pytest.approx(200)
    assert list(m.cut_rim(g, None, 3, log)) == [g]


def test_exact_row_spacing_and_missing_number(project):
    p = project("b")
    p.cfg["metrics"]["row_spacing_tol_m"]["value"] = 0.
    rows = row_pair(LineString([(0, 0), (240, 0)]))
    args = (box(-5, -5, 245, 30), box(300, 300, 310, 310), 5, p.cfg)
    assert len(m.design_it(rows, *args)) == 5
    for key_of in ("id", "block_id", "k"):
        with pytest.raises(ValueError, match="unique row ID"):
            m.design_it(rows.assign(**{key_of: None}), *args)


def test_log_keeps_the_base_and_length_balance(project):
    """On five parallel passes a 15 m forbidden strip and a 17.5 m short remainder drop out."""
    p = project("b")
    rows = row_pair(LineString([(0, 0), (240, 0)]))
    args = (rows, box(-5, -5, 245, 30), box(20, -5, 30, 30), 5, p.cfg)
    base = m.design_it(*args, original_buffer=True)
    log = {}
    measured = m.design_it(*args, skip=log, original_buffer=True)
    assert base.equals(measured) and base.equals(m.design_it(*args, curve_cut=True, original_buffer=True))
    assert measured.id.tolist() == [f"m{i:04d}" for i in range(1, 6)]
    assert log == {"outside_workable_strip": {"n_items": 5, "length_m": 75.0},
                     "short": {"n_items": 5, "length_m": 87.5}}
    assert sum(measured.length) + sum(x["length_m"] for x in log.values()) == 5 * 240


def test_half_machine_width_at_corners_too(project):
    p = project("b")
    rows = row_pair(LineString([(0, 0), (240, 0)]))
    forbidden = box(90, 5.85, 110, 12.41)
    args = (rows, box(-5, -5, 245, 30), forbidden, 5, p.cfg)
    assert m.design_it(*args, original_buffer=True).distance(forbidden).min() < 2.5
    assert m.design_it(*args).distance(forbidden).min() >= 2.5


def test_curve_cut_and_remeasure(project):
    """From the tight passes around the right angle, two straight parts are usable."""
    p = project("b")
    rows = row_pair(LineString([(0, 0), (120, 0), (120, -120)]))
    args = (rows, box(-10, -130, 170, 40), box(180, 180, 190, 190), 5, p.cfg, m.STEPS)
    complete, part_no = {}, {}
    base = m.design_it(*args, skip=complete)
    cut = m.design_it(*args, skip=part_no, curve_cut=True)
    assert len(cut) > len(base)
    assert sum(cut.length) > sum(base.length)
    assert 0 < part_no["tight_curve"]["length_m"] < complete["tight_curve"]["length_m"]
    assert all(g.length >= 40 and g.is_simple for g in cut.geometry)
    assert all(min(k.curvature_radii(g, d)) >= 10 for g in cut.geometry for d in m.STEPS)
    assert sum(cut.length) + sum(x["length_m"] for x in part_no.values()) == pytest.approx(
        sum(base.length) + sum(x["length_m"] for x in complete.values()))


def test_short_remainder_does_not_pass():
    g = LineString([(0, 0), (20, 0), (20, 130)])
    log = {}
    good = list(m.cut_curve(g, 10, 15, m.STEPS, log))
    assert len(good) == 1 and good[0].length >= 40
    assert log["short_remainder"]["n_items"] == 1 and log["tight_curve"]["n_items"] == 1
    assert good[0].length + sum(x["length_m"] for x in log.values()) == pytest.approx(g.length)


def test_pass_and_tree_row_measured_the_same(project):
    """The pattern crosses the valley from two sides, and once near the end of a pass."""
    p = a_project(project)
    passes = gpd.GeoDataFrame([
        {"id": str(i), "geometry": k.level_geom(LineString([(x, 330), (100, 330)]))}
        for i, x in enumerate([-100, -5])], crs=p.crs)
    mark = v.pass_metrics(p.cfg, p.surface, passes)
    ctx = {"valley_dist": k.read_raster(p.cfg, p.path_of.valley_distance_raster),
           "valley_lines": k.geoms_list(k.read_gpkg(p.path_of.landform, "valley_lines"))}
    per_pass = [k.row_metrics(p.surface, g, ctx, p.cfg) for g in passes.geometry]
    summary_data = k.merged_metrics(per_pass)
    assert mark["gradient"]["p90_pct"] == pytest.approx(summary_data["p90"])
    assert mark["gradient"]["max_pct"] == pytest.approx(summary_data["max"])
    assert mark["valley"]["n_items"] == mark["valley"]["flagged_count"] == 2
    assert mark["valley"]["two_sided_metrics_count"] == 1
    assert mark["valley"]["incomplete"][0]["pass_id"] == "1"
    assert mark["water_flag"]["length_m"]["toward_valley"] == pytest.approx(
        3 * k.value(p.cfg, "metrics.axis_distance_m"))
    info = json.loads((p.path_of.report_dir / "passes.json").read_text())
    for row_line, pattern in zip(info["passes"], per_pass):
        assert row_line["p90_pct"] == pytest.approx(pattern["p90_pct"], abs=1e-4)
        assert row_line["flags"] and "passed" not in row_line


def test_curve_cut_only_with_a_new_pass(project):
    p = project("b")
    for options in ([], ["--pass-spacing", 5, "--metrics-only"]):
        assert run_it(p, "draw_variant", "--target", "trial", "--tree-spacing", 5,
                      "--pass-curve-cut", *options) == 1


def test_short_kink_cut_is_independent_of_direction():
    g = LineString([(0., .021), (0., 0.), (100., 0.), (100., -.022)])
    log = {}
    assert m.cut_end_stub(g, 12., .02, log) is g and not log
    new = m.cut_end_stub(g, 12., .05, log)
    assert list(new.coords) == [(0., 0.), (100., 0.)]
    assert m.cut_end_stub(g.reverse(), 12., .05, {}).reverse().equals_exact(new, 0.)
    assert g.covers(new) and log["end_stub"]["n_items"] == 2
    assert log["end_stub"]["length_m"] == pytest.approx(g.length-new.length)
    straight = LineString([(0., 0.), (.01, 0.), (100., 0.)])
    assert m.cut_end_stub(straight, 12., .05, log) is straight


def test_the_two_ends_cannot_cut_into_each_other():
    g = LineString([(0., 0.), (0., .01), (.01, .01)])
    log = {}
    assert m.cut_end_stub(g, 12., .05, log).is_empty
    assert log["end_stub"]["length_m"] == pytest.approx(g.length)


def test_protect_both_rows_without_changing_pass_spacing(project):
    p = project("b")
    p.cfg["equipment"]["max_width_m"]["value"] = 4
    p.cfg["pattern"]["row_spacing_m"]["value"] = 20
    rows = row_pair(LineString([(0, 0), (240, 0)]))
    rows.loc[1, "geometry"] = LineString([(0, 20), (240, 20)])
    args = (rows, box(-5, -5, 245, 30), box(300, 300, 310, 310), 4, p.cfg)
    assert len(m.design_it(*args)) == 5
    keep = m.design_it(*args, row_setback=3.5, smoothing=True, continuous=True)
    assert sorted(g.centroid.y for g in keep.geometry) == pytest.approx([6, 10, 14])
    assert len(m.design_it(*args, row_setback=8)) == 1
    for value in (-1, float("nan"), True, 8.01):
        with pytest.raises(ValueError, match="setback"):
            m.design_it(*args, row_setback=value)


def test_pass_row_setback_flag_requires_new_passes(project):
    p = project("b")
    for options in ([], ["--pass-spacing", 5, "--metrics-only"]):
        assert run_it(p, "draw_variant", "--target", "test", "--tree-spacing", 5,
                      "--pass-row-setback", 1, *options) == 1
