"""Acceptance tests (`test_common.py`) and further unit tests of the shared module.

The expected numbers come from the parallel offset experiment (measured properties,
tables 6 and 7).
"""
import json
import math
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, box

import common as k
from conftest import run_it, write_config, environment

SCRIPTS = Path(k.__file__).resolve().parent
VALLEY = LineString([(0, 500), (0, 0)])
RIDGES = [LineString([(x, 500), (x, 0)]) for x in (-120, 120)]
BLOCK_A = box(-120, 0, 120, 500)
BLOCK_C = box(-200, 0, 200, 500)


def keyline(f):
    return k.contour_through_point(f, *k.level_coords(0.0, 330.0))


def offset_row(f, line, d, direction, block):
    """Offset, then clip to the block (a block in local coordinates); the longest piece."""
    return k.pieces(k.shift(f, line, d, direction)[0].intersection(k.level_geom(block)))[0]


def y_at_x(line, x):
    g = k.local_geom(line).intersection(LineString([(x, -10), (x, 510)]))
    return shapely.get_coordinates(g)[:, 1]


# --- Acceptance tests ----------------------------------------------------------------------

def test_strong_a_keyline_on_ridge_and_curvature():
    f = k.synthetic_surface("a", d0=10)
    v = keyline(f)
    assert v is not None
    assert y_at_x(v, 120.0) == pytest.approx([205.0], abs=1.0)
    s, p = k.resample_again(v, 10.0)
    R = k.curvature_radii(v, 10.0)
    x, _ = k.local_coords(p[1:-1, 0], p[1:-1, 1])
    assert R[np.argmin(np.abs(x))] == pytest.approx(12.0, abs=3.0)


def test_strong_a_offset_25_m(project):
    p = project("a", d0=10)
    f = p.surface
    ctx = environment(p, [VALLEY], RIDGES, valley_dist=lambda x, y: np.abs(x))
    v = keyline(f)

    down = k.row_metrics(f, offset_row(f, v, 25.0, "down", BLOCK_A), ctx, p.cfg)
    assert down["p90_pct"] == pytest.approx(2.13, abs=0.15)
    assert down["correct_ratio"] == pytest.approx(0.35, abs=0.05)
    assert down["valley_crossing_count"] == 1 and down["valley_crossing_bad_count"] == 0

    up = k.row_metrics(f, offset_row(f, v, 25.0, "up", BLOCK_A), ctx, p.cfg)
    assert up["correct_ratio"] == pytest.approx(0.62, abs=0.05)
    assert up["valley_crossing_bad_count"] >= 1
    assert "valley_crossing" in up["reasons"].split(";")


def test_draining_block_reverses_the_valley_crossing(project):
    """target = "valley" (S-46, step 07: reversed in a draining block): water goes into the
    valley, so the valley crossing must be a local minimum, and the correct direction is
    reversed too. A downhill offset row that is good in a ridge-bound block (local maximum) is
    bad here; the uphill offset row (water flows toward the axis, experiment 2) is fine here."""
    p = project("a", d0=10)
    f = p.surface
    ctx = environment(p, [VALLEY], RIDGES, valley_dist=lambda x, y: np.abs(x))
    v = keyline(f)
    down, up = (offset_row(f, v, 25.0, i, BLOCK_A) for i in ("down", "up"))
    down_ridge, down_valley = (k.row_metrics(f, down, ctx, p.cfg, target=c) for c in ("ridge", "valley"))
    up_ridge, up_valley = (k.row_metrics(f, up, ctx, p.cfg, target=c) for c in ("ridge", "valley"))
    assert down_ridge["valley_crossing_bad_count"] == 0 and down_valley["valley_crossing_bad_count"] == 1
    assert "valley_crossing" in down_valley["reasons"].split(";")
    assert up_ridge["valley_crossing_bad_count"] >= 1 and up_valley["valley_crossing_bad_count"] == 0
    # the outward gradient is in the direction of the target: reversed for a draining block
    ridge_crossing, valley_crossing = down_ridge["crossings"][0], down_valley["crossings"][0]
    assert valley_crossing["outward_backward_pct"] == pytest.approx(-ridge_crossing["outward_backward_pct"])
    assert down_valley["correct_ratio"] == pytest.approx(1.0 - down_ridge["correct_ratio"])


def test_decision_helpers(project):
    p = project("b")
    lines = {"KV1": ("keyline", "valley_shape"), "KV1-C": ("keyline", "shared"),
               "GL1": ("guideline", "-"), "BR1": ("below_ridge", "-")}
    assert k.decided_guideline_ids(p.cfg, lines) == set(lines)
    write_config(p, decisions={"keyline_length": "shared"})
    assert k.keyline_variant(p.cfg, "KV1") == "shared"
    assert k.decided_guideline_ids(p.cfg, lines) == {"KV1-C", "GL1", "BR1"}
    write_config(p, decisions={"keyline_length": {"KV1": "valley_shape"}})
    assert k.keyline_variant(p.cfg, "KV1-C") == "valley_shape"
    assert k.decided_guideline_ids(p.cfg, lines) == {"KV1", "GL1", "BR1"}
    # the keys of guideline_directions decide; the keyline variant must match the decision
    write_config(p, decisions={"guideline_directions": {"KV1": "down", "GL1": "up"}})
    assert k.decided_guideline_ids(p.cfg, lines) == {"KV1", "GL1"}
    assert k.guideline_directions_errors(p.cfg, lines) == []
    write_config(p, decisions={"guideline_directions": {"KV1-C": "down", "GL9": "up", "BR1": "below"}})
    errors = " | ".join(k.guideline_directions_errors(p.cfg, lines))
    assert "KV1-C" in errors and "use KV1 | " in errors and "GL9" in errors and "'below'" in errors


def test_strong_c_50_m_down_and_q90(project):
    p = project("c", ds=0.05)
    f = p.surface
    v = k.contour_through_point(f, *k.level_coords(0.0, 250.0))
    m = k.row_metrics(f, offset_row(f, v, 50.0, "down", BLOCK_C), environment(p), p.cfg)
    assert m["p90_pct"] == pytest.approx(1.04, abs=0.05)
    base = k.pieces(v.intersection(k.level_geom(BLOCK_C)))[0]
    assert k.q90(f, base, 30.0) == pytest.approx(0.21, abs=0.02)


def test_b_flat_slope(project):
    p = project("b")
    f = p.surface
    v = k.contour_through_point(f, *k.level_coords(0.0, 250.0))
    ctx = environment(p, valley_dist=lambda x, y: np.abs(x))
    m = k.row_metrics(f, offset_row(f, v, 25.0, "down", BLOCK_C), ctx, p.cfg)
    assert m["p90_pct"] == pytest.approx(0.0, abs=0.01)
    assert math.isnan(m["correct_ratio"])
    assert m["neutral_ratio"] == 1.0
    assert m["passed"]


def test_gradient_line_on_surface_b():
    f = k.synthetic_surface("b")
    v = k.gradient_line(f, k.level_coords(-200.0, 250.0), 0.005, +1, 300.0)
    assert v is not None and v.length >= 200.0
    _, g = k.window_gradient(k.sampling_step(f, v, 2.0), 30.0)
    assert g.size > 0
    assert np.all(np.abs(100.0 * np.abs(g) - 0.50) <= 0.02)
    assert np.all(g < 0)  # falls in the direction of travel
    back = k.gradient_line(f, k.level_coords(0.0, 250.0), 0.005, -1, 100.0)
    x, y = k.local_coords(*back.coords[-1])
    assert x == pytest.approx(-100.0, abs=0.5) and y == pytest.approx(250.0 - 0.5 / 0.09, abs=0.05)
    assert k.gradient_line(f, k.level_coords(300.0, 250.0), 0.005, 1, 100.0) is None


SMOKE = textwrap.dedent("""
    import sys
    import common as k
    output = sys.argv[1]
    f = k.synthetic_surface("a", d0=10)
    f.write_grid(output + "/a.tif")
    g = k.Surface.open_raster(output + "/a.tif")
    v = k.contour_through_point(g, *k.level_coords(0.0, 330.0))
    row_line = k.pieces(k.shift(g, v, 25.0, "down")[0].intersection(
        k.level_geom(k.box(-120, 0, 120, 500))))[0]
    cfg = {"metrics": {kk: {"value": e} for kk, e in dict(
        sampling_step_m=2.0, window_m=30.0, deadband_percent=0.02,
        direction_min_dist_change_m=5.0, axis_distance_m=25.0, p90_max_pct=1.0,
        max_max_pct=2.0, correct_ratio_min=0.8).items()},
        "equipment": {"min_turning_radius_m": {"value": 10.0}}}
    X, Y = g.grid_xy()
    vdist = k.Surface(abs(k.local_coords(X, Y)[0]), g.transform, g.crs)
    m = k.row_metrics(g, row_line, {"valley_dist": vdist, "valley_lines": [k.level_geom(
        k.LineString([(0, 500), (0, 0)]))]}, cfg)
    m["wkb"] = row_line.wkb_hex
    k.write_json(output + "/metrics.json", m)
    k.write_gpkg(output + "/row_line.gpkg", "rows", [{"id": "A-i-1", "block_id": "A", "mode": "curved",
              "k": 1, "d_m": 25.0, "length_m": row_line.length, "selected": True}], [row_line], g.crs)
""")


def test_smoke_two_runs_are_byte_identical(tmp_path):
    """Synthetic surface -> GeoTIFF -> read back -> contour -> 25 m offset -> gradient; the output
    of two separate processes (GeoTIFF, JSON, GPKG content) is byte identical."""
    env = {**os.environ, "PYTHONPATH": str(SCRIPTS), "PYTHONDONTWRITEBYTECODE": "1"}
    for i in (1, 2):
        (tmp_path / str(i)).mkdir()
        subprocess.run([sys.executable, "-c", SMOKE, str(tmp_path / str(i))], check=True,
                       env=env, cwd=tmp_path)
    for title in ("a.tif", "metrics.json"):
        assert (tmp_path / "1" / title).read_bytes() == (tmp_path / "2" / title).read_bytes(), title
    assert k.file_hash(tmp_path / "1" / "row_line.gpkg") == k.file_hash(tmp_path / "2" / "row_line.gpkg")
    m = json.loads((tmp_path / "1" / "metrics.json").read_text(encoding="utf-8"))
    assert m["p90_pct"] == pytest.approx(2.13, abs=0.15)


# --- Further unit tests of the shared module ------------------------------------------------

def test_contour_orientation_and_upward_side():
    for title, p, point_item in (("a", {"d0": 10}, (0, 330)), ("c", {}, (0, 250)), ("b", {}, (50, 100))):
        f = k.synthetic_surface(title, **p)
        v = k.contour_through_point(f, *k.level_coords(*point_item))
        assert k.upward_side(f, v) == 1, title
        up = k.shift(f, v, 10.0, "up")[0]
        assert np.nanmean(f.z_xy(*shapely.get_coordinates(up).T)) > f.z_xy(*k.level_coords(*point_item))
        assert k.upward_side(f, v.reverse()) == -1


def test_surface_z_xy_bilinear_and_outside_grid():
    f = k.synthetic_surface("c", ds=0.05)
    x, y = 10.25, 260.5
    assert f.z_xy(*k.level_coords(x, y)) == pytest.approx(
        k.synthetic_z("c", x, y, ds=0.05), abs=2e-3)
    assert math.isnan(f.z_xy(*k.level_coords(240.5, 250)))
    assert f.slope_xy(*k.level_coords(0, 250)) == pytest.approx(0.09, abs=1e-6)


def test_skewed_contour_falls():
    f = k.synthetic_surface("b")
    X, Y = f.grid_xy()
    vdist = k.Surface(np.abs(k.local_coords(X, Y)[0]), f.transform, f.crs)
    d = k.skewed(f, vdist, 0.005)
    v = k.contour_through_point(d, *k.level_coords(0.0, 250.0))
    # at x = 100 the line runs 0.5 m lower: dy = 0.5 / 0.09
    assert y_at_x(v, 100.0) == pytest.approx([250.0 - 0.5 / 0.09], abs=0.1)


def test_predict_direction_on_strong_a_keyline():
    f = k.synthetic_surface("a", d0=10)
    X, Y = f.grid_xy()
    vdist = k.Surface(np.abs(k.local_coords(X, Y)[0]), f.transform, f.crs)
    v = keyline(f)
    down = k.predict_direction(f, v, "down", valley_dist=vdist)
    up = k.predict_direction(f, v, "up", valley_dist=vdist)
    assert down["reason"] is True and up["reason"] is False
    x, _ = k.local_coords(down["collect_point_x"], down["collect_point_y"])
    assert abs(x) == pytest.approx(38.0, abs=5.0)  # the steepest zone of the valley side
    assert k.predict_direction(f, v, "down")["reason"] is None


def test_extremes_and_window_gradient():
    s = np.arange(0.0, 10.0)
    g = np.array([-1, -1, 0.00001, 1, 1, 1, -1, -1, -1, -1]) * 0.01
    mins, maxs = k.extreme_values(s, g, 0.0002)
    assert mins == [2.0] and maxs == [5.5]
    m = {"s": np.array([0.0, 10.0, 20.0, 30.0]), "z": np.array([0.0, 1.0, 2.0, 3.0]), "L": 30.0}
    sc, gg = k.window_gradient(m, 20.0)
    assert list(sc) == [10.0, 20.0] and np.allclose(gg, 0.1)
    assert k.window_gradient(m, 40.0)[0].size == 0


def test_row_metrics_short_self_intersecting_banned(project):
    p = project("b")
    f = p.surface
    short = k.level_geom(LineString([(0, 250), (20, 250)]))
    m = k.row_metrics(f, short, environment(p), p.cfg)
    assert "short row" in m["reasons"] and m["passed"]
    loop_ring = k.level_geom(LineString([(0, 250), (100, 250), (100, 260), (50, 240), (50, 270)]))
    m = k.row_metrics(f, loop_ring, environment(p, banned=box(90, 200, 120, 300)), p.cfg)
    reasons = m["reasons"].split(";")
    assert not m["simple"] and "self_intersection" in reasons and "banned" in reasons
    assert not m["passed"]
    assert m["banned_length_m"] > 10


def test_config_load_value_source_missing(project):
    p = project("b")
    assert k.value(p.cfg, "metrics.window_m") == 30.0
    assert k.source(p.cfg, "metrics.window_m") == ("Experiment", "experiment 6")
    assert k.source(p.cfg, "pattern.row_spacing_m")[0] == "Project decision"
    assert k.value(p.cfg, "project.crs") == "EPSG:23700"
    assert k.missing_values(p.cfg) == ["tree_belt.tree_height_m"]
    assert k.missing_values(p.cfg, ["pattern.*", "equipment.*"]) == []
    assert k.decision(p.cfg, "valley_threshold_m2") is None
    write_config(p, {"pattern.row_spacing_m": float("nan")}, {"valley_threshold_m2": 3000.0})
    assert k.missing_values(p.cfg, ["pattern.*"]) == ["pattern.row_spacing_m"]
    assert k.decision(p.cfg, "valley_threshold_m2") == 3000.0
    digest = k.config_digest(p.cfg, ["metrics.window_m"])
    assert digest == {"metrics.window_m": {"value": 30.0, "basis": "Experiment",
                                     "rule": "experiment 6"}}
    path_of = k.file_paths(p.cfg)
    assert path_of.work_dem == Path("raster/work-dem.tif") and path_of.landform.name == "landform.gpkg"
    # unknown key and empty required field: exit code 1
    text_value = p.config.read_text(encoding="utf-8")
    p.config.write_text(text_value.replace("[metrics]\n", "[metrics]\nforeign = 1\n"), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        k.load_config(p.config)
    assert e.value.code == 1
    p.config.write_text(text_value.replace('title = "test"', 'title = ""'), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        k.load_config(p.config)
    assert e.value.code == 1


def test_crs_check(project):
    p = project("b")
    k.check_crs(p.cfg, k.Surface.open_raster(p.path_of.work_dem).crs, "work-dem")
    with pytest.raises(SystemExit) as e:
        k.check_crs(p.cfg, "EPSG:4326", "dem")
    assert e.value.code == 1
    assert k.read_boundary(p.cfg).equals(p.boundary)
    assert k.read_excluded_layers(p.cfg) is None


def test_gpkg_write_read_keeps_other_layers(project):
    p = project("b")
    path_of = p.path_of.landform
    lines = [k.level_geom(LineString([(0, 0.00049), (0, 100)])),
               k.level_geom(LineString([(10, 0), (10, 100)]))]
    recs = [{"id": "V10", "strahler": 2, "primary": False, "length_m": 1.234567},
           {"id": "V2", "strahler": 1, "primary": True, "length_m": 100.0}]
    k.write_gpkg(path_of, "valley_lines", recs, lines, p.crs)
    k.write_gpkg(path_of, "ridge_lines", [], [], p.crs)
    k.write_gpkg(path_of, "valley_lines_k3000", recs[:1], lines[:1], p.crs)
    df = k.read_gpkg(path_of, "valley_lines")
    assert list(df["id"]) == ["V2", "V10"]  # natural sort order
    assert list(df["primary"]) == [1, 0]
    assert df["length_m"].iloc[1] == 1.2346
    assert shapely.get_coordinates(df.geometry.iloc[1])[0, 1] == pytest.approx(250000.0)
    assert math.isnan(df["z_above_m"].iloc[0])
    assert k.gpkg_layers(path_of) == ["ridge_lines", "valley_lines", "valley_lines_k3000"]
    # overwrite: only the named layer changes
    h = k.file_hash(f"{path_of}|ridge_lines")
    k.write_gpkg(path_of, "valley_lines", recs[1:], lines[1:], p.crs)
    assert len(k.read_gpkg(path_of, "valley_lines")) == 1
    assert k.file_hash(f"{path_of}|ridge_lines") == h
    assert k.gpkg_layers(path_of) == ["ridge_lines", "valley_lines", "valley_lines_k3000"]
    # table without geometry, and an unknown field
    k.write_gpkg(p.path_of.metrics, "block_summary", [{"block_id": "A", "row_length_m": 1.0}], None, p.crs)
    assert list(k.read_gpkg(p.path_of.metrics, "block_summary")["block_id"]) == ["A"]
    with pytest.raises(ValueError):
        k.write_gpkg(path_of, "valley_lines", [{"id": "V1", "foreign": 1}], lines[:1], p.crs)


def test_file_hash_is_content_based(project):
    p = project("b")
    g = [k.level_geom(LineString([(0, 0), (0, 100)]))]
    k.write_gpkg(p.path_of.landform, "ridge_lines", [{"id": "G1"}], g, p.crs)
    h1 = k.file_hash(p.path_of.landform)
    k.write_gpkg(p.path_of.landform, "ridge_lines", [{"id": "G1"}], g, p.crs)
    assert k.file_hash(p.path_of.landform) == h1
    k.write_gpkg(p.path_of.landform, "ridge_lines", [{"id": "G2"}], g, p.crs)
    assert k.file_hash(p.path_of.landform) != h1
    assert k.file_hash("no-such.tif") is None


def test_report_and_percent(project):
    p = project("b")
    path_of = k.write_report(p.cfg, "07-measure", {"b": 1.23456789, "a": float("nan"),
                                           "c": np.float64(2.0), "d": [np.int64(3)]})
    assert path_of == Path("gis/keyline/report/07-measure.json")
    assert json.loads(path_of.read_text(encoding="utf-8")) == {"a": None, "b": 1.2346, "c": 2.0,
                                                          "d": [3]}
    assert path_of.read_text(encoding="utf-8").index('"a"') < path_of.read_text(encoding="utf-8").index('"b"')
    assert k.percent(1.234) == "1.23%" and k.percent(float("nan")) == "–"
    assert k.number(2.5, 1) == "2.5"


def test_status_and_project_status(project, capsys):
    p = project("b")
    assert run_it(p, "project_status") == 2  # there is no status file
    k.write_gpkg(p.path_of.landform, "ridge_lines", [{"id": "G1"}],
              [k.level_geom(LineString([(0, 0), (0, 100)]))], p.crs)
    for step, inputs in (("01-prepare", [p.path_of.source_dem, k.value(p.cfg, "project.boundary")]),
                           ("02-landform", [p.path_of.work_dem]),
                           ("03-keypoints", [f"{p.path_of.landform}|ridge_lines"])):
        k.update_status(p.cfg, step, 0, inputs, ["dem.*", "metrics.window_m"],
                          ["dem_accepted"], [p.path_of.work_dem], {"n": 1})
    st = json.loads(p.path_of.status.read_text(encoding="utf-8"))
    e = st["steps"]["02-landform"]
    assert e["status"] == "done" and e["input_sha256"]["raster/work-dem.tif"]
    assert e["config_keys"] == ["dem.*", "metrics.window_m"]
    steps = {x["step"]: x for x in __import__("project_status").check(p.cfg)}
    assert not any(x["stale"] for x in steps.values())
    assert run_it(p, "project_status") == 2  # required steps are missing
    # the input of step 02 changes -> 02 and 03 are stale, 01 is not
    p.surface.write_grid(p.path_of.work_dem, p.surface.z + 1.0)
    steps = {x["step"]: x for x in __import__("project_status").check(p.cfg)}
    assert [steps[x]["stale"] for x in sorted(steps)] == [False, True, True]
    # the configuration changes -> all stale; a decision counts too
    write_config(p, {"dem.buffer_m": 50.0})
    assert all(x["stale"] for x in __import__("project_status").check(p.cfg))
    # a change of basis or rule does not enter the hash
    h = k.config_hash(p.cfg, ["metrics.*"], ["block_layer"])
    p.cfg["metrics"]["window_m"]["basis"] = "other"
    assert k.config_hash(p.cfg, ["metrics.*"], ["block_layer"]) == h
    write_config(p, decisions={"block_layer": "blocks_curved"})
    assert k.config_hash(p.cfg, ["metrics.*"], ["block_layer"]) != h
    capsys.readouterr()


def test_synthetic_terrain_cli(tmp_path, monkeypatch):
    import synthetic_terrain
    monkeypatch.chdir(tmp_path)
    assert synthetic_terrain.main(["--surface", "a", "--d0", "4", "--cell", "2", "--output", "r/a.tif",
                              "--boundary", "h.gpkg"]) == 0
    f = k.Surface.open_raster("r/a.tif")
    assert f.cell == 2.0 and f.z.shape == (251, 241)
    X, Y = f.grid_xy()
    x, y = k.local_coords(X, Y)
    assert np.allclose(f.z, k.synthetic_z("a", x, y, d0=4), atol=1e-4)  # float32
    h = k.read_gpkg("h.gpkg", "boundary")
    assert h.crs.to_epsg() == 23700
    assert k.local_geom(h.geometry.iloc[0]).bounds == (-239.0, 1.0, 239.0, 499.0)
    with pytest.raises(SystemExit) as e:
        synthetic_terrain.main(["--surface", "b", "--d0", "4", "--output", "r/b.tif"])
    assert e.value.code == 1


def test_synthetic_z_parameters():
    assert k.synthetic_z("b", 0.0, 250.0) == 100.0
    assert k.synthetic_z("b", 0.0, 260.0, s=0.4) == pytest.approx(104.0)
    assert k.synthetic_z("c", 240.0, 260.0, ds=0.02) == pytest.approx(101.1)
    # at the keypoint the valley floor is D0 deeper than the ridge
    assert (k.synthetic_z("a", 120.0, 330.0, d0=10) - k.synthetic_z("a", 0.0, 330.0, d0=10)
            == pytest.approx(10.0))
    with pytest.raises(TypeError):
        k.synthetic_z("a", 0.0, 0.0, s=0.1)
    assert k.level_coords(1.0, 2.0) == (650001.0, 250002.0)
    assert k.local_coords(650001.0, 250002.0) == (1.0, 2.0)


def test_moving_mean_length_always_matches_input():
    """The output has the length of the input even if the window is longer than the array; NaN is skipped."""
    v = np.array([1.0, 2.0, np.nan, 4.0, 5.0])
    assert k.moving_mean(v, 1).shape == v.shape
    for win in (2, 3, 5, 7, 12):
        e = k.moving_mean(v, win)
        assert e.shape == v.shape
        assert np.isfinite(e).all()
    # With a short window the result of mode="same" is unchanged.
    assert np.allclose(k.moving_mean(v, 3), [1.5, 1.5, 3.0, 4.5, 4.5])
    # A window covering the whole array gives the mean of the finite values at every sample.
    assert np.allclose(k.moving_mean(v, 12), 3.0)
    assert k.moving_mean(np.array([np.nan, np.nan]), 9).shape == (2,)


# --- Thresholds and units ------------------------------------------------------------------

def test_threshold_sensitivity():
    """A row passes at a threshold T if p90 <= T, max <= 2T (the configured 1 : 2 ratio) and it
    has no reason other than gradient; `p90_only` looks at p90 only."""
    m = [{"length_m": 100.0, "p90_pct": 0.8, "max_pct": 1.5, "reasons": ""},
         {"length_m": 100.0, "p90_pct": 1.4, "max_pct": 3.5, "reasons": "p90;max"},
         {"length_m": 200.0, "p90_pct": 0.5, "max_pct": 0.6, "reasons": "valley_crossing"}]
    e = k.threshold_sensitivity(m, [1.0, 1.5, 2.0], 1.0, 2.0)
    assert [x["passed_length_ratio"] for x in e] == [0.25, 0.25, 0.5]
    assert [x["p90_only_length_ratio"] for x in e] == [0.75, 1.0, 1.0]


def test_units_without_strips_and_merging():
    """A unit boundary does not cut out a strip (only a `UNIT_CUT_M` gap); the main valley cuts,
    a primary one does not; a small piece merges into the neighbour with the longest shared boundary."""
    from shapely.geometry import box as bx
    workable = bx(0, 0, 400, 200)
    main = LineString([(200, 200), (200, 100)])            # ends inside the workable area
    side_valley = LineString([(100, 0), (100, 200)])
    e, res = k.unit_list(workable, [], [(main, False), (side_valley, True)], [], "main", "main", 5000.0, 0.0)
    assert len(e) == 2                                  # the main valley is extended to the boundary
    assert res == pytest.approx(200 * k.UNIT_CUT_M, rel=1e-6)
    assert sum(u["geom"].area for u in e) + res == pytest.approx(workable.area, rel=1e-9)
    # small catchment (a 40 m wide strip): not standalone at the 60 m width threshold
    w = [("W1", bx(0, 0, 40, 200)), ("W2", bx(250, 0, 400, 200))]
    e, _ = k.unit_list(workable, w, [], [], "main", "main", 5000.0, 60.0)
    assert sorted(u["source"] for u in e) == ["catchment W2", "slope_surface"]


def test_correct_ratio_is_robust_on_a_noisy_dtm(project):
    """The correct ratio is a windowed (30 m) measure, not a point-by-point sign: with 3-4 cm
    deterministic noise (the estimated noise of a real DTM) and the smoothing of step 01
    (sigma = 2 m), the correct ratio of the keyline offset 25 m downhill differs by at most 0.05
    from the noise-free one."""
    from scipy.ndimage import gaussian_filter
    from test_noisy_terrain import noise
    p = project("a", d0=10)
    f = p.surface
    x, y = k.local_coords(*f.grid_xy())
    noisy = k.Surface(gaussian_filter(f.z + noise(x, y), 2.0 / f.cell), f.transform, f.crs)
    clean = k.Surface(gaussian_filter(f.z, 2.0 / f.cell), f.transform, f.crs)
    keyline_geom = k.contour_through_point(clean, *k.level_coords(0.0, 330.0))
    keyline_geom = k.pieces(keyline_geom.intersection(k.level_geom(box(-120, 0, 120, 500))))[0]
    row_line = k.shift(clean, keyline_geom, 25.0, "down")[0]
    vdist = k.Surface(np.abs(x), f.transform, f.crs)
    ctx = {"valley_dist": vdist, "valley_lines": [k.level_geom(LineString([(0, 480), (0, 20)]))],
           "ridge_lines": [], "banned": None}
    a = k.row_metrics(clean, row_line, ctx, p.cfg)["correct_ratio"]
    b = k.row_metrics(noisy, row_line, ctx, p.cfg)["correct_ratio"]
    assert abs(a - b) <= 0.05, (a, b)


# --- Row spacing, duplicates, curved character, mode proposal ------------------------------

def test_row_spacing_points_both_sides_and_search():
    from shapely.geometry import LineString as LS
    rows = [LS([(0, y), (300, y)]) for y in (0, 25, 37, 200)]
    t = k.row_spacing_points(rows, 25.0)
    inner = slice(2, -2)
    # the row at 25: 25 m on one side, 12 m on the other
    assert np.nanmin(t[1][inner], axis=0) == pytest.approx([12.0, 25.0]) or \
        np.nanmin(t[1][inner], axis=0) == pytest.approx([25.0, 12.0])
    # the row at 200: the nearest is 163 m away (> 2 * spacing), not measured
    assert np.isnan(t[3]).all()
    s = k.row_spacing_row(t[1], 25.0, 0.5)
    assert s["tight_ratio"] == pytest.approx(1.0, abs=0.02) and s["wide_ratio"] == 0.0
    assert k.row_spacing_fails(s, 0.1)
    s0 = k.row_spacing_row(t[0], 25.0, 0.5)
    assert s0["good_ratio"] == pytest.approx(1.0, abs=0.02) and not k.row_spacing_fails(s0, 0.1)


def test_row_spacing_not_wide_across_an_obstacle():
    from shapely.geometry import LineString as LS, box as bx
    rows = [LS([(0, 0), (300, 0)]), LS([(0, 40), (300, 40)])]
    assert k.row_spacing_row(k.row_spacing_points(rows, 25.0)[0], 25.0, 0.5)["wide_ratio"] > 0.9
    t = k.row_spacing_points(rows, 25.0, obstacle=bx(-10, 10, 310, 30))
    assert np.isnan(t[0]).all()


def test_blocks_without_k0_and_character():
    bl = [{"id": "I1", "direction": "down", "guideline_id": "KV1", "anchor": (10.0, 20.0)},
          {"id": "I2", "direction": "up", "guideline_id": "KV1", "anchor": (10.04, 20.0)},
          {"id": "I3", "direction": "up", "guideline_id": "-", "anchor": (50.0, 60.0)}]
    assert k.blocks_without_k0(bl) == {"I2"}
    j = k.curved_character(bl, [{"block_id": "I1", "d_m": 0.0}, {"block_id": "I2", "d_m": -25.0},
                           {"block_id": "I3", "d_m": 0.0}])
    assert j == {"I1": "truly_curved", "I2": "truly_curved", "I3": "contour_infill"}


def test_mode_suggestion_rule():
    good, bad = {"passed": True}, {"passed": False}
    assert k.mode_suggestion({**good, "character_text": "truly_curved"}, bad) == "curved"
    assert k.mode_suggestion({**good, "character_text": "contour_infill"}, good) == "straight"
    assert k.mode_suggestion({**bad, "character_text": "truly_curved"}, good) == "straight"
    assert k.mode_suggestion({**good, "character_text": "contour_infill"}, bad) == "no_suitable"
    assert k.mode_suggestion(None, None) == "no_suitable"


def test_nearly_same_rows():
    from shapely.geometry import LineString as LS
    a = LS([(0, 0), (100, 0)])
    rows = [a, LS([(0, 0.3), (100, 0.3)]), LS([(0, 25), (100, 25)]), LS([(90, 0.2), (300, 0.2)])]
    pairs = k.nearly_same_rows(rows, ["A-i-0", "B-i-0", "A-i-1", "C-i-0"])
    assert [(x["row_a"], x["row_b"]) for x in pairs] == [("A-i-0", "B-i-0")]


def test_water_flag_segments(project):
    """Water rule flags (`bundle.water_rule_flag_only`): the `metrics.axis_distance_m` stretch on
    the bad side of a bad valley crossing (`toward_valley`), the windows above the thresholds
    merged and clipped to the line (`above_p90`, `above_max`); the good side and a good crossing
    do not flag."""
    p = project("b")
    tt = float(k.value(p.cfg, "metrics.axis_distance_m"))
    h = float(k.value(p.cfg, "metrics.window_m")) / 2.0
    m = {"crossings": [
            {"type_name": "valley", "s_m": 100.0, "bad": True,
             "outward_backward_pct": -0.5, "outward_forward_pct": 0.5},
            {"type_name": "valley", "s_m": 150.0, "bad": False,
             "outward_backward_pct": 0.5, "outward_forward_pct": 0.5}],
         "segments": [{"s_m": 10.0, "gradient_pct": 1.5}, {"s_m": 20.0, "gradient_pct": -2.5},
                       {"s_m": 60.0, "gradient_pct": 0.5},
                       {"s_m": 185.0, "gradient_pct": float("nan")}]}
    output = k.water_flag_segments(m, 190.0, p.cfg)
    # thresholds of the base configuration: p90 1%, max 2%; the window is 30 m
    assert (float(k.value(p.cfg, "metrics.p90_max_pct")),
            float(k.value(p.cfg, "metrics.max_max_pct"))) == (1.0, 2.0)
    assert output == [(100.0 - tt, 100.0, "toward_valley"), (0.0, 20.0 + h, "above_p90"),
                  (20.0 - h, 20.0 + h, "above_max")]


def test_bilinear_neighbour_with_exactly_zero_weight():
    z = np.array([[1., 3., 4.], [np.nan, np.nan, 8.]])
    with np.errstate(invalid="raise"):
        m = k._bilinear(z, [0., 0., 0., .5, 1., 1., 1e-12, .5, -1.], [0., .5, 2., 2., 2., .5, 0., 1., 0.])
    np.testing.assert_equal(m, [1., 2., 4., 6., 8., np.nan, np.nan, np.nan, np.nan])
    assert k._bilinear(z[:1,:], 0., 1.5) == 3.5
    assert k._bilinear(z[:,-1:], .5, 0.) == 6.
