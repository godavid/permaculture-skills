"""Acceptance tests of `find_keypoints.py` (step 03).

The expected positions are computed from the formula of surface `a` (L = 50 m).
The valley line (x = 0, y 480 → 20) and the ridges (x = ±120) are written by the test.
"""
import json

import math

import numpy as np
import pytest
import shapely
from scipy.optimize import brentq, minimize_scalar
from shapely.geometry import LineString, box

import common as k
import find_keypoints as kc
from conftest import (write_decision, run_it, write_workable_area, write_ridge_lines, write_excluded, write_config,
                      write_flow, write_valley_lines, write_raster, local_grid)
from test_noisy_terrain import NOISE

VALLEY = LineString([(0, 480), (0, 20)])
RIDGES = [LineString([(x, 500), (x, 0)]) for x in (-120, 120)]


def _flow(x, y):
    """Simple catchment area (m²): grows downhill, largest on the valley axis."""
    return (500.0 - y) * (240.0 - np.abs(x))


def _flow_a(x, y):
    """Catchment area (m²) matching the valley of surface `a`: 0 above the valley head (y ≈ 450),
    below it grows downhill, largest on the axis. The valley head is thus inside the boundary, and
    the trace going up from the top of the valley line (`trace_valley_head`) stops at it."""
    return np.maximum(450.0 - y, 0.0) * (240.0 - np.abs(x))


def _a_project(project, d0, valley=VALLEY):
    p = project("a", d0=d0)
    write_valley_lines(p, [valley])
    write_ridge_lines(p, RIDGES)
    write_flow(p, _flow_a)
    return p


def _candidates(p):
    df = k.read_gpkg(p.path_of.keypoint, "keypoint_candidates")
    output = {}
    for r in df.itertuples():
        x, y = k.local_coords(r.geometry.x, r.geometry.y)
        output[r.id] = {**r._asdict(), "x": x, "y": y}
    return output


def _report(p):
    return json.loads((p.path_of.report_dir / "03-keypoints.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("d0, a1_y, a1_r", [(10.0, 337.0, 0.47), (4.0, 341.0, 0.69)])
def test_surface_a_candidates(project, d0, a1_y, a1_r):
    p = _a_project(project, d0)
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    assert abs(j["V1-C"]["y"] - 387.0) <= 5
    assert abs(j["V1-B"]["y"] - 329.0) <= 5
    assert abs(j["V1-A1"]["y"] - a1_y) <= 6
    assert abs(j["V1-A1"]["ratio_r"] - a1_r) <= 0.05
    for cand_id in ("V1-C", "V1-B", "V1-A1"):
        assert abs(j[cand_id]["x"]) < 0.01
    # A and B are below C, so there is no "lies above" remark.
    assert "lies above C" not in (j["V1-A1"]["remark"] or "")
    assert "lies above C" not in (j["V1-B"]["remark"] or "")
    # Every candidate carries the measured numbers needed for the decision.
    for r in j.values():
        for field_name in ("z_m", "s_m", "gradient_above_pct", "gradient_below_pct", "ratio_r",
                     "R_ridge", "R_shoulder"):
            assert np.isfinite(r[field_name]), (r["id"], field_name)
    assert j["V1-B"]["R_ridge"] >= 1.0
    # Rank is the order downward from the valley head (T-17): a higher rank is lower down.
    a = sorted((r for r in j.values() if r["type_name"] == "A"), key=lambda r: r["rank"])
    assert [r["id"] for r in a] == [f"V1-A{i}" for i in range(1, len(a) + 1)]
    assert all(r1["s_m"] < r2["s_m"] for r1, r2 in zip(a, a[1:]))
    # The profile table runs downward from the valley head in 2 m steps.
    sz = k.read_gpkg(p.path_of.keypoint, "valley_profiles")
    assert len(sz) == 231 and sz["s_m"].min() == 0.0
    assert not len(k.read_gpkg(p.path_of.keypoint, "guide_point_candidates"))


# --- Turning points computed from the surface formula, independently of the script ------------

S_A = 0.08          # base slope of surface `a`; on the ridge (x = ±120, c = 0) z = 100 + S·y


def _z_a(d0):
    return lambda x, y: k.synthetic_z("a", x, y, d0=d0)


def _y_at_level(z, x, level):
    """The y where the surface reaches the level at x (the slope is monotonic in y)."""
    return brentq(lambda y: z(x, y) - level, -800.0, 1500.0)


def _shoulder(z, level, fraction=0.5, x_ridge=120.0):
    """The shoulder on a contour: at `fraction` of the arc length between the valley (x = 0) and
    the ridge (x = 120). Returns (x, y)."""
    xs = np.linspace(0.0, x_ridge, 481)
    ys = np.array([_y_at_level(z, x, level) for x in xs])
    curve = np.r_[0.0, np.cumsum(np.hypot(np.diff(xs), np.diff(ys)))]
    xq = float(np.interp(fraction * curve[-1], curve, xs))
    return xq, _y_at_level(z, xq, level)


def _strip_R(z, upper, lower):
    """R_ridge and R_shoulder of one contour strip from the formula, as step 03 defines them:
    spacing along the line in the valley and on the ridge, at the shoulder in the upstream
    direction of the valley (+y)."""
    valley_spacing = _y_at_level(z, 0.0, upper) - _y_at_level(z, 0.0, lower)
    ridge_spacing = (upper - lower) / S_A
    xq, yq = _shoulder(z, lower)
    shoulder_spacing = _y_at_level(z, xq, upper) - yq
    return valley_spacing / ridge_spacing, valley_spacing / shoulder_spacing


def _analytic(d0, h=1.0, y_head=480.0):
    """Downward from the valley head (y_head), the first strip of interval h where R ≥ 1 after a
    strip with R < 1 (R_ridge and R_shoulder), and the continuous turning points (h → 0): valley
    gradient = S (ridge), or = the gradient of the shoulder in +y. Returns a dict."""
    z = _z_a(d0)
    output = {}
    for i, field_name in enumerate(("ridge", "shoulder")):
        level = math.floor(z(0.0, y_head) / h) * h
        was_below = False
        while True:
            R = _strip_R(z, level, level - h)[i]
            if R < 1:
                was_below = True
            elif was_below:
                output[f"B_{field_name}_z"] = level
                output[f"B_{field_name}_y"] = _y_at_level(z, 0.0, level)
                break
            level -= h

    def dzdy(x, y, e=1e-4):
        return (z(x, y + e) - z(x, y - e)) / (2 * e)

    y_g = brentq(lambda y: dzdy(0.0, y) - S_A, 250.0, 420.0)
    output.update(turn_ridge_y=y_g, turn_ridge_z=z(0.0, y_g))

    def R_shoulder_continuous(level):
        xq, yq = _shoulder(z, level)
        return dzdy(xq, yq) / dzdy(0.0, _y_at_level(z, 0.0, level))

    z_v = brentq(lambda t: R_shoulder_continuous(t) - 1.0, z(0.0, 300.0), z(0.0, 360.0))
    output.update(turn_shoulder_z=z_v, turn_shoulder_y=_y_at_level(z, 0.0, z_v))
    # A1: minimum of r(y) = gradient(y − L … y) / gradient(y … y + L) on the axis (L = 50 m).
    L = 50.0
    r = minimize_scalar(lambda y: (z(0, y) - z(0, y - L)) / (z(0, y + L) - z(0, y)),
                        bounds=(300.0, 380.0), method="bounded", options={"xatol": 1e-3})
    output.update(A1_y=float(r.x), A1_z=z(0.0, float(r.x)), A1_r=float(r.fun))
    return output


@pytest.mark.parametrize("d0", [10.0, 4.0])
def test_b_and_shoulder_at_the_turning_point(project, d0):
    """The B candidate (R_ridge) and the crossing by R_shoulder against the turning points from
    the surface formula. The script's strips agree with those computed from the formula (the level
    of B exactly, its place ± 2 m). B is a strip boundary (the upper level of the first R ≥ 1
    strip), so the continuous turning point is at most one contour interval away.
    Computed values (`_analytic`): strong: ridge turning point y = 330.0, z = 116.40 m, B =
    116 m (y = 324.9); shoulder y = 331.0, z = 116.48 m, crossing 116 m. Gentle: ridge y = 330.0,
    z = 122.40 m, B = 122 m; shoulder y = 336.6, z = 122.96 m, crossing 123 m."""
    an = _analytic(d0)
    p = _a_project(project, d0)
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    v = _report(p)["valleys"][0]
    # B (R_ridge), 1 m contour interval.
    assert j["V1-B"]["z_m"] == pytest.approx(an["B_ridge_z"], abs=1e-6)
    assert abs(j["V1-B"]["y"] - an["B_ridge_y"]) <= 2.0
    assert abs(an["turn_ridge_z"] - an["B_ridge_z"]) <= 1.0
    assert abs(j["V1-B"]["y"] - an["turn_ridge_y"]) <= 8.0
    # The crossing by R_shoulder.
    crossing = v["R_shoulder_crossing_per_contour_interval"][k.number(1.0, 1)]
    _, y_v = k.local_coords(crossing["x"], crossing["y"])
    assert crossing["z_m"] == pytest.approx(an["B_shoulder_z"], abs=1e-6)
    assert abs(y_v - an["B_shoulder_y"]) <= 2.0
    assert abs(an["turn_shoulder_z"] - an["B_shoulder_z"]) <= 1.0
    assert abs(y_v - an["turn_shoulder_y"]) <= 8.0
    # Strength by the rule, from the difference of A1 and B computed from the formula.
    dz = abs(j["V1-A1"]["z_m"] - j["V1-B"]["z_m"])
    assert abs(dz - abs(an["A1_z"] - an["B_ridge_z"])) <= 0.1
    assert j["V1-A1"]["strength"] == j["V1-B"]["strength"] == ("strong" if dz <= 1 else "weak")
    assert j["V1-C"]["strength"] == "-"
    assert v["strength"] == j["V1-B"]["strength"]
    # All three contour intervals have a B, and the strip tables are there.
    assert set(v["B_per_contour_interval"]) == {k.number(h, 1) for h in (0.5, 1.0, 2.0)}
    assert all(v["B_per_contour_interval"][h] is not None for h in v["B_per_contour_interval"])
    assert all(len(v["strips"][h]) > 0 for h in v["strips"])
    status = json.loads(p.path_of.status.read_text(encoding="utf-8"))
    assert status["steps"]["03-keypoints"]["status"] == "stopped"


def test_valley_head_extension(project):
    """The step 02 valley line starts at the valley threshold (y ≈ 340 at 3000 m²). The profile is
    extended to the valley head (y ≈ 449) along the flow accumulation raster, giving the same
    candidates as on the full valley line."""
    full = _a_project(project, 10.0)
    assert run_it(full, "find_keypoints") == 3
    full_candidates = _candidates(full)
    p = _a_project(project, 10.0, valley=LineString([(0, 340), (0, 20)]))
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    v = _report(p)["valleys"][0]
    assert abs(v["valley_head_extension_m"] - 109.0) <= 2.0
    assert abs(k.local_coords(v["valley_head_x"], v["valley_head_y"])[1] - 449.5) <= 1.0
    for cand_id in ("V1-C", "V1-B", "V1-A1"):
        assert abs(j[cand_id]["y"] - full_candidates[cand_id]["y"]) <= 2.0, cand_id
        assert abs(j[cand_id]["x"]) < 0.01
    assert j["V1-B"]["z_m"] == full_candidates["V1-B"]["z_m"]


def test_surface_b_guide_point(project):
    p = project("b")
    write_valley_lines(p, [])
    write_ridge_lines(p, [])
    write_flow(p, _flow)
    assert run_it(p, "find_keypoints") == 3
    assert len(k.read_gpkg(p.path_of.keypoint, "keypoint_candidates")) == 0
    guide_pt = k.read_gpkg(p.path_of.keypoint, "guide_point_candidates")
    assert len(guide_pt) >= 1
    for g in guide_pt.geometry:
        assert abs(p.boundary.boundary.distance(g) - 6.1) <= 0.5
        assert p.boundary.contains(g)
    # On the plane slope water enters at the upper (y = 499) boundary.
    assert all(k.local_coords(g.x, g.y)[1] > 490 for g in guide_pt.geometry)
    assert set(guide_pt["method"]) == {"lowest", "flow_acc"}
    assert _report(p)["guide_points"]["reasons"] == ["no valley"]


def test_surface_c_guide_point_in_upper_third(project):
    """T-35: the guide point is the lowest entry point of the topmost boundary. On surface `c` the
    largest runoff enters at the western boundary, mid-slope (y ≈ 232 m): that is not a guide
    point but `RE1` (`runoff_entry`); every `GP` is in the upper third of the boundary."""
    p = project("c", ds=0.05)
    write_decision(p, "dem_accepted", True)
    assert run_it(p, "prepare_terrain") == 0
    write_decision(p, "valley_threshold_m2", 10000.0)
    assert run_it(p, "analyse_landform") == 0
    assert run_it(p, "find_keypoints") == 3
    guide_pt = k.read_gpkg(p.path_of.keypoint, "guide_point_candidates").set_index("id")
    info = _report(p)["guide_points"]
    threshold = info["upper_third_threshold_m"]
    boundary_points = {d["id"]: d for d in info["points"]}
    assert set(guide_pt.index) == {"GP1", "RE1"}
    assert guide_pt.loc["GP1", "method"] == "lowest"
    assert guide_pt.loc["RE1", "method"] == "runoff_entry"
    for ids_taken in guide_pt.index:
        if ids_taken.startswith("GP"):
            assert boundary_points[ids_taken]["boundary_point_z_m"] >= threshold - 1e-6
    assert boundary_points["RE1"]["boundary_point_z_m"] < threshold
    x, y = k.local_coords(guide_pt.loc["RE1"].geometry.x, guide_pt.loc["RE1"].geometry.y)
    assert x < -200 and 150 < y < 350


def test_done_after_decision(project):
    p = _a_project(project, 10.0)
    write_decision(p, "keypoints", ["V1-A1"])
    assert run_it(p, "find_keypoints") == 0
    write_decision(p, "keypoints", ["V1-A9"])
    assert run_it(p, "find_keypoints") == 3
    assert _report(p)["decision"]["unknown_idents"] == ["V1-A9"]


def test_determinism(project):
    p = _a_project(project, 4.0)

    def status():
        output = {}
        for layer_name in k.gpkg_layers(p.path_of.keypoint):
            df = k.read_gpkg(p.path_of.keypoint, layer_name)
            geom = ([shapely.to_wkb(g, hex=True) for g in df.geometry]
                    if "geometry" in df else [])
            output[layer_name] = (df.drop(columns="geometry", errors="ignore").to_json(), geom)
        output["report"] = (p.path_of.report_dir / "03-keypoints.json").read_text(encoding="utf-8")
        return output

    assert run_it(p, "find_keypoints") == 3
    first = status()
    assert run_it(p, "find_keypoints") == 3
    assert status() == first


def test_bad_input(project):
    p = project("a")
    write_valley_lines(p, [VALLEY])
    write_ridge_lines(p, RIDGES)
    # No flow accumulation raster.
    assert run_it(p, "find_keypoints") == 1
    write_flow(p, _flow)
    p.path_of.landform.unlink()
    assert run_it(p, "find_keypoints") == 1


def test_a_candidates_rank_downward_from_valley_head():
    """T-17: downward from the valley head the first significant flattening is the keypoint, the
    ones below do not override it. Profile: 10%, near the valley head (s = 150 m) a smaller
    flattening to 6% (r = 0.6), then 10% again, at the mouth (s = 400 m) a larger one to 2%
    (r = 0.2). A1 is the upper (smaller) flattening; ranking by r would put the mouth one first."""
    import find_keypoints as kp
    s = np.arange(0.0, 600.0 + 1e-9, 2.0)
    gradient = np.where(s < 150, 0.10, np.where(s < 250, 0.06, np.where(s < 400, 0.10, 0.02)))
    z = 200.0 - np.concatenate([[0.0], np.cumsum(gradient[:-1] * np.diff(s))])
    candidates = kp.a_candidates({"s": s, "z": z}, 0.0, 50.0, r_max=0.85)
    assert [round(x[1]) for x in candidates[:2]] == [150, 400]
    assert candidates[0][0] == pytest.approx(0.6, abs=0.01)
    assert candidates[1][0] == pytest.approx(0.2, abs=0.01)
    # The rounding minima of the constant-gradient stretches (r ≈ 1) are not significant: they
    # come after the significant ones, also downward from the valley head.
    the_rest = candidates[2:]
    assert all(r > 0.85 for r, _ in the_rest)
    assert [x[1] for x in the_rest] == sorted(x[1] for x in the_rest)


# --- Noise floor of the gradient drop (H-21, experiment 8) ----------------------------------------

def _long_profile(gradient, seed=None, length=600.0):
    """A long profile every 2 m with the gradient `gradient(s)` (ratio). With `seed`, the test noise
    of `test_noisy_terrain` is added as a 2 m Gaussian smoothing leaves it, each wave at a random
    direction and phase."""
    s = np.arange(0.0, length + 1e-9, 2.0)
    z = 100.0 - np.concatenate([[0.0], np.cumsum(gradient(s[:-1]) * np.diff(s))])
    if seed is not None:
        rng = np.random.default_rng(seed)
        for wave, _, amplitude, _ in NOISE:
            direction, phase = rng.uniform(0, 2 * math.pi, 2)
            z += (amplitude * math.exp(-2 * math.pi**2 * 4 / wave**2)
                  * np.sin(2 * math.pi * s * math.cos(direction) / wave + phase))
    return {"s": s, "z": z}


def test_window_check_matches_separate_step_03_runs(project):
    p = _a_project(project, 10.)
    write_workable_area(p)
    assert run_it(p, "find_keypoints", "--quiet") == 3
    checks = _report(p)["valleys"][0]["A_windows"]
    assert [r["window_m"] for r in checks] == [40., 60.]
    for row in checks:
        write_config(p, {"keypoint.gradient_window_m": row["window_m"],
                         "keypoint.mouth_dist_m": max(50., row["window_m"])})
        assert run_it(p, "find_keypoints", "--quiet") == 3
        candidates = _report(p)["valleys"][0]["A"]
        first = next((c["s_m"] for c in candidates if c["significant"] and c["on_workable_area"]
                      and not c["at_mouth"]), None)
        assert first == row["s_m"]


@pytest.mark.parametrize("length, missing_y, extension, reason", [
    (98, None, False, "98 m profile is too short for two full gradient windows of 50 m each (100 m needed)"),
    (100, None, False, None),  # Exact fit alone does not give a local minimum.
    (98, None, True, None),    # Two more metres above the step 02 line.
    (98, 440, False, "heights are missing"),
    (100, 480, False, "heights are missing"),
    (100, 380, False, "heights are missing"),
])
def test_profile_window_limit(project, capsys, length, missing_y, extension, reason):
    p = project("b", cell=2.)
    x, y = local_grid(p)
    write_valley_lines(p, [LineString([(0, 480), (0, 480 - length)])])
    write_ridge_lines(p, [])
    write_flow(p, np.where(x == 0, np.maximum(4, 50 * (484 - y)), 4) if extension else 4)
    if missing_y is not None:
        write_raster(p, p.path_of.work_dem, np.where((x == 0) & (y == missing_y), np.nan, p.surface.z))
    assert run_it(p, "find_keypoints") == 3
    valley, = _report(p)["valleys"]
    output = capsys.readouterr().out
    assert not valley["A"]
    assert valley["valley_head_extension_m"] == (2 if extension else 0)
    if reason:
        assert reason in valley["A_window_limit"] and reason in output
        assert reason in valley["no_candidate_reason"]
    else:
        assert "A_window_limit" not in valley
    assert ("too short" in output) == (length == 98 and not extension and missing_y is None)


@pytest.mark.parametrize("length, step, missing, reason", [
    (3, 2, False, "3 m profile is too short for two full gradient windows of 50 m each"),
    (3, 2, True, "too little elevation data"),
    (160, 100, False, "too little elevation data"),
])
def test_two_profile_samples(project, length, step, missing, reason):
    p = project("b", config={"keypoint.profile_step_m": step})
    write_valley_lines(p, [LineString([(0, 480), (0, 480 - length)])])
    write_ridge_lines(p, [])
    write_flow(p, 1.)
    if missing:
        x, y = local_grid(p)
        write_raster(p, p.path_of.work_dem, np.where((x == 0) & (y == 480), np.nan, p.surface.z))
    assert run_it(p, "find_keypoints", "--quiet") == 3
    valley, = _report(p)["valleys"]
    assert reason in valley["A_window_limit"]
    assert valley["A_window_limit"] == valley["no_candidate_reason"]
    assert not valley["candidates"]


def test_gradient_windows_need_a_sampled_station(project, capsys):
    p = project("b", config={"keypoint.profile_step_m": 4., "keypoint.gradient_window_m": 90.})
    write_valley_lines(p, [LineString([(0, 480), (0, 299)])])
    write_ridge_lines(p, [])
    write_flow(p, 1.)
    # The 45 equal intervals put no station between 90 and 91 m.
    assert run_it(p, "find_keypoints") == 3
    valley, = _report(p)["valleys"]
    reason = "the 181 m profile has no sampled point with 90 m on each side"
    assert valley["A_window_limit"] == reason
    assert reason in valley["no_candidate_reason"] and reason in capsys.readouterr().out
    assert "too short" not in valley["no_candidate_reason"]
    # On the same line 60 intervals give a station at 90.5 m.
    write_config(p, {"keypoint.profile_step_m": 3.})
    assert run_it(p, "find_keypoints", "--quiet") == 3
    assert "A_window_limit" not in _report(p)["valleys"][0]


def test_contributing_area_uses_only_the_routed_cell():
    f = k.synthetic_surface("b", cell=2.)
    flow = k.Surface(np.full_like(f.z, 50000.), f.transform, f.crs)
    flow.z[3, 4] = 12340.
    centre = f.transform @ (4.5, 3.5)
    # Even off the centre there is no interpolation and no second conversion from cells to m².
    point = shapely.Point(centre[0] + .8, centre[1])
    assert kc.contributing_area_m2(f, flow, {centre}, point) == 12340.
    assert kc.contributing_area_m2(f, flow, set(), point) is None
    for col, row in [(4.5, 3), (4.5, 3.5), (0, 3), (-1, 3), (4, f.z.shape[0])]:
        xy = f.transform @ (col + .5, row + .5)
        assert kc.contributing_area_m2(f, flow, {xy, centre}, shapely.Point(xy)) is None
    for bad in (np.nan, np.inf, 0., -1., 1., 1e9):
        flow.z[3, 4] = bad
        assert kc.contributing_area_m2(f, flow, {centre}, point) is None
    flow.z[3, 4], flow.z[2, 5] = 12340., np.nan
    assert kc.contributing_area_m2(f, flow, {centre}, point) is None


def test_area_survives_millimetre_rounding_of_the_routed_line(project):
    p = project("a", cell=2.)
    tr = p.surface.transform
    tr = tr @ tr.translation(.0002, -.00015)
    p.surface = k.Surface(p.surface.z, tr, p.crs)
    p.surface.write_grid(p.path_of.work_dem)
    line = LineString([tr @ (120.5, i + .5) for i in range(10, 241)])
    write_valley_lines(p, [line], local=False)
    write_ridge_lines(p, [])
    flow = write_flow(p, _flow_a)
    assert run_it(p, "find_keypoints", "--quiet") == 3
    point = _report(p)["valleys"][0]["A"][0]
    assert point["contributing_area_m2"] == pytest.approx(flow.z[10 + int(point["s_m"] / 2), 120], abs=.0001)


def test_window_check_remeasures_significance_and_skips_unusable_breaks():
    p = dict(L=50., noise_sigmas=3., r_max=.85)
    sz = _long_profile(lambda s: np.where(s < 120, .08, np.where(s < 320, .03, .005)))
    sz.update(internal_gap=False, s_mouth=600.)
    for accepted, station in [(0, 120), (200, 320), (400, None)]:
        assert kc.check_windows(sz, 20., p, lambda s: s > accepted) == [
            dict(window_m=40., s_m=station), dict(window_m=60., s_m=station)]
    sz["internal_gap"] = True
    assert kc.check_windows(sz, 20., p, lambda s: True) is None


@pytest.mark.parametrize("end", [176., 480.])
def test_window_check_uses_the_full_length_on_both_sides(end):
    p = dict(L=50., noise_sigmas=3., r_max=.85)
    sz = _long_profile(lambda s: np.where(s < 120, .08, .03), length=end)
    sz.update(internal_gap=False, s_mouth=175.)
    assert kc.check_windows(sz, 20., p, lambda s: True) == [
        dict(window_m=40., s_m=120.), dict(window_m=60., s_m=None)]


def test_window_check_keeps_valleys_without_an_exception(project):
    p = project("b", cell=2.)
    x, y = local_grid(p)
    s = 480. - y
    z = 100. - .08 * s + .05 * np.maximum(s - 120., 0.) + .12 * abs(abs(x) - 100.)
    write_raster(p, p.path_of.work_dem, z)
    write_flow(p, np.maximum(s, 0.))
    write_valley_lines(p, [LineString([(a, 480), (a, 20)]) for a in (-100, 100)])
    write_ridge_lines(p, [])
    write_workable_area(p)
    write_decision(p, "keypoints", ["V1-A1", "V2-A1"])
    write_decision(p, "keypoint_in_excluded_area", ["V2-A1"])
    assert run_it(p, "find_keypoints", "--quiet") == 0
    first, second = _report(p)["valleys"]
    assert [r["s_m"] for r in first["A_windows"]] == [120., 120.]
    assert "A_windows" not in second
    assert "A_window_limit" not in second


def _steepest(sz):
    """s of C, the steepest point of the smoothed long profile."""
    return float(sz["s"][np.argmax(k.moving_mean(-np.gradient(sz["z"], sz["s"]), 5))])


def _significant_a(sz, n_sigmas=3.0, L=50.0, r_max=0.85):
    """s of the significant A candidates, downward from the valley head."""
    floor = kc.noise_floor(sz, L, n_sigmas)
    return [s for _, s in kc.a_candidates(sz, _steepest(sz), L, r_max, floor)
            if kc.is_significant(sz, s, L, r_max, floor)]


@pytest.mark.parametrize("fall", [0.005, 0.01, 0.03])
def test_even_valley_keeps_few_false_flattenings(fall):
    """An even valley has no keypoint. Without noise nothing is significant. With noise the floor
    removes most of the false finds of the ratio rule, not all of them (experiment 8: 23 of 400
    profiles keep one at 0.5% fall), so the test counts over eight fixed noise draws."""
    def even(s):
        return np.full_like(s, fall)

    assert _significant_a(_long_profile(even)) == []
    with_floor = sum(bool(_significant_a(_long_profile(even, seed))) for seed in range(8))
    ratio_only = sum(bool(_significant_a(_long_profile(even, seed), n_sigmas=0.0)) for seed in range(8))
    assert with_floor <= 1, (with_floor, ratio_only)
    assert with_floor < ratio_only or ratio_only == 0, (with_floor, ratio_only)


def test_real_break_stays_significant_under_noise():
    def break_at_300(s):
        return np.where(s < 300, 0.01, 0.005)

    for seed in [None, *range(8)]:
        found = _significant_a(_long_profile(break_at_300, seed))
        assert found and abs(found[0] - 300.0) <= 20.0, (seed, found)


def test_roughness_does_not_hide_a_significant_flattening():
    """Two breaks 50 m apart on a gentle floor: 0.8% to 0.3% at 300 m, then to 0.1% at 350 m. In
    this noise draw the minimum with the smallest r is at the lower break and its drop is under the
    floor, while the minima at the upper break pass both tests. All of them lie within L, so only
    one stays a candidate: it must be a significant one."""
    def two_breaks(s):
        return np.where(s < 300, 0.008, np.where(s < 350, 0.003, 0.001))

    found = _significant_a(_long_profile(two_breaks, seed=36))
    assert found and 280.0 <= found[0] <= 330.0, found


def test_noise_floor_off_gives_the_ratio_rule():
    sz = _long_profile(lambda s: np.full_like(s, 0.005), seed=0)
    assert kc.noise_floor(sz, 50.0, 0.0) == 0.0
    by_ratio = [s for r, s in kc.a_candidates(sz, _steepest(sz), 50.0, 0.85) if r <= 0.85]
    assert by_ratio and _significant_a(sz, n_sigmas=0.0) == by_ratio


def _rippled_valley_project(project):
    """A valley with one real break and one flattening that is only a low ratio. Along the axis the
    fall is 3% over the first 60 m (so C is at the head), then 0.55% down to 250 m and 0.45% below:
    r = 0.82 there, but the gradient drops by 0.1 percentage points only. A 3 cm ripple with a
    wavelength of 50 m stands for the roughness of the floor. It is exactly as long as the gradient
    window, so the gradients over 50 m, and with them r and the drop, do not see it; the local fit
    that estimates the noise does."""
    p = project("a")
    x, y = local_grid(p)
    s = VALLEY.coords[0][1] - y   # distance down the valley line
    axis = np.interp(s, [-100.0, 0.0, 60.0, 250.0, 600.0], [3.0, 0.0, -1.8, -2.845, -4.42])
    write_raster(p, p.path_of.work_dem, 100.0 + axis + 0.02 * np.abs(x) + 0.03 * np.sin(2 * math.pi * s / 50.0))
    write_valley_lines(p, [VALLEY])
    write_ridge_lines(p, RIDGES)
    write_flow(p, _flow_a)
    return p


def _low_ratio_a(p):
    """The A candidates with r <= 0.85, downward from the valley head."""
    return sorted((r for r in _candidates(p).values() if r["type_name"] == "A" and r["ratio_r"] <= 0.85),
                  key=lambda r: -r["y"])


def test_noise_floor_in_step_03(project):
    p = _rippled_valley_project(project)
    assert run_it(p, "find_keypoints") == 3
    head, on_floor = _low_ratio_a(p)
    # The break below the head is a real flattening: a drop of 2.45 percentage points.
    assert head["significant"] == 1 and head["rank"] == 1
    assert head["drop_pct"] == pytest.approx(2.45, abs=0.1) and head["drop_pct"] > head["noise_floor_pct"] > 0
    assert "roughness" not in head["remark"]
    # The low ratio on the floor is within the roughness: listed, but not significant.
    assert on_floor["y"] == pytest.approx(230.0, abs=6.0)
    assert on_floor["significant"] == 0
    assert on_floor["drop_pct"] == pytest.approx(0.1, abs=0.03) and on_floor["drop_pct"] < on_floor["noise_floor_pct"]
    assert "within the roughness of the profile" in on_floor["remark"]
    assert [r["id"] for r in _report(p)["valleys"][0]["A"] if r["significant"]] == [head["id"]]
    # a_noise_sigmas = 0 turns the floor off: the ratio alone decides, as before.
    write_config(p, {"keypoint.a_noise_sigmas": 0.0})
    assert run_it(p, "find_keypoints") == 3
    head, on_floor = _low_ratio_a(p)
    assert head["significant"] == 1 and on_floor["significant"] == 1
    assert "roughness" not in on_floor["remark"]
    a = _report(p)["valleys"][0]["A"]
    assert all(r["significant"] == (r["ratio_r"] <= 0.85) for r in a)
    for r in _candidates(p).values():
        assert r["noise_floor_pct"] == 0.0



# --- Main valley line, confluence, mouth, decision form ------------------------------------------

def _confluence_03(project, config=None):
    """Step 02 on the confluence surface (trunk + side valley, which joins at the trunk's
    flattening, y = 300 m), with the strip exclusion decision."""
    from test_analyse_landform import confluence_project
    p = confluence_project(project, decisions={"secondary_valley_exclusion": []}, config=config)
    assert run_it(p, "analyse_landform") == 0
    main_lns = k.read_gpkg(p.path_of.landform, "valley_main_lines").set_index("id")
    trunk = main_lns.index[main_lns["strahler_max"] == 2][0]
    return p, trunk, [i for i in main_lns.index if i != trunk]


def test_trunk_keypoint_at_the_confluence(project):
    """The trunk is of order 2 (below the confluence of two valleys) and still gets a keypoint
    candidate: the profile is one line from the valley head to the outlet. The trunk's flattening
    (y = 300 m, 8% → 3%) is at the confluence: A1 is there, flagged `confluence` (T-19), not
    excluded."""
    p, trunk, _ = _confluence_03(project)
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    a1 = j[f"{trunk}-A1"]
    assert a1["valley_id"] == trunk and abs(a1["x"]) <= 10.0 and abs(a1["y"] - 300.0) <= 20.0
    assert a1["ratio_r"] <= 0.6 and a1["confluence"] == 1 and a1["at_mouth"] == 0
    assert "at a confluence (T-19)" in a1["remark"]
    v = next(o for o in _report(p)["valleys"] if o["valley_id"] == trunk)
    assert len(v["segments"]) >= 2 and v["confluences"]
    flow = k.Surface.open_raster(p.path_of.flow_raster)
    cell = tuple(np.rint(flow.pixel(a1["geometry"].x, a1["geometry"].y)).astype(int))
    assert v["A"][0]["contributing_area_m2"] == flow.z[cell]
    assert "contributing_area_m2" not in a1  # The layer schema stays unchanged.


def test_mouth_flag(project):
    """The lower flattening of the trunk (y = 90 m, 3% → 0.5%) is about 80 m from the end of the
    valley (the boundary, y = 1 m): at the default (50 m) it is not at the mouth, at 100 m it is;
    the upper one (y = 300 m) is at neither setting."""
    p, trunk, _ = _confluence_03(project)
    assert run_it(p, "find_keypoints") == 3
    lower = [r for r in _candidates(p).values() if r["valley_id"] == trunk and r["type_name"] == "A"
            and r["y"] < 150]
    assert lower and all(r["at_mouth"] == 0 for r in lower)
    write_config(p, {"keypoint.mouth_dist_m": 100.0})
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    lower = [r for r in j.values() if r["valley_id"] == trunk and r["type_name"] == "A" and r["y"] < 150]
    assert lower and all(r["at_mouth"] == 1 for r in lower)
    assert "at_mouth" in lower[0]["remark"]
    assert j[f"{trunk}-A1"]["at_mouth"] == 0
    assert _report(p)["flags"]["at_mouth"] >= 1


def test_without_keypoint_and_decision_form(project):
    """Each valley needs one decision: a keypoint or `without_keypoint`; no guide point is needed
    when a valley has no keypoint of its own. Two keypoints in a valley, an unknown valley and the
    same valley in both lists: exit code 1."""
    p, trunk, side = _confluence_03(project)
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    ab_valleys = sorted({r["valley_id"] for r in j.values() if r["type_name"] in ("A", "B")})
    assert trunk in ab_valleys
    write_decision(p, "keypoints", [f"{trunk}-A1"])
    the_rest = [v for v in ab_valleys if v != trunk]
    if the_rest:
        assert run_it(p, "find_keypoints") == 3
        assert _report(p)["decision"]["uncovered_valleys"] == the_rest
        write_decision(p, "without_keypoint", the_rest)
    assert run_it(p, "find_keypoints") == 0
    a_candidates = sorted(r["id"] for r in j.values() if r["valley_id"] == trunk and r["type_name"] == "A")
    write_decision(p, "keypoints", a_candidates[:2])
    assert run_it(p, "find_keypoints") == 1
    write_decision(p, "keypoints", [f"{trunk}-A1"])
    write_decision(p, "without_keypoint", ["V99"])
    assert run_it(p, "find_keypoints") == 1
    write_decision(p, "without_keypoint", [trunk])
    assert run_it(p, "find_keypoints") == 1
    # Only without_keypoint, no starting point: 3 (a keypoint or guide point is needed).
    write_decision(p, "keypoints", None)
    write_decision(p, "without_keypoint", ab_valleys)
    assert run_it(p, "find_keypoints") == 3
    assert _report(p)["decision"]["no_guidelines_point"] is True


def test_todo_at_end_of_output(project, capsys):
    """The to-do of a stop is at the end of the output, in one place, with the key to write and an
    example."""
    p = _a_project(project, 10.0)
    assert run_it(p, "find_keypoints") == 3
    output = capsys.readouterr().out.rstrip().splitlines()
    finish_end = output[output.index("=" * 72):]
    assert finish_end[-1] == "Step 03 stopped (decision needed) (3)."
    assert any(s.startswith("Decision needed: Keypoint choice") for s in finish_end)
    assert any("keypoints = { value = [\"V1-A1\"]" in s for s in finish_end)
    # The example must be valid as it stands: V1 has a keypoint, so it is not listed as without one.
    assert not any("without_keypoint = { value = [\"V1\"]" in s for s in finish_end)


# --- Excluded strip, mouth into the receiving valley, T-11 --------------------------------------

def _exclude_from_workable(p, shape):
    """Workable area: the boundary without `shape` (local coordinates)."""
    write_workable_area(p, p.boundary.difference(k.level_geom(shape)), local=False)


def test_candidate_stays_in_excluded_strip(project, capsys):
    """A candidate in the strip excluded as `secondary_valley` stays a candidate, flagged
    `in_excluded_strip` = 1: it counts as workable (the strip excludes rows) and can be chosen; a
    candidate in an area excluded for slope is not workable."""
    p = _a_project(project, 10.0)
    strip_zone = box(-5, 300, 5, 400)                     # holds A1 (y ≈ 337), B and C
    _exclude_from_workable(p, strip_zone)
    write_excluded(p, [strip_zone], reason="secondary_valley")
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    for cand_id in ("V1-A1", "V1-B", "V1-C"):
        assert j[cand_id]["in_excluded_strip"] == 1 and j[cand_id]["on_workable_area"] == 1, cand_id
    assert "inside an excluded strip" in j["V1-A1"]["remark"]
    assert "not on the workable area" not in j["V1-A1"]["remark"]
    assert _report(p)["flags"]["in_excluded_strip"] >= 2
    # Can be chosen: the decision covers the valley, code 0; a warning at the end of the output.
    capsys.readouterr()
    write_decision(p, "keypoints", ["V1-A1"])
    assert run_it(p, "find_keypoints") == 0
    output = capsys.readouterr().out
    assert "Warning: the chosen V1-A1 is in the excluded strip" in output
    assert "not on the workable area" not in output.split("=" * 72)[-1]
    assert not _report(p)["decision"]["uncovered_valleys"]

    # Area excluded for another reason (slope): not workable, not an excluded strip.
    p2 = _a_project(project, 10.0)
    steep = box(-5, 331, 5, 345)                  # only A1 (y ≈ 337) falls inside
    _exclude_from_workable(p2, steep)
    write_excluded(p2, [steep], reason="slope")
    assert run_it(p2, "find_keypoints") == 3
    j2 = _candidates(p2)
    assert j2["V1-A1"]["on_workable_area"] == 0 and j2["V1-A1"]["in_excluded_strip"] == 0
    assert j2["V1-B"]["on_workable_area"] == 1


def test_keypoint_in_excluded_area_is_workable_by_decision(project, capsys):
    """`decisions.keypoint_in_excluded_area`: a listed candidate counts as workable even in an area
    excluded by an outer layer (for example a road), with a remark; other candidates in the same
    excluded area do not. Without the decision or with an empty list it is not workable."""
    p = _a_project(project, 10.0)
    road_strip = box(-5, 300, 5, 400)                  # holds A1 (y ≈ 337), B and C
    _exclude_from_workable(p, road_strip)
    write_excluded(p, [road_strip], reason="outer_layer")
    write_decision(p, "keypoints", ["V1-A1"])
    # Without the decision and with an empty list: not workable.
    for value in (None, []):
        write_decision(p, "keypoint_in_excluded_area", value)
        assert run_it(p, "find_keypoints") == 0
        j = _candidates(p)
        assert j["V1-A1"]["on_workable_area"] == 0 and j["V1-B"]["on_workable_area"] == 0
        assert "not on the workable area" in j["V1-A1"]["remark"]
    # With the decision only the listed candidate stays workable.
    write_decision(p, "keypoint_in_excluded_area", ["V1-A1"])
    capsys.readouterr()
    assert run_it(p, "find_keypoints") == 0
    j = _candidates(p)
    assert j["V1-A1"]["on_workable_area"] == 1 and j["V1-A1"]["in_excluded_strip"] == 0
    assert "in an excluded area, kept as a keypoint by the project owner's decision" in j["V1-A1"]["remark"]
    assert "not on the workable area" not in j["V1-A1"]["remark"]
    assert j["V1-B"]["on_workable_area"] == 0
    report = _report(p)
    assert report["flags"]["decision_in_excluded_area"] == 1
    assert report["decision"]["keypoint_in_excluded_area"] == ["V1-A1"]
    finish_end = capsys.readouterr().out.split("=" * 72)[-1]
    assert "V1-A1 is not on the workable area" not in finish_end
    assert "V1-A1 is in an excluded area" in finish_end
    status = k.read_status(p.cfg)["steps"]["03-keypoints"]
    assert "keypoint_in_excluded_area" in status["decision_keys"]


def test_keypoint_in_excluded_area_malformed(project, capsys):
    """An unknown candidate or a non-list in `decisions.keypoint_in_excluded_area`: a clear error,
    exit code 1."""
    p = _a_project(project, 10.0)
    write_decision(p, "keypoints", ["V1-A1"])
    write_decision(p, "keypoint_in_excluded_area", ["V1-A9"])
    capsys.readouterr()
    assert run_it(p, "find_keypoints") == 1
    output = capsys.readouterr().out
    assert "keypoint_in_excluded_area names an unknown candidate: V1-A9" in output
    write_decision(p, "keypoint_in_excluded_area", "V1-A1")
    assert run_it(p, "find_keypoints") == 1
    assert "keypoint_in_excluded_area must be" in capsys.readouterr().out


def test_printed_example_uses_selectable_candidate(project, capsys):
    """The printed `keypoints` example holds no candidate that is outside the workable area (or at
    the mouth): A1 is in the steep patch, so the example is the B candidate."""
    p = _a_project(project, 10.0)
    steep = box(-5, 331, 5, 345)
    _exclude_from_workable(p, steep)
    write_excluded(p, [steep], reason="slope")
    assert run_it(p, "find_keypoints") == 3
    output = capsys.readouterr().out
    example = [s for s in output.splitlines() if s.lstrip().startswith("keypoints = {")]
    assert example and "V1-B" in example[0] and "V1-A1" not in example[0]
    # The same with an excluded strip: A1 can still be chosen, so it is the example.
    p2 = _a_project(project, 10.0)
    strip_zone = box(-5, 331, 5, 345)
    _exclude_from_workable(p2, strip_zone)
    write_excluded(p2, [strip_zone], reason="secondary_valley")
    capsys.readouterr()
    assert run_it(p2, "find_keypoints") == 3
    example = [s for s in capsys.readouterr().out.splitlines()
             if s.lstrip().startswith("keypoints = {")]
    assert example and "V1-A1" in example[0]


def test_mouth_into_receiving_valley(project):
    """The end of a side valley joining another (the confluence point) is a mouth: the side
    valley's A1 candidate (about 110 m from the confluence) is not at the mouth at 50 m, it is at
    120 m. The `confluence` flag is independent (A1 is not within 10 m of the confluence), and the
    trunk candidate (outflowing valley, 240 m from its end) is at the mouth at neither setting."""
    p, trunk, side = _confluence_03(project)
    assert len(side) == 1
    m = side[0]
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    assert j[f"{m}-A1"]["at_mouth"] == 0
    write_config(p, {"keypoint.mouth_dist_m": 120.0})
    assert run_it(p, "find_keypoints") == 3
    j = _candidates(p)
    a = j[f"{m}-A1"]
    assert a["at_mouth"] == 1 and a["confluence"] == 0
    assert "at_mouth" in a["remark"] and "joins the receiving valley" in a["remark"]
    assert j[f"{trunk}-A1"]["at_mouth"] == 0 and j[f"{trunk}-A1"]["confluence"] == 1
    v = next(o for o in _report(p)["valleys"] if o["valley_id"] == m)
    assert v["lower_end"] == "confluence"
    assert v["s_mouth_m"] == pytest.approx(v["profile_length_m"], abs=1e-6)


def test_t11_skips_valleys_without_keypoint():
    """The T-11 check is about chosen keypoints: the valleys in `without_keypoint` are left out of
    the order and of the deviations."""
    summaries = [{"valley_id": "V1", "z_above_m": 300.0}, {"valley_id": "V2", "z_above_m": 290.0},
                   {"valley_id": "V3", "z_above_m": 280.0}]
    records_list = [{"id": f"{v}-A1", "valley_id": v, "type_name": "A", "rank": 1, "z_m": z}
                for v, z in (("V1", 250.0), ("V2", 260.0), ("V3", 240.0))]
    t = kc.consistency(summaries, records_list, ["V1-A1", "V3-A1"])
    assert [e["later"] for e in t["deviations"]] == ["V2-A1"]
    t = kc.consistency(summaries, records_list, ["V1-A1", "V3-A1"], ["V2"])
    assert t["deviations"] == [] and [s["valley_id"] for s in t["sequence"]] == ["V1", "V3"]
    # Without a decision (no without_keypoint) the deviation shows.
    t = kc.consistency(summaries, records_list, None, None)
    assert [e["later"] for e in t["deviations"]] == ["V2-A1"]


def test_t11_report_after_decision(project, capsys):
    """Integration: a `without_keypoint` valley is not in the T-11 order of the report."""
    p, trunk, side = _confluence_03(project)
    write_decision(p, "keypoints", [f"{trunk}-A1"])
    write_decision(p, "without_keypoint", side)
    assert run_it(p, "find_keypoints") == 0
    t = _report(p)["consistency_T11"]
    assert [s["valley_id"] for s in t["sequence"]] == [trunk]
    assert "T-11 deviation" not in capsys.readouterr().out
