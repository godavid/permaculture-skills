"""Acceptance tests of step 02 (`analyse_landform.py`) and unit tests of the drainage net.
Every input is made from the synthetic surfaces of common.py (conftest)."""
import json

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, box

import analyse_landform as d
import common as k
from conftest import write_decision, run_it, write_config


Y_TOP = 330.0   # see test_a_strong_valley_and_ridge


def layer_name(p, title):
    return k.read_gpkg(p.path_of.landform, title)


def report(p):
    return json.loads((p.path_of.report_dir / "02-landform.json").read_text(encoding="utf-8"))


def local(df):
    return [k.local_geom(g) for g in df.geometry]


# --- Acceptance tests -------------------------------------------------------------------------

def test_a_strong_valley_and_ridge(project):
    p = project("a", d0=10, decisions={"valley_threshold_m2": 3000.0})
    assert run_it(p, "analyse_landform") == 0
    valleys = local(layer_name(p, "valley_lines"))
    assert valleys
    # A valley line runs at x = 0 ± 3 m all the way for y in [100; Y_TOP]. The upper end is not
    # 450 m: from the surface formula (exact streamlines) the 1 m wide strip of the axis has a
    # catchment of only about 60 m² at y = 450 and reaches 3000 m² at y ≈ 337 m, so with a
    # 3000 m² threshold the valley line starts below y ≈ 340.
    in_strip = [v for v in valleys if v.intersection(box(-3, 100, 3, Y_TOP)).length > 0]
    assert in_strip
    union_geom = shapely.union_all(in_strip).intersection(box(-3, 100, 3, Y_TOP))
    for y in np.arange(100.0, Y_TOP + 0.1, 2.0):
        assert union_geom.intersects(LineString([(-3, y), (3, y)])), f"y = {y}"
    # The main line along the axis stays in the strip (it does not run parallel 5 m away).
    axis_lines = [v for v in in_strip if v.length >= 50]
    assert axis_lines and all(np.all(np.abs(shapely.get_coordinates(v)[:, 0]) <= 3) for v in axis_lines)
    # There are ridge lines at x = ±120 ± 5 m.
    ridges = local(layer_name(p, "ridge_lines"))
    for x0 in (-120.0, 120.0):
        good = [g for g in ridges
              if g.length >= 50 and np.mean(np.abs(shapely.get_coordinates(g)[:, 0] - x0) <= 5) >= 0.9]
        assert good, f"no ridge line at x = {x0} ± 5 m"
    # The layers and rasters were made.
    catchments_list = layer_name(p, "catchments")
    assert len(catchments_list) >= 1 and set(catchments_list["valley_id"]) <= set(layer_name(p, "valley_lines")["id"])
    rim = report(p)["catchments"]["possible_inflow_segments"]
    assert len(rim) == len(set(rim)) and set(rim) <= set(catchments_list["valley_id"])
    distance = k.Surface.open_raster(p.path_of.valley_distance_raster)
    assert distance.z_xy(*k.level_coords(0.0, 300.0)) == pytest.approx(0.0, abs=1.0)
    assert distance.z_xy(*k.level_coords(50.0, 300.0)) == pytest.approx(50.0, abs=3.0)
    acc = k.Surface.open_raster(p.path_of.flow_raster)
    assert acc.z_xy(*k.level_coords(0.0, 100.0)) >= 3000.0


def test_b_plane_slope(project):
    p = project("b", s=0.09, decisions={"valley_threshold_m2": 3000.0})
    assert run_it(p, "analyse_landform") == 0
    assert len(layer_name(p, "valley_lines")) == 0
    assert report(p)["catchments"]["possible_inflow_segments"] == []
    assert report(p)["warning_slope_workable_m2"] == 0
    classes = layer_name(p, "slope_classes")
    row_line = classes[classes["class_id"] == "5–10%"]
    assert len(row_line) == 1
    assert float(row_line["area_m2"].iloc[0]) == pytest.approx(p.boundary.area, rel=1e-3)
    assert float(layer_name(p, "excluded_areas")["area_m2"].sum()) == 0.0
    workable = layer_name(p, "workable_area")
    assert float(workable["area_m2"].iloc[0]) == pytest.approx(p.boundary.area, rel=1e-3)
    # No valley: the valley distance is NaN.
    assert np.isnan(k.Surface.open_raster(p.path_of.valley_distance_raster).z).all()


def test_slope_warning_counts_only_land_left_after_exclusions(project):
    p = project("b", s=0.22, config={"landform.border_m": 20.}, decisions={"valley_threshold_m2": 3000.0})
    assert run_it(p, "analyse_landform") == 0
    j = report(p)
    assert j["warning_slope_area_m2"] == pytest.approx(p.boundary.area, rel=1e-3)
    assert j["warning_slope_workable_m2"] == pytest.approx(p.boundary.buffer(-20.).area, rel=1e-3)


def test_rim_inlets_require_higher_ground_and_an_interior_receiver():
    z = np.zeros((9, 10))
    z[4, 6] = np.nan
    z[0, 2] = z[3, 5] = 5
    flow = d.drainage_net(z, 1)
    labels = np.full(z.shape, -1, dtype=int)
    # An outer edge and the diagonal edge of a hole. Each drains to an interior cell.
    labels[1, 2], labels[3, 4] = 3, 7
    flow["down"][12], flow["down"][34] = 22, 33
    labels[7, 2] = 4  # flat edge
    flow["down"][72] = 62
    labels[1, 1] = 8  # drains directly back to the outlet
    flow["down"][11] = 1
    assert d.rim_inlets(flow, z, labels).tolist() == [3, 7]
    z[3, 5] = 0
    assert d.rim_inlets(flow, z, labels).tolist() == [3]


def test_b_steep_is_excluded(project):
    p = project("b", s=0.40, decisions={"valley_threshold_m2": 3000.0})
    assert run_it(p, "analyse_landform") == 0
    excluded = layer_name(p, "excluded_areas")
    assert float(excluded["area_m2"].sum()) >= 0.99 * p.boundary.area
    assert set(excluded["reason"]) == {"slope"}
    j = report(p)
    assert j["conditions"] == {"network": True, "covering": True}


def test_candidates_without_decision(project):
    p = project("a", d0=10)
    assert run_it(p, "analyse_landform") == 3
    # The variants before the decision are in a separate file, not in landform.gpkg.
    variants_list = p.path_of.landform.with_name("landform-variants.gpkg")
    layers = k.gpkg_layers(variants_list)
    for t in k.value(p.cfg, "landform.valley_threshold_candidates_m2"):
        assert f"valley_lines_k{int(t)}" in layers
    assert not any(r.startswith("valley_lines") for r in k.gpkg_layers(p.path_of.landform))
    j = report(p)
    assert j["code"] == 3 and j["todos"]
    assert set(j["candidates"]) == {"valley_lines_k1000", "valley_lines_k3000",
                                  "valley_lines_k10000"}
    status = k.read_status(p.cfg)["steps"]["02-landform"]
    assert status["status"] == "stopped" and status["open_decision"] == "valley_threshold_m2"


def test_no_variant_leftover_after_decision(project):
    """After the decision the output does not depend on an earlier stop: the variant file is
    deleted and landform.gpkg is the same as after a run without a stop."""
    p = project("a", d0=10, decisions={"valley_threshold_m2": 10000.0})
    assert run_it(p, "analyse_landform") == 0
    direct = k.file_hash(p.path_of.landform)
    p.path_of.landform.unlink()
    write_decision(p, "valley_threshold_m2", None)
    assert run_it(p, "analyse_landform") == 3
    variants_list = p.path_of.landform.with_name("landform-variants.gpkg")
    assert variants_list.exists()
    write_decision(p, "valley_threshold_m2", 10000.0)
    assert run_it(p, "analyse_landform") == 0
    assert not variants_list.exists()
    assert k.file_hash(p.path_of.landform) == direct


def test_external_layer_and_border(project):
    p = project("b", s=0.09, decisions={"valley_threshold_m2": 3000.0})
    k.write_gpkg("data/excluded.gpkg", "road", [{"id": "U1"}],
              [k.level_geom(box(-20, 0, 20, 500))], k.LEVEL_CRS)
    write_config(p, {"project.excluded_layers": ["data/excluded.gpkg|road"], "landform.border_m": 5.0})
    assert run_it(p, "analyse_landform") == 0
    excluded = layer_name(p, "excluded_areas").set_index("reason")
    assert float(excluded.loc["border", "area_m2"]) == pytest.approx(
        p.boundary.area - p.boundary.buffer(-5).area, rel=1e-6)
    # The external layer without the border: 40 m × (498 − 2 · 5) m.
    assert float(excluded.loc["outer_layer", "area_m2"]) == pytest.approx(40 * 488, rel=1e-6)
    j = report(p)
    assert abs(j["covering_deviation"]) <= 1e-3


def test_determinism(project):
    p = project("a", d0=10, decisions={"valley_threshold_m2": 1000.0})
    assert run_it(p, "analyse_landform") == 0
    h1 = k.file_hash(p.path_of.landform)
    r1 = [k.Surface.open_raster(t).z for t in (p.path_of.flow_raster, p.path_of.valley_distance_raster)]
    j1 = (p.path_of.report_dir / "02-landform.json").read_bytes()
    assert run_it(p, "analyse_landform") == 0
    assert k.file_hash(p.path_of.landform) == h1
    r2 = [k.Surface.open_raster(t).z for t in (p.path_of.flow_raster, p.path_of.valley_distance_raster)]
    for x, y in zip(r1, r2):
        np.testing.assert_array_equal(x, y)
    assert (p.path_of.report_dir / "02-landform.json").read_bytes() == j1


def test_bad_input(project):
    p = project("b", decisions={"valley_threshold_m2": 3000.0})
    p.path_of.work_dem.unlink()
    assert run_it(p, "analyse_landform") == 1


def test_wrong_crs(project):
    p = project("b", decisions={"valley_threshold_m2": 3000.0})
    f = k.Surface.open_raster(p.path_of.work_dem)
    k.Surface(f.z, f.transform, "EPSG:3857").write_grid(p.path_of.work_dem)
    assert run_it(p, "analyse_landform") == 1


def test_bad_decision(project):
    p = project("b")
    write_decision(p, "valley_threshold_m2", -5.0)
    assert run_it(p, "analyse_landform") == 1


# --- Unit tests of the drainage net ----------------------------------------------------------

def _outlet_total(flow_net):
    """Sum of the catchment areas of the outlets."""
    acc = flow_net["acc"].ravel()
    ends_out = flow_net["valid"].ravel() & (flow_net["down"] < 0)
    return float(acc[ends_out].sum())


def test_net_pit_and_flat_patch():
    # A bowl with a pit and a level flat patch; the water of every cell reaches the edge.
    y, x = np.mgrid[0:60, 0:80].astype(float)
    z = 0.02 * y + 0.001 * x
    z[20:30, 30:40] = 0.0            # pit (deeper than its surroundings)
    z[40:50, 10:30] = 0.9            # flat patch
    z[0, 0] = np.nan                 # nodata in the corner
    flow_net = d.drainage_net(z, 1.0)
    n_valid = int(np.isfinite(z).sum())
    assert _outlet_total(flow_net) == pytest.approx(n_valid)
    # Outlets are on the edge only (no inner sink).
    ends_out = flow_net["valid"].ravel() & (flow_net["down"] < 0)
    assert np.all(flow_net["breadth"].ravel()[ends_out])
    # The topological fronts hold every valid cell once.
    all_items = np.concatenate(flow_net["levels"])
    assert all_items.size == n_valid == np.unique(all_items).size


def test_net_noisy_surface():
    rng = np.random.default_rng(1)
    y, x = np.mgrid[0:400, 0:400].astype(float)
    z = 0.05 * y + rng.normal(0, 0.05, y.shape)
    flow_net = d.drainage_net(z, 0.5)
    assert _outlet_total(flow_net) == pytest.approx(z.size * 0.25)


# --- Short and parallel side branches (landform.min_side_branch_m) ------------------------------

def _net_grid(surface_fn, n_x=241, n_y=301):
    """Grid with 1 m cells in local coordinates (the transform is local too): x in [−120.25;
    119.75] (the axis falls between two cell centres, as in a working DEM averaged from a
    0.5 m source), y in [0; 300]."""
    from affine import Affine
    x = -120.25 + np.arange(n_x)
    y = 300.0 - np.arange(n_y)
    X, Y = np.meshgrid(x, y)
    tr = Affine(1.0, 0.0, x[0] - 0.5, 0.0, -1.0, y[0] + 0.5)
    return surface_fn(X, Y), tr


def _axis_valley(X, Y):
    """Straight valley (x = 0) with a flat floor on its axis and a wide cross-section: the flow
    splits into parallel branches 1–3 m beside the axis."""
    return 0.08 * Y - 6.0 * np.exp(-(X / 60.0) ** 2)


def test_parallel_branches_are_dropped():
    z, tr = _net_grid(_axis_valley)
    flow_net = d.drainage_net(z, 1.0)
    raw = d.network(flow_net, 3000.0, tr, 1)
    st = {}
    clean = d.network(flow_net, 3000.0, tr, 1, 10.0, st)
    # Without dropping, the order of the main segment on the axis rises because of the branches.
    assert max(s["strahler"] for s in raw) >= 2
    # With dropping, the valley is one first-order line on the axis.
    main = max(clean, key=lambda s: s["catchment_m2"])
    assert main["strahler"] == 1 and st["omitted_side_branch_count"] > 0
    assert np.abs(shapely.get_coordinates(main["geom"])[:, 0]).max() <= 3.0
    assert all(s["strahler"] == 1 for s in clean)


def test_real_side_branch_stays():
    """A 140 m long side valley that arrives at 45° (starting 100 m from the axis) stays, and
    below it the main valley is second-order."""
    def surface_fn(X, Y):
        # Axis of the side valley: (100; 300) → (0; 200); only above the confluence.
        t = np.clip(((X - 0.0) * 100.0 + (Y - 200.0) * 100.0) / 20000.0, 0.0, 1.0)
        dx, dy = X - 100.0 * t, Y - (200.0 + 100.0 * t)
        side_part = np.where(Y >= 195.0, 4.0 * np.exp(-(dx ** 2 + dy ** 2) / 15.0 ** 2), 0.0)
        return _axis_valley(X, Y) - side_part
    z, tr = _net_grid(surface_fn)
    flow_net = d.drainage_net(z, 1.0)
    segments = d.network(flow_net, 1000.0, tr, 1, 10.0)
    side_part = [s for s, xy in zip(segments, (shapely.get_coordinates(s["geom"]) for s in segments))
              if s["strahler"] == 1 and xy[:, 0].max() >= 60.0 and xy[:, 0].min() <= 10.0]
    assert side_part, "the side valley was dropped"
    assert max(s["strahler"] for s in segments) == 2


# --- Main valley lines and the strip of a higher-order valley ---------------------------------

def with_confluence(X, Y, yk=300.0, y_also=90.0):
    """Valley trunk (x = 0) with a side valley that joins where the trunk flattens (y = yk)
    (T-19). Local coordinates, z in metres.

    - Valley floor: 8% gradient above yk, 3% between y_also and yk, 0.5% below y_also (softplus
      transitions, 12 m); the cross-section is a Gaussian valley 12 m deep and 70 m wide.
    - Side valley: a ditch 5 m deep and 18 m wide along the line (0; yk) → (150; yk + 180),
      which shallows to zero over 117 m towards the confluence (t < 0.5), so there is no step."""
    w = 12.0

    def sp(t):
        return w * np.logaddexp(0.0, t / w)

    zf = 100.0 + 0.005 * Y + 0.025 * sp(Y - y_also) + 0.05 * sp(Y - yk)
    cross_section = 12.0 * (1.0 - np.exp(-(X / 70.0) ** 2))
    ux, uy = 150.0, 180.0
    t = np.clip((X * ux + (Y - yk) * uy) / (ux * ux + uy * uy), 0.0, 1.0)
    dx, dy = X - ux * t, Y - (yk + uy * t)
    side_depth = 5.0 * np.minimum(1.0, t / 0.5) * np.exp(-(dx ** 2 + dy ** 2) / 18.0 ** 2)
    return zf + cross_section - side_depth


def confluence_project(project, decisions=None, config=None):
    """Project with the `with_confluence` surface as working DEM (instead of the step 01 output)."""
    from conftest import write_raster
    p = project("b", decisions={"valley_threshold_m2": 3000.0, **(decisions or {})}, config=config)
    f = write_raster(p, p.path_of.work_dem, with_confluence)
    p.surface.write_grid(p.path_of.slope_raster, 100.0 * f.slope)
    return p


def test_main_lines_follow_larger_branch_at_confluence():
    """Unit test (surface of `test_real_side_branch_stays`): every segment is in one main line;
    the outlet main line goes up the branch with the larger catchment at the confluence, the
    other branch is a separate main line that joins the trunk; both list the confluence."""
    def surface_fn(X, Y):
        t = np.clip(((X - 0.0) * 100.0 + (Y - 200.0) * 100.0) / 20000.0, 0.0, 1.0)
        dx, dy = X - 100.0 * t, Y - (200.0 + 100.0 * t)
        side_part = np.where(Y >= 195.0, 4.0 * np.exp(-(dx ** 2 + dy ** 2) / 15.0 ** 2), 0.0)
        return _axis_valley(X, Y) - side_part
    z, tr = _net_grid(surface_fn)
    segs = d.network(d.drainage_net(z, 1.0), 1000.0, tr, 1, 10.0)
    for i, s in enumerate(segs):
        s["id"] = f"S{i + 1}"
    main = d.main_lines(segs)
    assert sorted(t for o in main for t in o["members"]) == list(range(len(segs)))
    trunk = next(o for o in main if o["lower_end"] == "outlet"
                 and min(shapely.get_coordinates(o["geom"])[:, 1]) <= 5.0)
    assert len(trunk["members"]) >= 2 and trunk["strahler_max"] == 2
    assert trunk["receiver_id"] == ""
    # The confluence is near (0; 200); the inflow is the main line of the other branch.
    (x0, y0, ids), = [o for o in trunk["confluences"]]
    assert abs(x0) <= 3.0 and abs(y0 - 200.0) <= 10.0
    m = next(o for o in main if o["id"] in ids)
    assert m["lower_end"] == "confluence" and m["receiver_id"] == trunk["id"]
    assert m["confluences"][-1][:2] == (x0, y0)
    # The trunk continues upwards on the branch with the larger catchment.
    i_up = trunk["members"][trunk["members"].index(next(t for t in trunk["members"]
                                                     if segs[t]["strahler"] == 2)) - 1]
    assert segs[i_up]["catchment_m2"] >= segs[m["members"][-1]]["catchment_m2"]
    # The trunk is one continuous line: no jump at the confluence.
    xy = shapely.get_coordinates(trunk["geom"])
    assert np.hypot(*np.diff(xy, axis=0).T).max() <= 1.5


def test_secondary_valley_strip_decision(project):
    """The strip of a higher-order valley is not excluded without a decision (code 3, with the
    measured numbers per valley); it is excluded as decided; an unknown ID gives code 1."""
    p = confluence_project(project)
    assert run_it(p, "analyse_landform") == 3
    j = report(p)
    second_set = {m["id"]: m for m in j["secondary_valleys"]}
    assert second_set and j["excluded_m2"]["secondary_valley"] == 0.0
    for m in second_set.values():
        assert m["strahler"] >= 2 and m["catchment_m2"] > 0 and m["length_m"] > 0
        assert m["gradient_pct"] > 0 and m["strip_m2"] > 0
    assert k.read_status(p.cfg)["steps"]["02-landform"]["open_decision"] == \
        "secondary_valley_exclusion"
    # Main lines: the trunk (highest order 2) holds the side branch as an inflow.
    main_lns = layer_name(p, "valley_main_lines").set_index("id")
    trunk = main_lns[main_lns["strahler_max"] == 2]
    assert len(trunk) == 1 and trunk.iloc[0]["lower_end"] == "outlet"
    assert set(main_lns.index) - set(trunk.index) <= set(trunk.iloc[0]["inflows"].split(","))
    assert len(layer_name(p, "valley_confluences")) >= 1

    vid = sorted(second_set)[0]
    write_decision(p, "secondary_valley_exclusion", [vid])
    assert run_it(p, "analyse_landform") == 0
    assert report(p)["excluded_m2"]["secondary_valley"] == pytest.approx(second_set[vid]["strip_m2"],
                                                                          rel=1e-3)
    write_decision(p, "secondary_valley_exclusion", [])
    assert run_it(p, "analyse_landform") == 0
    assert report(p)["excluded_m2"]["secondary_valley"] == 0.0
    write_decision(p, "secondary_valley_exclusion", ["V99"])
    assert run_it(p, "analyse_landform") == 1


# --- Flattening in the strip of a higher-order valley (possible keypoint) ----------------------

def test_flattening_in_strip_is_flagged(project, capsys):
    """On the surface with a confluence the lower flattening of the trunk (y = 90 m, 3% → 0.5%) is
    in the strip of a trunk segment. The output and the JSON say so per segment; if that strip is
    excluded, a "Warning" line in the `====` block at the end says it too; with `[]` it does not."""
    p = confluence_project(project)
    assert run_it(p, "analyse_landform") == 3
    output = capsys.readouterr().out
    j = report(p)
    flattens = [m for m in j["secondary_valleys"] if m["flattening_in_strip"]]
    assert flattens and flattens[0]["flattening_r_min"] <= 0.85
    assert abs(flattens[0]["flattening_z_m"] - 100.45) <= 0.5
    assert "flattening in the strip: yes" in output
    assert j["warning"] == []                       # without a decision the to-do says it
    assert any("There is a flattening in the strip" in t for t in j["todos"])
    vid = flattens[0]["id"]

    write_decision(p, "secondary_valley_exclusion", [vid])
    assert run_it(p, "analyse_landform") == 0
    rows = capsys.readouterr().out.rstrip().splitlines()
    tail = rows[rows.index("=" * 72):]
    assert any(s.startswith(f"Warning: there is a flattening in the strip of excluded {vid}") for s in tail)
    assert any("in_excluded_strip" in s for s in tail)
    assert tail[-1] == "Step 02 done (0)."
    assert len(report(p)["warning"]) >= 2

    write_decision(p, "secondary_valley_exclusion", [])
    assert run_it(p, "analyse_landform") == 0
    assert "Warning" not in capsys.readouterr().out
    assert report(p)["warning"] == []


def test_strip_flattening_unit():
    """Unit test on surface `a` (valley axis x = 0, keypoint around y = 330 m): the flattening in
    the strip comes with r and z; above it there is none; strip width, distance from the valley
    end and `r_max` filter."""
    f = k.synthetic_surface("a", cell=1.0, d0=10.0)
    boundary = k.synthetic_boundary()
    main_line = k.level_geom(LineString([(0, 480), (0, 20)]))
    within = k.level_geom(LineString([(0, 360), (0, 310)]))
    above = k.level_geom(LineString([(0, 480), (0, 420)]))
    flattens = d.strip_flattening(f, main_line, within, 10.0, 50.0, 0.85, boundary, 50.0)
    assert len(flattens) == 1 and flattens[0]["r"] <= 0.6
    x, y = k.local_coords(flattens[0]["x"], flattens[0]["y"])
    assert abs(x) < 0.01 and 320 <= y <= 350
    assert d.strip_flattening(f, main_line, above, 10.0, 50.0, 0.85, boundary, 50.0) == []
    assert d.strip_flattening(f, main_line, within, 0.0, 50.0, 0.85, boundary, 50.0) == []
    assert d.strip_flattening(f, main_line, within, 10.0, 50.0, 0.1, boundary, 50.0) == []
    # A flattening within 400 m of the valley end does not count (the valley ends at y = 1 m).
    assert d.strip_flattening(f, main_line, within, 10.0, 50.0, 0.85, boundary, 400.0) == []


# --- Comparison table of the valley threshold variants ----------------------------------------

def test_threshold_table(project, capsys):
    """A run without a threshold gives a comparison table per threshold at the end of the output
    and in the JSON: number of segments and main lines, shortest branch, total primary length."""
    p = project("a", d0=10)
    assert run_it(p, "analyse_landform") == 3
    rows = capsys.readouterr().out.rstrip().splitlines()
    tail = rows[rows.index("=" * 72):]
    assert any(s.startswith("Valley threshold variants") for s in tail)
    j = report(p)
    table_data = j["threshold_table"]
    thresholds = k.value(p.cfg, "landform.valley_threshold_candidates_m2")
    assert [r["threshold_m2"] for r in table_data] == [float(t) for t in thresholds]
    for r in table_data:
        assert r["layer_name"] in j["candidates"] and r["segment_count"] == j["candidates"][r["layer_name"]]["valley_count"]
        assert r["main_line_count"] >= 1 and r["main_line_count"] <= r["segment_count"]
        assert r["primary_count"] <= r["segment_count"]
        assert r["shortest_m"] > 0 and r["primary_total_length_m"] >= 0
        assert any(s.strip().startswith(f"{r['threshold_m2']:g}") for s in tail)
    # A larger threshold: not more segments.
    assert [r["segment_count"] for r in table_data] == sorted((r["segment_count"] for r in table_data),
                                                      reverse=True)
