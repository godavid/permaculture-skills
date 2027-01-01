"""Making variants must not modify the original plan, and must measure in metres."""
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import geopandas as gpd
import pytest
from shapely.geometry import LineString, box

import project_status
import fix_locally
import draw_bundles
import common as k
import draw_passes
import draw_variant as v
from conftest import run_it, write_excluded, write_config
from test_draw_guidelines import FULL_DECISION, a_project
from test_draw_bundles import THRESHOLDS


def inputs(project):
    p = a_project(project, decisions=FULL_DECISION)
    write_config(p, THRESHOLDS)
    write_excluded(p, [])
    done = {"01-prepare": [p.path_of.source_dem, k.value(p.cfg, "project.boundary")],
            "02-landform": [p.path_of.work_dem, p.path_of.slope_raster, k.value(p.cfg, "project.boundary")],
            "03-keypoints": [p.path_of.work_dem]}
    for step, sources in done.items():
        k.update_status(p.cfg, step, 0, sources, ["dem.*"], [], [p.path_of.work_dem], {})
    assert run_it(p, "draw_guidelines") == 0
    return p


def fingerprint(p):
    return {f: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in p.path_of.output_dir.rglob("*") if f.is_file()}


def test_spacing_at_the_machine_limit_allows_roundoff_only(project, monkeypatch):
    p = inputs(project)
    write_config(p, {"equipment.max_width_m": 3.6})
    # Stop as soon as the gate lets a drawing begin. 4.1 - 0.5 is just below 3.6.
    seen = []
    def reached_drawing(cfg, quiet):
        seen.append(k.value(cfg, "pattern.row_spacing_m"))
        return k.CODE_CONDITION_FAILED
    monkeypatch.setattr(v.draw_guidelines, "run_it", reached_drawing)
    for width, code in ((4.1, k.CODE_CONDITION_FAILED), (4.099, k.CODE_BAD_INPUT)):
        assert run_it(p, "draw_variant", "--target", f"gap-{width}", "--tree-spacing", 4,
                      "--row-spacing", width) == code
    assert seen == [4.1]


def test_redraw_and_control(project):
    p = inputs(project)
    original = fingerprint(p)
    target = Path("variant")
    code = run_it(p, "draw_variant", "--target", target, "--tree-spacing", 4, "--pass-spacing", 6,
                 "--row-spacing", 24, "--curve-base", 2, "--curve-margin", 2, "--smoothing", 5, "--straightness", 50,
                 "--skew", 0)
    assert code in (0, 2) and fingerprint(p) == original
    j = json.loads((target / "summary.json").read_text())
    rows = k.read_gpkg(target / "pattern.gpkg", "rows")
    assert j["geometry_ok"] == (code == 0)
    assert j["adjustment"]["guidelines.skew_pct"] == 0
    assert j["adjustment"]["bundle.straightness_m"] == 50
    assert j["row_count"] == len(rows) > 1
    assert j["tree_count"] == sum(math.floor(h / 4) + 1 for h in rows.length)
    assert j["row_length_m"] == pytest.approx(rows.length.sum(), abs=1e-4)
    assert j["row_spacing"]["tightest_allowed_m"] == 23.5
    assert 0 < j["coverage_share"]["row_strip_ratio"] <= 1
    assert [x["step_m"] for x in j["curve"]] == list(v.STEPS)
    assert j["passes"]["n_items"] > 0
    assert j["workable_edge_m"] == j["machine_width_m"]/2
    assert j["min_side_offset_m"] >= j["workable_edge_m"]
    assert j["tight_side_offset_rows"] == []
    assert j["passes"]["min_side_offset_m"] >= j["passes"]["half_machine_width_m"]
    assert 0 < j["distance_val"]["p50_m"] < j["distance_val"]["p90_m"]
    assert (target / "route-distance.tif").is_file()
    assert all(x["tight_row_count"] == 0 for x in j["passes"]["curve"])
    assert j["file_sha256"] == {f: hashlib.sha256((target / f).read_bytes()).hexdigest()
                               for f in ("pattern.gpkg", "passes.gpkg", "landform.gpkg")}
    assert j["file_sha256"]["landform.gpkg"] == original[p.path_of.landform]
    assert not j["banned_rows"]
    assert (target / "report/04-guidelines.json").exists()
    assert (target / "report/07-measure.json").exists()
    assert not (target / "stakeout.gpkg").exists()

    # Measure the pattern drawn in the original project meanwhile, without changing it.
    assert run_it(p, "draw_bundles") == 0
    new = fingerprint(p)
    assert run_it(p, "draw_variant", "--target", "control", "--tree-spacing", 5,
                  "--metrics-only") in (0, 2)
    assert fingerprint(p) == new
    c = json.loads(Path("control/summary.json").read_text())
    assert c["sha256"]["pattern.gpkg"] == k.file_hash(p.path_of.pattern) != j["sha256"]["pattern.gpkg"]
    assert c["file_sha256"] == {"pattern.gpkg": new[p.path_of.pattern], "landform.gpkg": new[p.path_of.landform]}
    for file_path, digest in c["file_sha256"].items():
        assert hashlib.sha256((Path("control") / file_path).read_bytes()).hexdigest() == digest
    assert c["metrics_only"] and c["passes"] is None
    assert c["workable_edge_m"] == 0.
    assert c["adjustment"]["pattern.row_spacing_m"] == 25


def test_local_repair_and_gap_in_a_new_folder(project):
    p = inputs(project)
    original = fingerprint(p)
    target = Path("local")
    code = run_it(p, "draw_variant", "--target", target, "--tree-spacing", 4, "--pass-spacing", 6,
                 "--local", "--pass-curve-cut", "--gap", 10)
    assert code in (0, 2) and fingerprint(p) == original
    j = json.loads((target / "summary.json").read_text())
    assert j["geometry_ok"] == (code == 0)
    assert j["min_side_offset_m"] >= j["workable_edge_m"]
    assert j["gap"]["gap_m"] == 10 and "trimming" in j["local"]
    assert not (target / "stakeout.gpkg").exists()


def test_local_smoothing_keeps_distant_points_and_ends():
    g = LineString([(0, 0), (10, 0), (50, 0), (52, 1), (94, 1), (109, 1)])
    assert draw_passes.tight_curves(g, 12.)
    v = fix_locally.smooth(g, 12.)
    assert not draw_passes.tight_curves(v, 12.)
    assert v.coords[:2] == g.coords[:2] and v.coords[-2:] == g.coords[-2:]
    assert fix_locally.smooth(v, 12.) is v


def test_local_smoothing_flattens_one_short_apex_without_moving_the_approach():
    radius = 12.
    bend = LineString([(x, -x**2 / (2 * radius * .9)) for x in range(-40, 41, 2)])
    assert draw_passes.tight_curves(bend, radius, continuous=True)
    fitted = fix_locally.smooth(bend, radius, continuous=True)
    for line in (fitted, k._round_geom(fitted)):
        assert line.is_simple and not draw_passes.tight_curves(line, radius, continuous=True)
        assert line.hausdorff_distance(bend) <= .5
    assert fitted.coords[:15] == bend.coords[:15] and fitted.coords[-15:] == bend.coords[-15:]
    assert fix_locally.smooth(fitted, radius, continuous=True) is fitted


def test_local_smoothing_leaves_an_unresolved_bend_for_the_final_check():
    bend = LineString([(x, -x**2 / (2 * 12 * .8)) for x in range(-40, 41, 2)])
    assert fix_locally.smooth(bend, 12., continuous=True) is bend
    assert draw_passes.tight_curves(bend, 12., continuous=True)


def test_local_edge_also_trims_the_rip_and_restations():
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=True)
    g = LineString([(1, 5), (149, 5)])
    place = box(0, 0, 150, 10).difference(box(73, 6, 77, 11))
    log = {"smoothing": []}
    row_line = dict(id="K1-k0", geom=g, rip=[(10., 125.)], l1_end=[None, None])
    new, cut_out = fix_locally.repair([row_line], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve, log)
    assert len(new) == 2 and len(cut_out) == 3 and len(log["trimming"]) == 3
    assert all(s["geom"].distance(place.boundary) >= 3 for s in new)
    assert sum(s["geom"].length for s in new) + sum(h.length for _, _, h in cut_out) == pytest.approx(g.length)
    assert new[0]["geom"].interpolate(new[0]["rip"][0][0]).x == pytest.approx(11.)
    assert new[1]["geom"].interpolate(new[1]["rip"][0][1]).x == pytest.approx(126.)
    assert new[0]["rip"][0][1] == pytest.approx(new[0]["geom"].length)
    assert new[1]["rip"][0][0] == 0.
    p.turn_area = 10.
    log["new_turn_area"] = True
    new, _ = fix_locally.repair([row_line], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve, log)
    assert len(log["new_ends"]) == 4
    for s in new:
        for v in s["l1_end"]:
            assert LineString(v).length == pytest.approx(10.)
            assert LineString(v).distance(place.boundary) >= 3.


def test_local_repair_clips_a_narrow_bite_between_samples(monkeypatch):
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=True, turn_area=10., tolerance=.5)
    g = LineString([(x, 10) for x in range(10, 211, 2)])
    place = box(0, 0, 220, 20).difference(box(101.25, 9, 101.5, 21))
    old_ends = [[(10, 10), (9, 10)], [(210, 10), (211, 10)]]
    row = dict(id="A", geom=g, rip=[(10., 180.)], l1_end=old_ends, turn_area_conflict=True)
    log = {"smoothing": [], "new_turn_area": True, "offset": True}
    monkeypatch.setattr(fix_locally, "push_aside", lambda *_: pytest.fail("An uncovered row must not shift"))
    new, cuts = fix_locally.repair([row], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve, log)
    left, right = new
    a, b = left["geom"], right["geom"]
    assert a.coords[0] == g.coords[0] and b.coords[-1] == g.coords[-1]
    assert left["l1_end"][0] == old_ends[0] and right["l1_end"][1] == old_ends[1]
    assert all("turn_area_conflict" not in s for s in new)
    for h in (a, b, LineString(left["l1_end"][1]), LineString(right["l1_end"][0])):
        assert place.covers(h) and h.distance(place.boundary) >= p.machine_width / 2
    for turn in (left["l1_end"][1], right["l1_end"][0]):
        assert LineString(turn).length == pytest.approx(p.turn_area)
    assert left["rip"][0] == pytest.approx((10., a.length))
    assert right["rip"][0] == pytest.approx((0., 180. - (g.length - b.length)))
    assert [end["s_m"] for end in log["new_ends"]] == pytest.approx([a.length, g.length - b.length])
    (source, reason, removed), = cuts
    assert source is row and reason == "workable_edge"
    assert removed.coords[0] == a.coords[-1] and removed.coords[-1] == b.coords[0]
    assert a.length + removed.length + b.length == pytest.approx(g.length)
    assert log["trimming"] == [{"original_id": "A", "length_m": removed.length}]

    # Only the left piece becomes too short once its new headland is reserved.
    p.min_row = 80.
    new, cuts = fix_locally.repair([row], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve, log)
    assert len(new) == 1 and new[0]["geom"].equals(b)
    assert len(cuts) == 1 and cuts[0][2].length == pytest.approx(g.length - b.length)


def test_local_repair_never_extends_a_headland_across_an_exterior_piece():
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=False, turn_area=10.)
    g = LineString([(-80, 10), (200, 10)])
    place = box(0, 0, 210, 20).difference(box(50, 0, 105, 21))
    row = dict(id="B", geom=g, l1_end=[[(-80, 10), (-81, 10)], None], turn_area_conflict=True)
    new, cuts = fix_locally.repair([row], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve,
                                  {"smoothing": []})
    assert len(new) == len(cuts) == 2
    assert all(place.covers(s["geom"]) and s["turn_area_conflict"] for s in new)
    assert new[0]["l1_end"][0] is None
    assert sum(s["geom"].length for s in new) + sum(h.length for _, _, h in cuts) == pytest.approx(g.length)


def test_local_repair_flags_a_turn_in_a_machine_tight_strip():
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=False, turn_area=10.)
    g = LineString([(5, 10), (210, 10)])
    place = box(0, 0, 220, 20).difference(box(0, 12, 25, 21)).difference(box(101.25, 9, 101.5, 21))
    row = dict(id="B", geom=g, l1_end=[[(5, 10), (4, 10)], None])
    left, right = fix_locally.repair([row], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve,
                                     {"smoothing": []})[0]
    assert left["l1_end"][0] is None and left["turn_area_conflict"]
    assert not right.get("turn_area_conflict")


def test_local_repair_rechecks_turns_at_an_unchanged_end():
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=False, turn_area=10.)
    place = box(0, 0, 220, 20).difference(box(14, 9, 15, 21)).difference(box(101.25, 9, 101.5, 21))
    row = dict(id="B", geom=LineString([(20, 10), (210, 10)]), turn_area_conflict=True,
               l1_end=[[(20, 10), (8, 10)], [(210, 10)]])
    (left, right), _ = fix_locally.repair([row], place, p, draw_bundles._cut_ends, draw_bundles.cut_curve,
                                          {"smoothing": [], "new_turn_area": True})
    assert left["l1_end"][0] is None and left["turn_area_conflict"]
    assert right["l1_end"][1] == [(210, 10)] and not right.get("turn_area_conflict")


def test_local_repair_drops_a_wholly_exterior_row():
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=False)
    row = dict(id="B", geom=LineString([(10, 40), (210, 40)]))
    new, cuts = fix_locally.repair([row], box(0, 0, 220, 20), p, draw_bundles._cut_ends,
                                   draw_bundles.cut_curve, {"smoothing": []})
    assert new == [] and cuts == [(row, "workable_edge", row["geom"])]


@pytest.mark.parametrize("points", [
    [(10, 10), (90, 90), (10, 90), (90, 10)],
    [(10, 10), (90, 90), (10, 90), (10, 10)],
])
def test_local_repair_rejects_crossed_or_closed_rows(points):
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., fs=False)
    with pytest.raises(ValueError, match="simple, open line"):
        fix_locally.repair([dict(id="C", geom=LineString(points))], box(0, 0, 100, 100), p,
                           draw_bundles._cut_ends, draw_bundles.cut_curve, {"smoothing": []})


def test_local_shift_at_the_edge_is_limited():
    p = SimpleNamespace(min_row=40., machine_width=6., r_machine=12., tolerance=.5)
    g = LineString([(x, 5) for x in range(10, 111)])
    place = box(0, 0, 120, 10).difference(box(45, 7.75, 75, 11))
    new = fix_locally.push_aside(g, place, p)
    assert new.distance(place.boundary) >= 3 and new.hausdorff_distance(g) <= .5
    assert new.coords[0] == g.coords[0] and new.coords[-1] == g.coords[-1]
    assert not draw_passes.tight_curves(new, 12., continuous=True)
    p.tolerance = .1
    assert fix_locally.push_aside(g, place, p) is g


def test_new_or_removed_exclusion_is_stale(project):
    p = inputs(project)
    write_config(p, {"project.excluded_layers": ["data/boundary.gpkg|boundary"]})
    assert run_it(p, "draw_variant", "--target", "trial", "--tree-spacing", 5) == 1
    assert not Path("trial").exists()
    k.update_status(p.cfg, "02-landform", 0, [p.path_of.work_dem, "data/boundary.gpkg|boundary"],
                      ["dem.*"], [], [], {})
    with pytest.raises(ValueError, match="does not match"):
        v.precheck(p.cfg, False)
    write_config(p, {"project.excluded_layers": []})
    steps = project_status.check(p.cfg)
    assert all(e["stale"] for e in steps if e["step"] >= "02")


def test_short_curve_location_and_scale():
    g = LineString([(0, 0), (20, 0), (22, 2), (42, 2)])
    row_line = gpd.GeoDataFrame([{"id": "T", "geometry": g}], crs="EPSG:32633")
    short, _, long_len = v.curves(row_line, 10.0)
    assert short["tight_row_count"] == 1 and long_len["tight_row_count"] == 0
    p = short["tight_curves"][0]
    assert p["id"] == "T" and p["radius_m"] < 10.0
    assert g.interpolate(p["s_m"]).coords[0] == pytest.approx((p["x"], p["y"]))


def test_one_sided_and_unmeasurable_valley():
    def point_item(backward, forward, bad):
        return {"type_name": "valley", "outward_backward_pct": backward,
                "outward_forward_pct": forward, "bad": bad}

    s = v.valleys([{"row_id": "A", "crossings": [
        point_item(None, None, False), point_item(-1, None, True), point_item(1, 1, False), {"type_name": "ridge"}]}])
    assert s["n_items"] == 3 and s["flagged_count"] == 1
    assert s["incomplete_flagged_count"] == 1 and s["two_sided_flagged_count"] == 0
    assert s["two_sided_metrics_count"] == s["neither_side_measurable_count"] == 1
    assert len(s["incomplete"]) == 2 and s["incomplete"][0]["row_id"] == "A"


def test_pass_in_another_metric_crs(project):
    p = project("b")
    rows = gpd.GeoDataFrame([
        {"id": str(i), "block_id": "A", "k": i, "geometry": LineString([(0, y), (150, y)])}
        for i, y in enumerate([0, 25])], crs="EPSG:32633")
    forbidden = box(65, 0, 85, 25)
    m = draw_passes.design_it(rows, box(-5, -5, 155, 30), forbidden, 5, p.cfg, v.STEPS)
    assert m.crs == rows.crs
    assert m.id.is_unique and (m.distance(forbidden) >= 2.5).all()


def test_incomplete_terrain_is_rejected(project):
    p = project("b")
    x, y = p.boundary.centroid.coords[0]
    g = LineString([(x, y), (x + 700, y)])
    row_line = gpd.GeoDataFrame([{"id": "H1", "geometry": g}], crs=p.crs)
    with pytest.raises(ValueError, match="Line H1 has missing"):
        v.elevation_check(p.surface, row_line, 2)


@pytest.mark.parametrize("crs", ["EPSG:4326", "EPSG:2263"])
def test_degrees_and_feet_are_not_metres(project, crs):
    p = project("b")
    p.cfg["project"]["crs"] = crs
    with pytest.raises(ValueError, match="metre"):
        v.precheck(p.cfg, False)


def test_does_not_overwrite_and_rejects_bad_input(project):
    p = project("b")
    for target, tree_spacing, option_item in [(p.path_of.output_dir, 4, []), ("trial", "nan", []),
                               ("trial", 4.00001, []), ("trial", .0001, []),
                               ("trial", 4, ["--metrics-only", "--row-spacing", 22]),
                               ("trial", 4, ["--metrics-only", "--local"]),
                               ("trial", 4, ["--new-turn-area"]),
                               ("trial", 4, ["--rim-offset-shift"]),
                               ("trial", 4, ["--metrics-only", "--pass-spacing", 5, "--gap", 10]),
                               ("trial", 4, ["--gap", 10]),
                               ("trial", 4, ["--curve-margin", -1]),
                               ("trial", 4, ["--straightness", "-1"]),
                               ("trial", 4, ["--straightness", "inf"]),
                               ("trial", 4, ["--metrics-only", "--straightness", 100])]:
        assert run_it(p, "draw_variant", "--target", target, "--tree-spacing", tree_spacing, *option_item) == 1
    assert not Path("trial").exists()


def test_skew_with_a_new_start_line(project):
    p = inputs(project)
    original = fingerprint(p)
    target = Path("skewed")
    code = run_it(p, "draw_variant", "--target", target, "--tree-spacing", 4, "--skew", 0.5)
    assert code in (0, 2) and fingerprint(p) == original
    info = json.loads((target / "summary.json").read_text())
    assert info["adjustment"]["guidelines.skew_pct"] == 0.5
    assert (target / "report/04-guidelines.json").exists()
    new = k.read_gpkg(target / "guidelines.gpkg", "start_lines").set_index("id")
    old = k.read_gpkg(p.path_of.guidelines, "start_lines").set_index("id")
    assert new.loc["KV1-C", "skew_pct"] == 0.5
    assert old.loc["KV1-C", "skew_pct"] == 0.0
    assert not new.loc["KV1-C", "geometry"].equals(old.loc["KV1-C", "geometry"])
    assert info["sha256"]["work-dem.tif"] == k.file_hash(p.path_of.work_dem)


def test_skew_limits_and_control(project, capsys):
    p = project("b", config={"guidelines.skew_margin_max_pct": 0.6})
    for value in [-0.1, 0.61, "nan", "inf"]:
        assert run_it(p, "draw_variant", "--target", "trial", "--tree-spacing", 4, "--skew", value) == 1
        output = capsys.readouterr()
        assert "0 and 0.60" in output.out + output.err
    assert run_it(p, "draw_variant", "--target", "trial", "--tree-spacing", 4,
                  "--skew", 0, "--metrics-only") == 1
    output = capsys.readouterr()
    assert "With --metrics-only" in output.out + output.err
    assert not Path("trial").exists()


def test_bundle_direction_segments():
    short = LineString([(0., 0.), (30., 0.)])
    long_len = LineString([(0., 0.), (200., 0.)])
    e = dict(length=230., length_long=200., rows=[(0, short), (1, long_len)],
             rips=[[(0., 30.)], [(25., 50.), (60., 80.)]])
    ctx = SimpleNamespace(direction=None, P=SimpleNamespace(fs=True, long_len=150.))
    assert draw_bundles.rank(ctx, e) == 230.
    assert draw_bundles.rank(ctx, e, "length_long") == 200.
    ctx.direction = lambda g: 2*g.length
    assert draw_bundles.rank(ctx, e) == 380.
    assert draw_bundles.rank(ctx, e, "length_long") == 290.
    ctx.P.fs = False
    assert draw_bundles.rank(ctx, e) == 690.


def test_direction_needs_a_pair_inside_the_boundary(monkeypatch):
    import check_ridge_flow
    import numpy as np
    from conftest import _base_config
    cfg = _base_config()
    t = SimpleNamespace(code=np.array([-1, -1]), o=SimpleNamespace(reason=np.array(["few", "few"])),
                        par=[{}, {}, {}])
    monkeypatch.setattr(check_ridge_flow, "read_in", lambda *a: (t, {"input_sha256": {}}, None, None))
    monkeypatch.setattr(check_ridge_flow, "numbers_list", lambda c: SimpleNamespace())
    with pytest.raises(ValueError, match="No identified"):
        v.direction_metric(cfg, 1., 10.)
    t.code[:] = 2
    t.o.reason = np.array(["verified", "verified"])
    assert v.direction_metric(cfg, 1., 10.)[1]["side_count"] == 1


def test_direction_invalid_number(project):
    p = inputs(project)
    for switch_flag, number in (("--direction-weight", -1), ("--direction-weight", "nan"), ("--direction-band", 5)):
        assert run_it(p, "draw_variant", "--target", "direction", "--tree-spacing", 4, switch_flag, number) == 1
        assert not Path("direction").exists()


def test_order_by_direction_can_change(monkeypatch):
    # The direction of the third guide improves after trimming, so it overtakes the second.
    # Taking its old rank as an upper bound would have left it out.
    p = SimpleNamespace(fs=False, min_row=40., long_len=150.)
    ctx = SimpleNamespace(direction=lambda g: g.length if g.coords[0][1] == 1 else 0., P=p)
    def new(ctx, i, base, long_len):
        h = [100., 90., 80.][i] - len(base)
        y = int(i == 2 and bool(base))
        return dict(length=h, rows=[(0, LineString([(0., y), (h, y)]))])
    monkeypatch.setattr(draw_bundles, "build_bundle", new)
    for direction, expected in ((ctx.direction, [0, 2, 1]), (None, [0, 1, 2])):
        ctx.direction, base = direction, []
        for i, e in draw_bundles.queue_up(ctx, [(0, j) for j in range(3)], base):
            base.append(i)
        assert base == expected


def test_minimum_of_saved_lines():
    g = gpd.GeoDataFrame(dict(id=["a", "b", "c", "d"], geometry=[
        LineString([(0., 0.), (x, 0.)]) for x in (35., 39.9984, 39.9985, 40.)]))
    assert v.too_short(g, 40.) == ["a", "b"]
    for x in (math.nan, math.inf, -1., 0.):
        with pytest.raises(ValueError, match="positive"):
            v.too_short(g, x)
