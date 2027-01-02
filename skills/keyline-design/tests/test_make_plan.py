"""The one-command planner: answers, avoid layers, choices and one whole run on a synthetic valley."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
import shapely

import make_plan as m
import plan_report

CRS = "EPSG:32633"
E0, N0 = 499900.0, 5099900.0


def terrain(folder, unit=None, crs=CRS):
    """A 220 m valley that falls south and flattens halfway, on 1 m cells."""
    y, x = np.mgrid[0:260, 0:260].astype(float)
    x, y = x - 30, 230 - y
    fall = np.where(y > 100, 200 + (y - 100) * 0.045, 200 - (100 - y) * 0.018)
    z = fall + 0.03 * np.abs(x - 100) + 0.00012 * (x - 100) ** 2
    with rasterio.open(folder / "dem.tif", "w", driver="GTiff", width=260, height=260, count=1, dtype="float32",
                       crs=crs, transform=from_origin(E0 - 30, N0 + 230, 1, 1), nodata=-9999) as dst:
        dst.write(z.astype("float32"), 1)
        if unit:
            dst.set_band_unit(1, unit)
    land = shapely.box(E0, N0, E0 + 200, N0 + 200)
    gpd.GeoDataFrame({"id": ["1"]}, geometry=[land], crs=CRS).to_crs(4326).to_file(folder / "land.geojson", driver="GeoJSON")
    return land


def site(folder, **more):
    data = {"name": "Test <valley>", "boundary": "land.geojson", "terrain": "dem.tif", "use": "silvopasture",
            "machine": {"width_m": 4, "turning_radius_m": 4}, "row_spacing_m": 24, "tree_spacing_m": 4, **more}
    (folder / "site.json").write_text(json.dumps(data), encoding="utf-8")
    return folder / "site.json"


@pytest.mark.parametrize("change, text", [
    ({"boundary": ""}, "boundary"), ({"use": "golf"}, "use"), ({"machine": "tractor"}, "machine"),
    ({"machine": {"turning_radius_m": 5}}, "width_m"), ({"row_spacing_m": 3}, "machine width"),
    ({"row_spacing_m": "20"}, "row_spacing_m"), ({"tree_spacing_m": True}, "tree_spacing_m"),
    ({"rows": 3}, "Unknown field"), ({"layout": "contour"}, "layout"), ({"layout": None}, "layout")])
def test_wrong_answers_name_the_field(change, text):
    with pytest.raises(m.SiteError, match=text):
        m.answers({"boundary": "a.kml", "machine": {"width_m": 3, "turning_radius_m": 6}, **change})


def test_defaults_are_told():
    a, why = m.answers({"boundary": "a.kml"})
    assert a["use"] == "silvopasture" and a["spacing"] >= a["width"] + 0.5
    told = " ".join(why)
    for word in ("Use was not given", "Machine was not given", "Row spacing was not given", "Tree spacing was not given"):
        assert word in told
    assert m.answers({"boundary": "a.kml", "machine": "none"})[0]["width"] == m.HAND[0]


@pytest.mark.parametrize("spacing, tolerance, expected", [
    (6.5, 0.5, 6), (6.9, 0.5, 6.4), (7, 0.5, 6.5), (25, 0.5, 12.5), (7, 0.75, 6.25)])
def test_spacing_between_bundles_fits_the_drawers_limits(tmp_path, spacing, tolerance, expected):
    project = m.Project(tmp_path)
    project.set("metrics.row_spacing_tol_m", tolerance)
    a, _ = m.answers({"boundary": "site.kml", "machine": {"width_m": 6}, "row_spacing_m": spacing, "layout": "water"})
    changes = m.plan_settings(project, a, m.RUN_THROUGH, "", a["spacing"])
    assert changes["bundle__wedge_min_spacing_m"] == pytest.approx(expected)


@pytest.mark.parametrize("width, setback, spacing, expected", [
    (6, 0, 25, 24.5), (6, 0, 6.5, 6), (6, 0, 31, 30.5), (4, 10, 24, 24)])
def test_parallel_groups_never_narrow_an_alley(tmp_path, width, setback, spacing, expected):
    a, _ = m.answers({"boundary": "site.kml", "machine": {"width_m": width}, "row_spacing_m": max(spacing, width + .5),
                      "row_setback_m": setback})
    assert a["layout"] == "parallel"
    changes = m.plan_settings(m.Project(tmp_path), a, m.RUN_THROUGH, "", spacing)
    assert changes["bundle__wedge_min_spacing_m"] == pytest.approx(expected)


def test_explicit_bundle_spacing_stays_fixed_in_the_wider_plan(tmp_path):
    project = m.Project(tmp_path)
    project.fixed.add("bundle.wedge_min_spacing_m")
    project.set("bundle.wedge_min_spacing_m", 18.5)
    assert "bundle__wedge_min_spacing_m" not in m.plan_settings(project, {"width": 6}, m.CUT_FOR_WATER, "", 31)


def test_oversize_spacing_tolerance_still_allows_a_wider_plan(tmp_path):
    project = m.Project(tmp_path)
    project.set("metrics.row_spacing_tol_m", 0.6)
    narrow, wide = [m.plan_settings(project, {"width": 6, "layout": "water"}, m.CUT_FOR_WATER, "", spacing)
                    for spacing in (6.5, 12.5)]
    assert narrow["bundle__wedge_min_spacing_m"] == 6
    assert wide["bundle__wedge_min_spacing_m"] == 6.5


@pytest.mark.parametrize("tolerance", [-0.5, "0.5", True, float("nan")])
def test_spacing_tolerance_must_be_a_nonnegative_number(tmp_path, tolerance):
    project = m.Project(tmp_path)
    project.set("metrics.row_spacing_tol_m", tolerance)
    with pytest.raises(m.SiteError, match="row_spacing_tol_m"):
        m.plan_settings(project, {"width": 6}, m.CUT_FOR_WATER, "", 6.5)


def test_avoid_needs_a_margin_for_lines(tmp_path):
    land = shapely.box(E0, N0, E0 + 200, N0 + 200)
    road = gpd.GeoDataFrame(geometry=[shapely.LineString([(E0 + 50, N0), (E0 + 50, N0 + 200)])], crs=CRS)
    road.to_file(tmp_path / "road.gpkg", driver="GPKG")
    out = tmp_path / "data"
    out.mkdir()
    with pytest.raises(m.SiteError, match="margin_m"):
        m.avoid_layers([{"name": "road", "file": "road.gpkg"}], tmp_path, out, CRS, land)
    layers, told, _ = m.avoid_layers([{"name": "road", "file": "road.gpkg", "margin_m": 5}], tmp_path, out, CRS, land)
    path, layer = layers[0].split("|")
    area = gpd.read_file(tmp_path / path, layer=layer).geometry.iloc[0]
    assert area.area == pytest.approx(10 * 200, rel=0.05) and "5 m" in told[0]


def test_heights_in_feet_are_refused(tmp_path):
    terrain(tmp_path, unit="ft")
    with pytest.raises(m.SiteError, match="feet"):
        m.own_terrain(tmp_path / "dem.tif", m.fetch_terrain.read_boundary(tmp_path / "land.geojson"), tmp_path)


def plan(family, length, risk, ok=True):
    return dict(id=family, family=family, title=family, ok=ok, length_m=length, risk_share=risk)


@pytest.mark.parametrize("plans, choice", [
    ([plan("long", 1000, 0), plan("water", 1100, 0)], "long"),
    ([plan("long", 1000, 0.05), plan("water", 990, 0)], "water"),
    ([plan("long", 1000, 0.05), plan("water", 800, 0)], "long"),
    ([plan("long", 1000, 0.10), plan("water", 950, 0.09)], "water"),
    ([plan("long", 1000, 0.10), plan("water", 949, 0.09)], "long"),
    ([plan("long", 1000, 0.6), plan("water", 500, 0.02)], "water"),
    ([plan("long", 1000, 0.6), plan("wide", 900, 0.2)], "wide"),
    ([plan("long", 1000, 0.6), plan("water", 900, 0.3)], None),
    ([plan("long", 1000, 0, ok=False), plan("water", 800, 0.2), plan("wide", 900, 0.01)], "wide"),
    ([plan("long", 1000, 0.5), plan("water", 900, 0.3), plan("wide", 800, 0.15)], "wide"),
    ([plan("long", 1000, 0, ok=False)], None)])
def test_recommendation(plans, choice):
    assert m.recommend(plans)[0] == choice


@pytest.mark.parametrize("plans, use, choice", [
    ([plan("long", 1000, 0.6), plan("wide", 900, 0.1)], "silvopasture", "long"),
    ([plan("long", 1000, 0, ok=False), plan("wide", 900, 0.6)], "alley", "wide"),
    ([plan("long", 1000, 0, ok=False)], "orchard", None),
    ([plan("long", 1000, 0.25)], "subsoiling", "long"),
    ([plan("long", 1000, 0.26), plan("wide", 900, 0.1)], "subsoiling", "wide"),
    ([plan("long", 1000, 0.26), plan("wide", 900, 0.3)], "subsoiling", None),
    ([plan("long", 1000, float("nan"))], "subsoiling", None)])
def test_parallel_recommendation(plans, use, choice):
    picked, text = m.recommend_parallel(plans, use)
    assert picked == choice
    share = next((p["risk_share"] for p in plans if p["id"] == (choice or "long") and p["ok"]), 0)
    assert ("do not rip" in text) == bool(choice and share)
    assert ('"layout" to "water"' in text) == (not share <= m.TOO_RISKY)


def test_parallel_layout_draws_no_water_plans(tmp_path, monkeypatch):
    def draw(project, a, family, rule, style):
        assert rule == m.RUN_THROUGH
        return {**trial(family + style, 1000, .6), "family": family, "rule": rule, "style": style}

    monkeypatch.setattr(m, "draw", draw)
    results = m.draw_all(m.Project(tmp_path), {}, 2)
    assert sorted(r["family"] for r in results) == ["long", "long", "wide", "wide"]


def test_whole_run_keeps_every_alley_by_default(tmp_path):
    terrain(tmp_path)
    out = tmp_path / "out"
    assert m.main([str(site(tmp_path)), "--out", str(out), "--workers", "2"]) == 0
    s = json.loads((out / "result" / "plan.json").read_text(encoding="utf-8"))
    assert s["answers"]["layout"] == "parallel" and s["recommended"].startswith("long")
    assert "The closest two rows are" in s["recommendation"]
    assert {p["family"] for p in s["plans"]} == {"long", "wide"} == {r["family"] for r in s["attempts"]}
    for p in s["plans"]:
        lines = gpd.read_file(out / "result" / f"{p['family']}-plan.gpkg", layer="rows").geometry.tolist()
        closest = min(a.distance(b) for i, a in enumerate(lines) for b in lines[i + 1:])
        assert closest >= p["spacing_m"] - .5 - 1e-6 and p["layout"]["too_close_share"] == 0
        config = m.k.load_config(out / p["config"])
        assert m.k.value(config, "bundle.straightness_m") == 100
    assert "bundle.straightness_m" in (out / "decisions.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("fixed, expected", [({}, 0), ({"bundle.straightness_m": 50.}, 50)])
def test_water_layout_follows_the_contour_unless_the_expert_says_otherwise(tmp_path, monkeypatch, fixed, expected):
    class Stop(Exception):
        pass

    def stop(project, *_, **__):
        assert m.k.value(project.config, "bundle.straightness_m") == expected
        raise Stop

    terrain(tmp_path)
    monkeypatch.setattr(m.Project, "run", stop)
    with pytest.raises(Stop):
        m.make(site(tmp_path, layout="water", expert={"settings": fixed}), tmp_path / "out", 1)


def test_fitted_water_retry_has_distinct_files(tmp_path, monkeypatch):
    project = m.Project(tmp_path)
    (tmp_path / "config").mkdir()
    (tmp_path / "logs").mkdir()
    a = dict(spacing=24, width=4, trees=5, between=None)
    rule = dict(m.CUT_FOR_WATER, guidelines__skew_pct=.2)

    def stop(script, *args, config, log, **kwargs):
        assert script == "draw_variant" and args[args.index("--target") + 1] == f"plans/{name}"
        assert config == f"config/{name}.toml" and log == f"plan-{name}"
        assert ("--trim-end-bends" in args) == name.endswith(("-narrow", "-single"))
        (tmp_path / "logs" / f"{log}.txt").write_text("stopped")
        raise m.SiteError("stopped")

    monkeypatch.setattr(project, "run", stop)
    for name, settings in [("water-fitted-graded", rule),
                           ("water-fitted-graded-narrow", dict(rule, block__max_offset_shift_m=48)),
                           ("water-fitted-graded-single", dict(rule, block__max_offset_shift_m=24))]:
        result = m.draw(project, a, "water", settings, "fitted")
        assert result["id"] == name and result["error"] == "stopped"


@pytest.mark.parametrize("result", [
    "pass", "single", "worse", "risk", "turn", "error", "fixed", "limit", "no_recheck", "no_headland", "other_plan"])
def test_retry_a_failed_water_drawing_with_narrower_groups(tmp_path, monkeypatch, result):
    project = m.Project(tmp_path)
    project.set("bundle.no_headland_beside_foreign_row", result != "no_recheck")
    if result == "fixed":
        project.fixed.add("block.max_offset_shift_m")
    if result == "limit":
        project.set("block.max_offset_shift_m", 48)
    if result == "no_headland":
        project.set("pattern.headland_multiplier", 0)

    def draw(project, a, family, rule, style):
        name = family + (f"-{style}" if style else "")
        ok = True
        risk = .25 if family == "wide" and result == "other_plan" else .28
        if "guidelines__skew_pct" in rule:
            assert family == "water" and rule["guidelines__skew_pct"] == .2
            name += "-graded"
            ok, risk = False, .22
        if "block__max_offset_shift_m" in rule:
            assert rule["block__max_offset_shift_m"] in (24, 48) and style == "fitted"
            single = rule["block__max_offset_shift_m"] == 24
            name += "-single" if single else "-narrow"
            if result == "error":
                return dict(id=name, family=family, ok=False, error="no drawing")
            ok, risk = result != "turn", .2501 if result == "risk" else .25
            if result == "single":
                ok = single
            if result == "worse" and not single:
                risk = .2
        return dict(plan(family, 500, risk, ok), id=name, style=style, rule=rule, rows=4,
                    problems=[] if ok else ["turn"])

    monkeypatch.setattr(m, "draw", draw)
    results = m.draw_all(project, {"spacing": 24, "layout": "water"}, workers=2)
    actual = [r for r in results if r["id"].endswith(("-narrow", "-single"))]
    retry = result in ("pass", "single", "worse", "turn", "risk", "error")
    assert len(actual) == 2 * int(retry)
    if retry:
        assert ("skip_reason" in actual[0]) == (result not in ("pass", "worse"))
        assert ("skip_reason" in actual[1]) == (result not in ("pass", "single"))
    if result == "error":
        assert "no drawing" in actual[0]["skip_reason"]
    choice, _ = m.recommend(m.best(results))
    assert choice == {"pass": "water-fitted-graded-narrow", "worse": "water-fitted-graded-narrow",
                      "single": "water-fitted-graded-single", "other_plan": "wide"}.get(result)


@pytest.mark.parametrize("risk, shown", [
    (0.12, "12.0%"), (0.247, "24.7%"), (0.24999, "under 25%"), (0.25, "25.0%"), (0.0001, "under 0.1%")])
def test_risk_is_stated(risk, shown):
    choice, text = m.recommend([plan("long", 1000, 0.6), plan("water", 900, risk)])
    assert choice == "water" and "60.0%" in text and shown in text and "do not rip" in text
    assert "do not rip" not in m.recommend([plan("long", 1000, 0)])[1]


def trial(name, length, risk, *problems):
    return {**plan("long", length, risk, ok=not problems), "id": name, "rows": 3, "problems": list(problems)}


@pytest.mark.parametrize("risk, length, other_risk, winner", [
    (0.26, 995, 0.01, "long-fitted"),  # the only possible recommendation
    (0.26, 600, 0.25, "long-fitted"),  # the length band starts after the risk cut
    (0.25, 949, 0.01, "long"),
    (0.09, 950, 0.01, "long-fitted"),
    (0.09, 995, 0.09, "long"),
    (0.09, 1000, 0.01, "long-fitted"),
    (0.09, 1000, 0.09, "long")])
def test_best_uses_risk_within_the_length_band(risk, length, other_risk, winner):
    pair = [trial("long", 1000, risk), trial("long-fitted", length, other_risk)]
    for order in (pair, pair[::-1]):
        plans = m.best(order)
        assert [p["id"] for p in plans] == [winner]
        assert m.recommend(plans)[0] == winner


def test_risk_limit_is_clear_even_when_rounding_would_hide_a_breach():
    reasons = []
    longest = trial("long", 1000, 0.2504)
    fitted = trial("long-fitted", 995, 0.25)
    assert m.best([longest, fitted], reasons) == [fitted]
    assert "25.0% risky" in reasons[-1] and "over 25% risky" in reasons[-1]
    assert "over 25%" in m.recommend([longest])[1]


def test_best_keeps_geometry_first_and_drafts_stay_drafts():
    drafts = [trial("long-smooth", 1100, 0, "tight", "short"), trial("long-fitted", 999, 0, "short"),
              trial("long", 1000, 0.05, "tight"), trial("long-round", 1000, 0, "short")]
    for order in (drafts, drafts[::-1]):
        picked = m.best(order)
        assert picked == [drafts[2]] and m.recommend(picked)[0] is None
    risky = trial("long-smooth-fitted", 500, 0.26)
    assert m.best([*drafts, risky]) == [risky] and m.recommend([risky])[0] is None


def test_best_uses_existing_attempts_when_choosing_the_wide_layout(tmp_path, monkeypatch):
    def draw(project, a, family, rule, style):
        name = family + (f"-{style}" if style else "")
        drawing = trial(name, 995 if style else 1000, 0.01 if name == "long-fitted" else 0.26)
        return {**drawing, "family": family, "rule": rule}

    monkeypatch.setattr(m, "draw", draw)
    project = m.Project(tmp_path)
    project.fixed.add("guidelines.skew_pct")
    results = m.draw_all(project, {"layout": "water"}, workers=2)
    assert len(results) == 6  # only two styles per family when the geometry passes
    wide = [r for r in results if r["family"] == "wide"]
    assert len(wide) == 2 and all(r["rule"] == m.RUN_THROUGH for r in wide)


@pytest.mark.parametrize("setting, value", [
    ("guidelines.skew_pct", 0.), ("guidelines.skew_pct", .1),
    ("guidelines.skew_margin_max_pct", .1), ("metrics.p90_max_pct", .1), ("metrics.max_max_pct", .1)])
def test_automatic_grade_respects_site_settings(tmp_path, monkeypatch, setting, value):
    def draw(project, a, family, rule, style):
        assert "guidelines__skew_pct" not in rule
        return {**trial(family + style, 1000, .12), "family": family, "rule": rule, "style": style}

    project = m.Project(tmp_path)
    project.set(setting, value)
    project.fixed.add(setting)
    monkeypatch.setattr(m, "draw", draw)
    assert len(m.draw_all(project, {"layout": "water"}, 2)) == 6


@pytest.mark.parametrize("length, risk, ok, winner", [
    (950, .05, True, "water-graded"), (949, .05, True, "water"),
    (1200, .18, True, "water"), (1100, .02, False, "water"), (0, None, False, "water")])
def test_optional_grade_earns_its_place(tmp_path, monkeypatch, length, risk, ok, winner):
    def draw(project, a, family, rule, style):
        if "guidelines__skew_pct" in rule:
            assert family == "water" and not style and rule["guidelines__skew_pct"] == .2
            if not length:
                return dict(id="water-graded", family="water", ok=False, error="no line")
            return {**trial("water-graded", length, risk), "family": family, "rule": rule, "style": style,
                    "skew_pct": .2, "ok": ok, "problems": [] if ok else ["turn"]}
        return {**trial(family + style, 999 if style else 1000, .12), "family": family, "rule": rule, "style": style}

    project = m.Project(tmp_path)
    monkeypatch.setattr(m, "draw", draw)
    results = m.draw_all(project, {"layout": "water"}, 2)
    assert len(results) == 7
    plans = m.best(results)
    assert next(p["id"] for p in plans if p["family"] == "water") == winner
    attempt = m.attempts(results, plans)[-1]
    assert attempt["kept"] == (winner == "water-graded")
    assert bool(attempt["skip_reason"]) == (risk == .18)
    if winner == "water-graded":
        config = m.plan_settings(project, dict(width=3.), results[-1]["rule"], "", 20.)
        assert config["guidelines__skew_pct"] == .2


def test_empty_fit_exports_gradient_reasons_without_log_text():
    failed = dict(id="water-fitted-graded-single", family="water", ok=False,
                  skip_reason="The narrower groups produced no drawing.",
                  error="No tree row is left after the local repair. Approach checks failed: "
                        "gradient_max, gradient_p90, headland. internal-failure")
    attempt, = m.attempts([failed], [])
    assert "gradient_p90" in attempt["skip_reason"] and "gradient_max" in attempt["skip_reason"]
    assert "internal-failure" not in json.dumps(attempt)


def test_attempts_explain_the_choice_without_exporting_logs_or_nonfinite_numbers():
    results = [trial("long", 1000, 0.26), trial("long-fitted", 995, 0.01),
               trial("long-smooth", 1200, 0, "tight"),
               dict(id="water", family="water", ok=False, error="internal-failure", length_m=np.inf, risk_share=np.nan)]
    reasons = []
    plans = m.best(results, reasons)
    attempts = m.attempts(results, plans)
    assert len(attempts) == len(results) and "internal-failure" not in json.dumps(attempts, allow_nan=False)
    assert [a["id"] for a in attempts if a["kept"]] == ["long-fitted"]
    assert attempts[0]["geometry_ok"] and attempts[0]["length_m"] == 1000 and attempts[0]["risk_share"] == 0.26
    assert attempts[2]["success"] and not attempts[2]["geometry_ok"]
    assert not attempts[3]["success"] and attempts[3]["risk_share"] is None and attempts[3]["length_m"] is None
    assert any("long-fitted" in r and "25%" in r for r in reasons)


@pytest.mark.parametrize("bundle_code, metrics_code", [(2, 0), (0, 2), (2, 2)])
def test_trial_problems_name_only_the_failed_steps_and_the_row(tmp_path, bundle_code, metrics_code):
    s = dict(geometry_ok=False, bundle_code=bundle_code, metrics_code=metrics_code, curve=[],
             continuous_curve={"rows": {"faulty_line_count": 0}}, tight_side_offset_rows=[], banned_rows=[], short_rows=[])
    report = tmp_path / "report"
    report.mkdir()
    (report / "05-bundles.json").write_text(json.dumps({"rows": [
        dict(id="R1", passed=True, reasons=[]), dict(id="R2", passed=False, reasons=["banned"])]}), encoding="utf-8")
    (report / "07-measure.json").write_text(json.dumps({"rows": [
        dict(row_id="R3", passed=False, reasons=["max"])]}), encoding="utf-8")
    problems = m.problems(s, tmp_path)
    assert len(problems) == 1  # more detail must not penalise a draft in best()
    text = problems[0]
    assert ("report/05-bundles.json" in text) == ("R2" in text) == ("headland" in text) == bool(bundle_code)
    assert ("report/07-measure.json" in text) == ("R3" in text) == bool(metrics_code)
    s["short_rows"] = ["R4"]
    assert len(m.problems(s, tmp_path)) == 1
    assert ("report/05-bundles.json" in m.problems(s)[0]) == bool(bundle_code)


def test_trial_problems_report_a_clipped_approach():
    s = dict(geometry_ok=False, curve=[], continuous_curve={"rows": {"faulty_line_count": 0}},
             tight_side_offset_rows=[], banned_rows=[], short_rows=[],
             local={"new_ends": [dict(original_id="C", row_id="C.2", turn_area_ok=False)]})
    assert m.problems(s) == ["Row C.2 has no complete headland at a new end"]


def test_landform_warnings_use_the_configured_ground_slope_and_segment_ids():
    report = {"config": {"landform.warning_slope_pct": {"value": 13.5}},
              "warning_slope_workable_m2": 0, "catchments": {"possible_inflow_segments": []}}
    assert m.landform_warnings(report) == []
    report["warning_slope_workable_m2"] = 1234
    report["catchments"]["possible_inflow_segments"] = ["V2", "V10"]
    slope, rim = m.landform_warnings(report)
    assert "1,234 m²" in slope and "13.5%" in slope
    assert "V2, V10" in rim


def test_whole_run(tmp_path):
    land = terrain(tmp_path)
    out = tmp_path / "out"
    code = m.main([str(site(tmp_path, layout="water")), "--out", str(out), "--workers", "2"])
    assert code == 0
    s = json.loads((out / "result" / "plan.json").read_text(encoding="utf-8"))
    prepared = json.loads((out / "base/report/01-prepare.json").read_text(encoding="utf-8"))
    assert any("edge of the working grid" in w for w in prepared["warning"])
    assert set(prepared["warning"]) <= set(s["warnings"])
    landform = json.loads((out / "base/report/02-landform.json").read_text(encoding="utf-8"))
    assert set(m.landform_warnings(landform)) <= set(s["warnings"])
    assert {a["id"] for a in s["attempts"] if a["kept"]} == {p["id"] for p in s["plans"]}
    gap, = (p for p in s["plans"] if p["family"] == "gap")
    assert gap["ok"] and gap["risk_share"] <= m.TOO_RISKY
    lines = gpd.read_file(out / "result" / "gap-plan.gpkg", layer="rows").geometry.tolist()
    assert len(lines) == gap["rows"] >= 2
    closest = min(a.distance(b) for i, a in enumerate(lines) for b in lines[i + 1:])
    assert closest >= 23.5
    assert closest == pytest.approx(gap["layout"]["closest_m"])
    chosen = next(p for p in s["plans"] if p["id"] == s["recommended"])
    assert chosen["ok"] and chosen["min_radius_m"] >= 4
    # Every published row lies on the land, in both the phone file and the GIS file.
    rows = gpd.read_file(out / "result" / f"{chosen['family']}-plan.gpkg", layer="rows")
    assert len(rows) == chosen["rows"] and rows.within(land.buffer(0.01)).all()
    assert "rips" not in gpd.list_layers(out / "result" / f"{chosen['family']}-plan.gpkg").name.tolist()
    ns = {"k": "http://www.opengis.net/kml/2.2"}
    kml = ET.parse(out / "result" / f"{chosen['family']}-rows.kml")
    marks = {q.find("k:name", ns).text: shapely.LineString(
        [tuple(map(float, c.split(","))) for c in q.find(".//k:coordinates", ns).text.split()])
        for q in kml.iterfind(".//k:Placemark", ns)}
    lines = [g for name, g in marks.items() if name.startswith("Row ")]
    red = [g for name, g in marks.items() if name.startswith("DO NOT RIP ")]
    assert bool(red) == (chosen["risk_share"] > 0)
    back = gpd.GeoSeries(lines, crs=4326).to_crs(CRS)
    assert back.length.sum() == pytest.approx(chosen["length_m"], rel=0.001)
    trees = (out / "result" / f"{chosen['family']}-trees.csv").read_text(encoding="utf-8").splitlines()
    assert len(trees) - 1 == chosen["trees"]
    assert (out / "result" / f"{chosen['family']}-stakes.csv").exists()
    page = (out / "result" / "map.html").read_text(encoding="utf-8")
    assert "Test &lt;valley&gt;" in page and "<valley>" not in page
    assert s["planner"] == dict(m.planner_version(), defaults_sha256=hashlib.sha256(m.DEFAULTS.read_bytes()).hexdigest())
    assert all(f"<code>{s['planner'][key][:12]}</code>" in page for key in ("scripts_sha256", "defaults_sha256"))
    assert "Target spacing" in page and "Closest rows" in page
    assert "Too close / too far apart" in page and "Do not rip (overlaps counted once)" in page
    assert "Guide surface" in page and page.count('class="keyline"') >= len(s["plans"])
    assert all("guidelines.gpkg" in p["file_sha256"] for p in s["plans"])
    assert not any("unusually steep" in w for w in s["warnings"])    # 4.5% above the break
    assert "safe overflow path for a larger storm" in page
    valleys = gpd.read_file(out / "base/landform.gpkg", layer="valley_main_lines").geometry.union_all()
    for p in s["plans"]:
        # The map shows the collect points of the measured file, thinned by the documented rule.
        file = out / "plans" / p["id"] / "metrics.gpkg"
        assert p["file_sha256"]["metrics.gpkg"] == hashlib.sha256(file.read_bytes()).hexdigest()
        points = gpd.read_file(file, layer="collect_points")
        kept = []
        for q in sorted(points.itertuples(), key=lambda q: (m.k.natural_key(q.row_id), q.s_m)):
            if q.geometry.distance(valleys) > 15 and all(q.geometry.distance(g) > 15 for g in kept):
                kept.append(q.geometry)
        group = page.split(f'id="plan-{p["family"]}"', 1)[1].split("</g>", 1)[0]
        assert group.count('class="collect"') == len(kept) == p["collect_points"]
    assert ("show-collect" in page) == any(p["collect_points"] for p in s["plans"])
    assert "Low points to check" in page and "A zero count does not rule out ponding." in page
    assert any(p.get("low_points") for p in s["plans"])
    for p in s["plans"]:
        measured = (out / "plans" / p["id"] / "summary.json").read_bytes()
        assert hashlib.sha256(measured).hexdigest() == p["file_sha256"]["summary.json"]
        name = p["family"] if p["ok"] else f"draft-{p['family']}"
        file = out / "result" / f"{name}-plan.gpkg"
        if not p["ok"]:
            assert "low_points" not in p
        assert ("row_lows" in gpd.list_layers(file).name.tolist()) == bool(p.get("low_points"))
        if p.get("low_points"):
            lows = gpd.read_file(file, layer="row_lows")
            assert p["ok"] and len(lows) == p["low_points"] and "show-lows" in page
            # A short warning under a low point must still be visible.
            group = page.split(f'id="plan-{p["family"]}"', 1)[1].split("</g>", 1)[0]
            assert group.rindex('class="low"') < group.index('class="flag"')
            shapes = gpd.read_file(file, layer="rows").set_index("id").geometry
            assert all(shapes.loc[q.row_id].interpolate(q.chainage_m).distance(q.geometry) < .001
                       for q in lows.itertuples())
    assert "Within target / unmeasured" in page and "shares of the workable area" in page
    assert not re.search(r'(?:src|href)="https?:', page)
    assert (out / "decisions.md").read_text(encoding="utf-8").count("\n- ") >= 3
    for p in s["plans"]:    # the shares come from the measured pieces, also where rows were cut
        assert p["measured_m"] > 0.6 * p["length_m"] and 0 <= p["risk_share"] <= 1
        layout = p["layout"]
        assert sum(v for k, v in layout.items() if k.endswith("_share")) == pytest.approx(1)
        assert layout["from_guides_m"] <= p["length_m"] + 0.001
    # A second run never overwrites the first.
    assert m.main([str(tmp_path / "site.json"), "--out", str(out)]) == 1


def test_no_process_starts_while_a_thread_reads_maps(tmp_path, monkeypatch):
    """Both sides hold the same lock: on macOS a fork during a GDAL call can hang the child."""
    project = m.Project(tmp_path)
    held = []

    class Process(subprocess.Popen):
        def __init__(self, command, **more):
            held.append(project.gdal.locked())
            super().__init__([sys.executable, "-c", "print('ready')"], **more)

    monkeypatch.setattr(m.subprocess, "Popen", Process)
    assert m.Project.run(project, "draw_variant") == 0
    assert (tmp_path / "logs" / "draw_variant.txt").read_text(encoding="utf-8") == "ready\n"

    class Stop(Exception):
        pass

    def layer(*_):
        held.append(project.gdal.locked())
        raise Stop

    (tmp_path / "plans" / "long").mkdir(parents=True)
    (tmp_path / "plans" / "long" / "summary.json").write_text("{}", encoding="utf-8")
    project.write, project.run, project.layer, project.fixed = lambda *a, **k: "", lambda *a, **k: 0, layer, set()
    with pytest.raises(Stop):
        m.draw(project, dict(spacing=20, width=3, trees=5, between=None), "long", {}, "")
    assert held == [True, True] and not project.gdal.locked()


def test_straight_rows_have_no_smallest_radius():
    assert m.min_radius([{"min_radius_m": None}, {"min_radius_m": None}]) == np.inf
    assert m.min_radius([{"min_radius_m": None}, {"min_radius_m": 8.5}]) == 8.5


def test_whole_run_with_straight_rows(tmp_path):
    """Every row of every plan is straight, and the result stays valid JSON."""
    terrain(tmp_path)
    out = tmp_path / "out"
    file = site(tmp_path, wind_from=0, expert={"settings": {"bundle.straightness_m": 100000}})
    assert m.main([str(file), "--out", str(out), "--workers", "2"]) in (0, 2)

    def refuse(name):
        raise AssertionError(f"{name} is not valid JSON")

    s = json.loads((out / "result" / "plan.json").read_text(encoding="utf-8"), parse_constant=refuse)
    assert "across wind from 0°" in (out / "result" / "map.html").read_text(encoding="utf-8")
    assert s["plans"]
    for p in s["plans"]:
        if p["ok"]:
            assert 0 <= p["across_wind_share"] <= 1
        else:
            assert "across_wind_share" not in p
        rows = gpd.read_file(out / "plans" / p["id"] / "pattern.gpkg", layer="rows").geometry
        ends = [shapely.Point(g.coords[0]).distance(shapely.Point(g.coords[-1])) for g in rows]
        assert np.allclose(rows.length, ends, atol=0.01)
    assert "straightened" in (out / "decisions.md").read_text(encoding="utf-8")


def test_scale_bar():
    assert [plan_report.nice(x) for x in (9, 23, 61, 100)] == [5, 20, 50, 100]


def test_closed_line_keeps_the_inside_clear_and_bad_files_stop(tmp_path):
    land = shapely.box(E0, N0, E0 + 200, N0 + 200)
    out = tmp_path / "data"
    out.mkdir()

    def file(name, geometries, crs=CRS):
        gpd.GeoDataFrame(geometry=geometries, crs=crs).to_file(tmp_path / name, driver="GPKG")
        return [{"name": name[:-5], "file": name, "margin_m": 4}]

    pond = file("pond.gpkg", [shapely.LineString(shapely.Point(E0 + 100, N0 + 100).buffer(20).exterior.coords)])
    layers, told, unused = m.avoid_layers(pond, tmp_path, out, CRS, land)
    area = gpd.read_file(tmp_path / layers[0].split("|")[0], layer="avoid_1").geometry.iloc[0]
    assert area.contains(shapely.Point(E0 + 100, N0 + 100)) and "inside" in told[0] and not unused
    eight = shapely.LineString([(E0 + 50, N0 + 50), (E0 + 90, N0 + 90), (E0 + 90, N0 + 50), (E0 + 50, N0 + 90), (E0 + 50, N0 + 50)])
    layers, *_ = m.avoid_layers(file("eight.gpkg", [eight]), tmp_path, out, CRS, land)
    area = gpd.read_file(tmp_path / layers[0].split("|")[0], layer="avoid_1").geometry.iloc[0]
    assert area.buffer(0.01).contains(eight.buffer(3.9))
    with pytest.raises(m.SiteError, match="nothing drawn"):
        m.avoid_layers(file("empty.gpkg", []), tmp_path, out, CRS, land)
    with pytest.raises(m.SiteError, match="10 km"):
        m.avoid_layers(file("far.gpkg", [shapely.Point(E0 + 90000, N0)]), tmp_path, out, CRS, land)
    _, told, unused = m.avoid_layers(file("near.gpkg", [shapely.Point(E0 + 400, N0)]), tmp_path, out, CRS, land)
    assert not told and "does not touch" in unused[0]


@pytest.mark.parametrize("expert, text", [
    ({"valley_treshold_m2": 1000}, "may only have"), ({"settings": {"pattern.row_spacing_m": 12}}, "row_spacing_m"),
    ({"settings": {"project.dem": "x"}}, "cannot"), ({"keypoints": "V1-A1"}, "wrong form"),
    ({"keypoints": [1]}, "list of ids"), ({"settings": {"metrics.p90_max_pct": None}}, "needs a value")])
def test_expert_fields_are_checked(expert, text):
    with pytest.raises(m.SiteError, match=text):
        m.expert_choices(expert)


def rewrite(folder, change, **profile):
    with rasterio.open(folder / "dem.tif") as src:
        z, p = src.read(1), src.profile
    z = change(z)
    p.update(profile, height=z.shape[0], width=z.shape[1])
    if p["nodata"] is None:
        p.pop("nodata")
    with rasterio.open(folder / "dem.tif", "w", **p) as dst:
        dst.write(z, 1)


def imported(tmp_path):
    out = tmp_path / "data"
    out.mkdir()
    m.own_terrain(tmp_path / "dem.tif", m.fetch_terrain.read_boundary(tmp_path / "land.geojson"), out)
    return rasterio.open(out / "dem.tif")


@pytest.mark.parametrize("gap", [0, -9999, -999, 8888, float("nan")])
def test_an_undeclared_gap_becomes_missing_data(tmp_path, gap):
    terrain(tmp_path)

    def hole(z):
        z[100:140, 100:140] = gap
        return z
    rewrite(tmp_path, hole, nodata=None)
    with pytest.raises(m.SiteError, match="no heights for 4.0%"):
        imported(tmp_path)


def test_a_gap_beside_the_land_is_masked(tmp_path):
    terrain(tmp_path)

    def hole(z):
        z[:20] = 0
        return z
    rewrite(tmp_path, hole, nodata=None)
    with imported(tmp_path) as dem:
        z = dem.read(1, masked=True)
        assert z.mask[:20].all() and not z.mask[20:].any()


def test_south_up_and_web_mercator_come_out_true_to_scale(tmp_path):
    terrain(tmp_path)
    with rasterio.open(tmp_path / "dem.tif") as src:
        plain, t = src.read(1), src.transform
    rewrite(tmp_path, lambda z: z[::-1], transform=rasterio.Affine(1, 0, t.c, 0, 1, t.f - plain.shape[0]))
    with imported(tmp_path) as dem:
        assert dem.res == (1.0, 1.0) and dem.transform.e < 0
        x, y = E0 + 100.5, N0 + 150.5
        assert next(dem.sample([(x, y)]))[0] == pytest.approx(plain[int(t.f - y), int(x - t.c)], abs=0.05)
    bounds = rasterio.warp.transform_bounds(CRS, "EPSG:3857", E0 - 30, N0 - 30, E0 + 230, N0 + 230)
    z = np.full((400, 400), 200, "float32")
    with rasterio.open(tmp_path / "dem.tif", "w", driver="GTiff", width=400, height=400, count=1, dtype="float32",
                       crs="EPSG:3857", transform=rasterio.transform.from_bounds(*bounds, 400, 400)) as dst:
        dst.write(z, 1)
    (tmp_path / "b").mkdir()
    out = tmp_path / "b"
    m.own_terrain(tmp_path / "dem.tif", m.fetch_terrain.read_boundary(tmp_path / "land.geojson"), out)
    land = gpd.read_file(out / "boundary.gpkg")
    assert land.crs.to_epsg() == 32633 and land.area.sum() == pytest.approx(40000, rel=0.002)


def test_state_plane_feet_without_a_unit_are_refused(tmp_path):
    terrain(tmp_path)
    rewrite(tmp_path, lambda z: z, crs="EPSG:2263")
    with pytest.raises(m.SiteError, match="metres"):
        m.own_terrain(tmp_path / "dem.tif", m.fetch_terrain.read_boundary(tmp_path / "land.geojson"), tmp_path)


def test_measure_covers_the_ends_and_knows_the_direction(tmp_path):
    p = m.Project(tmp_path)
    p.config["project"]["crs"] = CRS
    (tmp_path / "raster").mkdir()
    y, x = np.mgrid[0:100, 0:200].astype(float)
    for name, z in (("work-dem", 100 + 0.005 * x + np.where(x > 180, 0.05 * (x - 180), 0)), ("valley-distance", x)):
        with rasterio.open(tmp_path / "raster" / f"{name}.tif", "w", driver="GTiff", width=200, height=100, count=1,
                           dtype="float32", crs=CRS, transform=from_origin(E0, N0 + 100, 1, 1)) as dst:
            dst.write(z.astype("float32"), 1)
    line = shapely.LineString([(E0 + 5, N0 + 50), (E0 + 195, N0 + 50)])
    pieces = m.measure(p, [line])
    assert pieces.length.sum() == pytest.approx(line.length)
    assert pieces.to_valley.all()                                  # it falls 0.5% towards the valley at x = 0
    assert pieces.steep.iloc[-1] and not pieces.steep.iloc[:60].any()    # the steep end is seen


def test_whole_metres_and_pictures_are_refused_and_scale_is_applied(tmp_path):
    terrain(tmp_path)
    with rasterio.open(tmp_path / "dem.tif") as src:
        z = src.read(1)
    profile = dict(driver="GTiff", width=260, height=260, count=1, crs=CRS, transform=from_origin(E0 - 30, N0 + 230, 1, 1))

    def save(values, dtype, scale=1.0):
        with rasterio.open(tmp_path / "dem.tif", "w", dtype=dtype, **profile) as dst:
            dst.write(values.astype(dtype), 1)
            dst.scales = (scale,)
    outline = m.fetch_terrain.read_boundary(tmp_path / "land.geojson")
    for values, dtype, text in ((np.round(z), "int16", "rounded"), (np.round(z), "float32", "rounded"), (z - 100, "uint8", "picture")):
        save(values, dtype)
        with pytest.raises(m.SiteError, match=text):
            m.own_terrain(tmp_path / "dem.tif", outline, tmp_path)
    save(np.round(z * 100), "int32", scale=0.01)
    with imported(tmp_path) as dem:
        assert np.abs(dem.read(1) - z).max() < 0.01


@pytest.mark.parametrize("shift", [0.0, 0.3, 0.5, 0.9])
def test_a_covered_land_is_never_called_a_gap(tmp_path, shift):
    terrain(tmp_path)
    land = shapely.box(E0 + shift, N0 + shift, E0 + 60 + 2 * shift, N0 + 60 + 2 * shift)
    gpd.GeoDataFrame(geometry=[land], crs=CRS).to_crs(4326).to_file(tmp_path / "land.geojson", driver="GeoJSON")
    imported(tmp_path).close()


@pytest.mark.parametrize("change", [{"terrain": 5}, {"boundary": 5}])
def test_file_names_must_be_text(change):
    with pytest.raises(m.SiteError, match="file name"):
        m.answers({"boundary": "a.kml", **change})


def test_the_closest_rows_are_stated_as_measured():
    drawing = dict(plan("long", 1000, 0), spacing_m=25., layout={"closest_m": 17.12})
    assert "closest two rows are 17.1 m apart, at a target of 25 m" in m.recommend_parallel([drawing], "orchard")[1]
