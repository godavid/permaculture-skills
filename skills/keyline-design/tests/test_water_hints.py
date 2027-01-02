"""Hints for the field: a break on steep ground, collect points on the map, the overflow sentence."""
import re

import geopandas as gpd
import numpy as np
import pytest
from shapely import LineString, Point, box

import common as k
import make_plan as m
from conftest import run_it, write_flow, write_ridge_lines, write_valley_lines

report = m.plan_report


def candidates(**gradients):
    return gpd.GeoDataFrame([dict(id=name.replace("_", "-"), gradient_above_pct=above, gradient_below_pct=below)
                             for name, (above, below) in gradients.items()])


def test_a_break_on_steep_ground_gives_one_hint_and_changes_no_choice(tmp_path):
    project = m.Project(tmp_path)
    project.set("landform.warning_slope_pct", 15.0)
    project.decide("keypoints", ["V1-A2", "V1-A1"])
    project.reasons.append("kept")
    m.steep_break_evidence(project, candidates(V1_A1=(21.25, 4.5), V1_A2=(15.0, 3.0), V1_A3=(30.0, 2.0)))
    warning, = project.warnings
    assert warning.startswith("V1-A1:") and "21.2%" in warning and "4.5%" in warning and "15%" in warning
    assert "unusually steep ground" in warning and "in the field before you use it" in warning
    assert "not a sign that the point is wrong" in warning
    assert "V1-A2" not in warning and "V1-A3" not in warning    # at the limit, and steep but not chosen
    assert project.config["decisions"]["keypoints"]["value"] == ["V1-A2", "V1-A1"]
    assert project.reasons == ["kept"]


def test_a_break_below_the_limit_gives_no_hint(tmp_path):
    project = m.Project(tmp_path)
    project.decide("keypoints", ["V1-A1"])
    limit = project.config["landform"]["warning_slope_pct"]["value"]
    m.steep_break_evidence(project, candidates(V1_A1=(limit - 0.1, 2.0)))
    m.steep_break_evidence(project, candidates(V1_A1=(np.nan, np.nan)))    # a window that did not fit
    m.steep_break_evidence(project, gpd.GeoDataFrame({"id": []}, geometry=[]))    # no candidate layer
    assert project.warnings == []


@pytest.mark.parametrize("above, shown", [(17.62, "17.62"), (17.604, "17.604"), (17.66, "17.7")])
def test_a_gradient_that_rounds_to_the_limit_shows_enough_decimals(tmp_path, above, shown):
    project = m.Project(tmp_path)
    project.decide("keypoints", ["V1-A1"])
    m.steep_break_evidence(project, candidates(V1_A1=(above, 4.0)))
    warning, = project.warnings
    assert f"falls {shown}% above it, more than the 17.6% warning slope" in warning


@pytest.mark.parametrize("chosen", ["V1-A1", "V1-B"])
def test_the_real_step_on_a_steep_valley_gives_one_hint_at_a_chosen_point(project, chosen):
    site = project("a", cell=2.0, S=0.14)    # the valley floor of surface `a` on a steeper base slope
    write_valley_lines(site, [LineString([(0, 480), (0, 20)])])
    write_ridge_lines(site, [LineString([(x, 500), (x, 0)]) for x in (-120, 120)])
    write_flow(site, lambda x, y: np.maximum(450.0 - y, 0.0) * (240.0 - np.abs(x)))
    assert run_it(site, "find_keypoints", "--quiet") == 3
    points = k.read_gpkg(site.path_of.keypoint, "keypoint_candidates")
    plan_run = m.Project(site.root_dir)
    plan_run.decide("keypoints", [chosen])
    point = points.set_index("id").loc[chosen]
    limit = plan_run.config["landform"]["warning_slope_pct"]["value"]
    assert point.gradient_above_pct > limit > point.gradient_below_pct
    m.steep_break_evidence(plan_run, points)
    warning, = plan_run.warnings
    assert warning.startswith(chosen + ":")


def independent(points, valleys):
    """The documented rule, written again without the function under test."""
    near = [any(p.distance(v) <= report.COLLECT_GAP_M for v in valleys) for p in points.geometry]
    rest = sorted((k.natural_key(r.row_id), r.s_m, r.Index) for r, n in zip(points.itertuples(), near) if not n)
    kept = []
    for _, _, i in rest:
        if all(points.geometry[i].distance(points.geometry[j]) > report.COLLECT_GAP_M for j in kept):
            kept.append(i)
    return kept


def test_thinning_keeps_the_first_point_in_row_order_and_none_at_a_valley():
    valleys = gpd.GeoDataFrame({"id": ["V1"]}, geometry=[LineString([(0, 0), (0, 200)])])
    points = gpd.GeoDataFrame({"row_id": ["K1-k10", "K1-k2", "K1-k2", "K1-k2", "K1-k2"], "s_m": [5., 40., 30., 80., 10.]},
                              geometry=[Point(32, 50), Point(40, 50), Point(30, 50), Point(80, 50), Point(15, 50)])
    kept = report.thin_collect_points(points, valleys)
    # K1-k2 comes before K1-k10. The point 15 m from the valley is out, and so is the one 10 m from a kept point.
    assert list(kept.index) == [2, 3]
    # Without a valley the first point stays, and the next one, exactly 15 m away, counts as within 15 m.
    assert list(report.thin_collect_points(points, valleys.iloc[:0]).index) == [4, 1, 3]
    assert len(report.thin_collect_points(points.iloc[:0], valleys)) == 0


def test_thinning_equals_an_independent_reading_of_the_rule():
    rng = np.random.default_rng(7)
    valleys = gpd.GeoDataFrame({"id": ["V1", "V2"]}, geometry=[LineString([(100, 0), (120, 300)]),
                                                               LineString([(250, 0), (200, 150)])])
    xy = rng.uniform(0, 300, (400, 2))
    points = gpd.GeoDataFrame({"row_id": [f"K{i % 3}-k{i % 11}" for i in range(400)], "s_m": rng.uniform(0, 300, 400)},
                              geometry=[Point(p) for p in xy])
    kept = report.thin_collect_points(points, valleys)
    assert list(kept.index) == independent(points, valleys.geometry) and 10 < len(kept) < 400
    assert all(a.distance(b) > report.COLLECT_GAP_M for i, a in enumerate(kept.geometry) for b in kept.geometry.iloc[i + 1:])


def test_thinning_compares_a_point_with_its_neighbours_only(monkeypatch):
    rng = np.random.default_rng(3)
    count = 3000
    points = gpd.GeoDataFrame({"row_id": ["K1-k1"] * count, "s_m": np.arange(count, dtype=float)},
                              geometry=[Point(p) for p in rng.uniform(-2000, 2000, (count, 2))])
    calls, distance = [], Point.distance
    monkeypatch.setattr(Point, "distance", lambda a, b: calls.append(1) or distance(a, b))
    kept = report.thin_collect_points(points, gpd.GeoDataFrame({"id": []}, geometry=[]))
    assert len(kept) > 2000 and len(calls) < 5 * count    # every pair would be millions


def plan(family, **more):
    return dict(id=family, family=family, title=family.title(), about=f"About {family}.", ok=False,
                min_radius_m=8., passes_m=None, **more)


def test_the_map_draws_each_plans_points_in_its_own_group(tmp_path, monkeypatch):
    project = m.Project(tmp_path)
    project.decide("guideline_directions", {})
    collect = {"long": gpd.GeoDataFrame({"row_id": ["R<1", "R<1", "R2"], "s_m": [20., 28., 50.]},
                                        geometry=[Point(20, 40), Point(28, 40), Point(61, 70)]),
               "water": gpd.GeoDataFrame({"row_id": ["R9"], "s_m": [12.5]}, geometry=[Point(80, 90)])}
    fixed = {"boundary": gpd.GeoDataFrame(geometry=[box(0, 0, 100, 100)]),
             "valley_main_lines": gpd.GeoDataFrame({"id": ["V1"]}, geometry=[LineString([(50, 0), (50, 100)])])}
    empty = gpd.GeoDataFrame({"id": []}, geometry=[])    # what Project.layer gives for a missing file or layer

    def layer(file, name):
        if name == "collect_points":
            return collect.get(str(file).split("/")[-2], empty)
        return fixed.get(name, empty)

    project.layer = layer
    monkeypatch.setattr(report, "hillshade", lambda file, bounds: ("", bounds))
    monkeypatch.setattr(report, "exports", lambda *a: [])
    monkeypatch.setattr(report, "page", lambda summary, svg, w, h, charts, lists: svg)
    plans = [plan("long"), plan("water"), plan("wide")]
    report.write(project, dict(sketch=True, plans=plans), tmp_path / "drawings")
    svg = (tmp_path / "result/map.html").read_text(encoding="utf-8")
    groups = {name: body for name, body in re.findall(r'<g class="plan" id="plan-(\w+)">(.*?)</g>', svg)}
    assert [p["collect_points"] for p in plans] == [1, 1, 0]
    assert {name: body.count('class="collect"') for name, body in groups.items()} == {"long": 1, "water": 1, "wide": 0}
    assert svg.count('class="collect"') == 2
    # R<1 at 28 m is within 15 m of the first point. R2 is within 15 m of the valley line.
    assert "R&lt;1 · 20.0 m along row" in groups["long"] and "R9 · 12.5 m along row" in groups["water"]
    assert "Water may slow and gather here" in groups["long"] and 'class="low"' not in svg


def page(plans, lists=None):
    summary = dict(name="Site", sketch=False, recommended=None, recommendation="", warnings=[], avoided=[], reasons=[],
                   area_ha=4., slope_limit_pct=2., limits_changed=False, answers=dict(use="silvopasture"),
                   terrain=dict(name="made up", native_cell_m=1., licence="none"),
                   planner=dict(scripts_sha256="a" * 64, defaults_sha256="b" * 64),
                   low_check=dict(window_m=30., min_pct=.3),
                   collect_check=dict(window_m=30., deadband_pct=.02, gap_m=report.COLLECT_GAP_M), plans=plans)
    return report.page(summary, "", 100., 100., "", lists or {})


def test_the_page_has_its_own_toggle_and_wording_for_collect_points(monkeypatch):
    monkeypatch.setattr(report, "compare", lambda *a: "")
    html = page([plan("long", collect_points=3), plan("water", collect_points=0)])
    assert 'id="show-collect"' in html and 'id="show-lows"' not in html
    assert "'#show-collect', '.collect', 'hide-collect'" in html and ".hide-collect .collect{display:none}" in html
    long, water = (html.split(f'id="about-{name}"', 1)[1].split("</section>", 1)[0] for name in ("long", "water"))
    assert "water may slow and gather here" in long and "30 m along the row" in long and "0.02%" in long
    assert "within 15 m of a valley floor" in long
    assert "purple" not in long and "A dot does not show that water will stand." in long
    assert "slow and gather" not in water
    assert 'id="show-collect"' not in page([plan("long", collect_points=0)])


def test_the_dots_are_told_from_the_purple_rings_only_where_the_plan_has_rings(monkeypatch):
    monkeypatch.setattr(report, "compare", lambda *a: "")
    html = page([plan("long", collect_points=3), plan("water", collect_points=2)], {"water": "<p>LIST</p>"})
    long, water = (html.split(f'id="about-{name}"', 1)[1].split("</section>", 1)[0] for name in ("long", "water"))
    assert "purple low points are a different measure" in water and "LIST" in water
    assert "purple" not in long
    assert all("Walk these places after rain.</p>" in text for text in (long, water))


def test_the_care_notes_name_the_overflow():
    html = page([])
    notes = html.split("Before you mark anything out", 1)[1].split("</ul>", 1)[0]
    assert "A ditch or a raised bank holds water back." in notes
    assert "level or measured sill" in notes and "safe overflow path for a larger storm" in notes
    assert "its own check" in notes and "ripping results of this plan say nothing about it" in notes
