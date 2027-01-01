"""Decisions for field use must survive, even when an automatic contour cannot be staked."""
import json

import geopandas as gpd
import pytest
from shapely import LineString, Point, box

import make_plan as m


def guides(tmp_path, shapes):
    project = m.Project(tmp_path)
    items = [dict(id=f"KV{i}", type_name="keyline", variant="valley_shape", source_id=f"V{i}-A1",
                  proposed_direction="both", geometry=g) for i, g in enumerate(shapes, 1)]
    project.layer = lambda file, name: gpd.GeoDataFrame(items)
    return project


GOOD = LineString([(0, 0), (5, 5)])
LOOP = LineString([(6, 6), (7, 7), (8, 6), (6, 6)])
CROSS = LineString([(10, 10), (20, 20), (20, 10), (10, 20)])


def test_skip_unsuitable_automatic_guides_and_explain(tmp_path):
    project = guides(tmp_path, [GOOD, LOOP, CROSS])
    m.choose_directions(project, {})
    assert project.config["decisions"]["guideline_directions"]["value"] == {"KV1": "both"}
    assert any("Closed loop at KV2." in w for w in project.warnings)
    for skipped in ("KV2", "KV3"):
        assert any(skipped in reason for reason in project.reasons)


def test_no_alternative_keeps_the_concept_and_warns(tmp_path):
    project = guides(tmp_path, [LOOP])
    m.choose_directions(project, {})
    assert project.config["decisions"]["guideline_directions"]["value"] == {"KV1": "both"}
    assert any("KV1" in warning and "orientation only" in warning for warning in project.warnings)


def test_missing_start_lines_are_explained(tmp_path):
    project = m.Project(tmp_path)
    project.set("project.crs", "EPSG:32633")
    with pytest.raises(m.SiteError, match="No starting line"):
        m.choose_directions(project, {})


def test_an_unrelated_ridge_cannot_stand_in_for_a_closed_keyline(tmp_path):
    project = guides(tmp_path, [LOOP, GOOD])
    lines = project.layer("", "")
    lines.loc[1, ["id", "source_id", "type_name", "variant"]] = ["BR1", "G1", "below_ridge", "-"]
    project.layer = lambda file, name: lines
    m.choose_directions(project, {})
    assert project.config["decisions"]["guideline_directions"]["value"] == {"KV1": "both"}
    assert any("selected guides" in w and "orientation only" in w for w in project.warnings)
    m.choose_directions(project, {"guideline_directions": {"BR1": "down"}})
    assert project.config["decisions"]["guideline_directions"]["value"] == {"BR1": "down"}


@pytest.mark.parametrize("sketch", [True, False])
def test_unselected_keypoints_only_appear_in_a_sketch(tmp_path, monkeypatch, sketch):
    project = guides(tmp_path, [GOOD])
    project.decide("guideline_directions", {"KV1": "both"})
    layers = {"boundary": gpd.GeoDataFrame(geometry=[box(0, 0, 100, 100)]),
              "start_lines": project.layer("", ""),
              "keypoint_candidates": gpd.GeoDataFrame({"id": ["V1-A1"], "z_m": [123.],
                                                       "type_name": ["A"], "at_mouth": [0]},
                                                      geometry=[Point(30, 30)])}
    project.layer = lambda file, name: layers.get(name, gpd.GeoDataFrame(geometry=[]))
    monkeypatch.setattr(m.plan_report, "hillshade", lambda file, bounds: ("", bounds))
    monkeypatch.setattr(m.plan_report, "page", lambda summary, svg, w, h, charts, lists: svg)
    m.plan_report.write(project, dict(sketch=sketch, plans=[]), tmp_path)
    svg = (tmp_path / "result/map.html").read_text(encoding="utf-8")
    assert ("V1-A1" in svg) is sketch


def test_low_marks_identify_the_row_and_station_in_text_and_on_the_map():
    lows = gpd.GeoDataFrame({"row_id": ["A<&"], "chainage_m": [45.125], "left_rise_m": [.18],
                             "right_rise_m": [.045]}, geometry=[Point(108, 202)])
    marks, rows = m.plan_report.low_marks(lows, 100., 210., 1.)
    assert 'cx="8.00" cy="8.00"' in marks
    assert "A&lt;&amp;" in marks and "A&lt;&amp;" in rows
    assert "45.1" in marks and "45.1" in rows
    assert "<td>0.180</td><td>0.045</td>" in rows
    assert m.plan_report.low_marks(lows.iloc[:0], 100., 210., 1.) == ("", "")


@pytest.mark.parametrize("expert, expected", [
    ({"keypoints": ["V2-A1"]}, "both"), ({"guideline_directions": {"KV2": "down"}}, "down")])
def test_never_drop_an_explicit_choice(tmp_path, expert, expected):
    project = guides(tmp_path, [GOOD, LOOP])
    m.choose_directions(project, expert)
    assert project.config["decisions"]["guideline_directions"]["value"]["KV2"] == expected


def test_a_written_csv_is_not_proof_of_a_successful_check(tmp_path):
    project = m.Project(tmp_path)
    folder = tmp_path / "plans" / "water"
    folder.mkdir(parents=True)
    (tmp_path / "config").mkdir()
    (folder / "stakeout-stake_points.csv").write_text("line_id,seq_no,x,y,z_plan_m\n", encoding="utf-8")
    (folder / "stakeout.gpkg").touch()

    def run(name, allowed=(0,), **kwargs):
        code = 2 if name == "stake_out" else 0
        if code not in allowed:
            raise m.SiteError("the largest stake spacing was exceeded")
        return code

    project.run = run
    plan = dict(id="water", ok=True, spacing_m=20, style="", rule=m.CUT_FOR_WATER)
    m.stakes(project, {"width": 5}, plan)
    assert "spacing" in plan["stakes_error"]
    assert plan["ok"] and not plan.get("stakes_ok")


@pytest.mark.parametrize("change", ["layer", "table", "points", "report", "crs", "replaced", None])
def test_issue_the_checked_stakes_only(tmp_path, change, monkeypatch):
    project = m.Project(tmp_path)
    project.set("project.crs", "EPSG:32633")
    folder = tmp_path / "plans" / "water"
    (folder / "report").mkdir(parents=True)
    (tmp_path / "config").mkdir()
    points = folder / "stakeout.gpkg"
    csv = folder / "stakeout-stake_points.csv"
    data = gpd.GeoDataFrame({"line_id": ["KV1"]}, geometry=[Point(1, 2)], crs="EPSG:32633")
    data.to_file(points, layer="stake_points", driver="GPKG")
    csv.write_text("line_id,seq_no,x,y,z_plan_m\nKV1,1,1,2,3\n", encoding="utf-8")
    marks = dict(csv=m.k.file_hash(csv), stake_points=m.k.file_hash(f"{points}|stake_points"))
    gaps = dict(rows=2, staked_rows=0, conflicts=[])
    report = dict(code=0, guidelines_only=False, row_clearance=gaps,
                  summary=dict(stake_count=1, stakeout_sha256=marks))
    if change != "report":
        (folder / "report/09-stakeout.json").write_text(json.dumps(report), encoding="utf-8")
    if change == "layer":
        points.unlink()
    elif change == "table":
        csv.write_text("truncated", encoding="utf-8")
    elif change == "points":
        data.geometry = [Point(1, 4)]
        data.to_file(points, layer="stake_points", driver="GPKG")
    elif change == "crs":
        data.set_crs("EPSG:32632", allow_override=True).to_file(points, layer="stake_points", driver="GPKG")
    elif change == "replaced":
        # Different from the file still on disk. Only the retained data may be checked.
        wrong = data.set_geometry([Point(1, 4)], crs=data.crs)
        monkeypatch.setattr(m.pyogrio, "read_dataframe", lambda *args, **kw: wrong)
    project.run = lambda *args, **kwargs: 0
    plan = dict(id="water", ok=True, spacing_m=20, style="", rule=m.CUT_FOR_WATER)
    m.stakes(project, {"width": 5}, plan)
    assert plan["stakes_ok"] is (change is None)
    if change is not None:
        assert "row_clearance" not in plan
        assert "incomplete" in plan["stakes_error"]
    else:
        assert plan["stake_count"] == 1
        assert plan["row_clearance"] == gaps
        original = csv.read_bytes()
        csv.write_text("edited during another plan", encoding="utf-8")
        points.unlink()
        checked_csv, checked_points = project.checked_stakes["water"]
        assert checked_csv == original and checked_points.geometry.iloc[0] == Point(1, 2)


@pytest.mark.parametrize("name", ["pattern.gpkg", "passes.gpkg", "no-rip.gpkg", "metrics.gpkg"])
def test_export_uses_checked_copy_or_stops(tmp_path, name):
    source = tmp_path / "plans"
    path = source / "water" / name
    path.parent.mkdir(parents=True)
    path.write_bytes(b"checked")
    plan = dict(id="water", file_sha256={name: m.hashlib.sha256(b"checked").hexdigest()})
    out = tmp_path / "checked"
    m.copy_drawing(source, plan, out)
    path.write_bytes(b"different")
    assert (out / "water" / name).read_bytes() == b"checked"
    with pytest.raises(m.SiteError, match="changed after measurement"):
        m.copy_drawing(source, plan, tmp_path / "changed")
    path.unlink()
    with pytest.raises(m.SiteError, match="Cannot copy"):
        m.copy_drawing(source, plan, tmp_path / "missing")


def test_gap_note_only_for_a_released_sheet():
    plan = dict(family="water", files=["water-stakes.csv"], ok=True, stakes_ok=True)
    note = m.plan_report.gap_note
    for report in (None, {}, {"unavailable": "bad line"}, {"rows": 2, "staked_rows": 2}):
        assert "Cannot check" in note(dict(plan, row_clearance=report))
    plan["row_clearance"] = dict(rows=3, staked_rows=2, conflicts=[])
    assert "No short gaps" in note(plan)
    plan["row_clearance"]["conflicts"] = [{"a": "A", "b": "B"}, {"a": "A", "b": "C"}]
    assert "2 row pairs below the minimum" in note(plan)
    for status in (dict(files=[]), dict(ok=False), dict(stakes_ok=False)):
        assert note({**plan, **status}) == "no stakes issued"
