"""Only checked field coordinates may leave the working folder."""
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import geopandas as gpd
import pytest
from shapely.geometry import LineString

import common as k
from conftest import run_it, write_guidelines, write_valley_lines
from make_plan import Project
import plan_report
import stake_out


@pytest.fixture
def drawing(tmp_path):
    project = Project(tmp_path)
    source = tmp_path / "plans" / "water"
    result = tmp_path / "result"
    result.mkdir()
    summary = dict(name="Test", answers={"use": "silvopasture"})
    plan = dict(id="water", family="water", title="Water", ok=True, tree_spacing_m=4)
    row = k.level_geom(LineString([(0, 250), (20, 250)]))
    kind, fields = k.SCHEMA["pattern"]["rows"]
    k.write_gpkg(source / "pattern.gpkg", "rows", [{"id": "A", "rip_length_m": 20.}], [row], k.LEVEL_CRS,
                 schema=(kind, {**fields, "rip_length_m": "float"}))
    k.write_gpkg(source / "pattern.gpkg", "row_ends", [{"row_id": "A"}], [row.interpolate(0)], k.LEVEL_CRS)
    k.write_gpkg(source / "no-rip.gpkg", "do_not_rip", [{"id": "1"}], [row], k.LEVEL_CRS)
    points = gpd.GeoDataFrame({"line_id": ["A", "A"], "seq_no": [1, 2], "chainage_m": [0., 20.],
                               "on_rip": [1, 1]}, geometry=list(row.boundary.geoms), crs=k.LEVEL_CRS)
    points.to_file(source / "stakeout.gpkg", layer="stake_points", driver="GPKG")
    table = (b"line_id,seq_no,x,y,z_plan_m\nA,1,650000.000,250250.000,100.000\n"
             b"A,2,650020.000,250250.000,100.000\n")
    (source / "stakeout-stake_points.csv").write_bytes(table)
    project.checked_stakes = {"water": (table, points)}
    return project, summary, plan, result


@pytest.mark.parametrize("status", [{}, {"stakes_ok": False, "stakes_error": "check failed"},
                                    {"stakes_ok": True, "stakes_error": "check failed"}, {"stakes_ok": 1}])
def test_unchecked_stakes_stay_in_working_folder(drawing, status):
    project, summary, plan, result = drawing
    files = plan_report.exports(project, summary, {**plan, **status}, result, project.folder / "plans/water")
    assert (project.folder / "plans/water/stakeout-stake_points.csv").is_file()
    assert "water-stakes.csv" not in files and not (result / "water-stakes.csv").exists()
    assert "stake_points" not in k.gpkg_layers(result / "water-plan.gpkg")
    assert "water-trees.csv" in files and (result / "water-trees.csv").is_file()


def test_no_fallback_to_working_stakes(drawing):
    project, summary, plan, result = drawing
    project.checked_stakes.clear()
    plan_report.exports(project, summary, dict(plan, stakes_ok=True), result, project.folder / "plans/water")
    assert not (result / "water-stakes.csv").exists()
    assert "stake_points" not in k.gpkg_layers(result / "water-plan.gpkg")


def test_draft_keeps_labelled_lines_without_field_coordinates(drawing):
    project, summary, plan, result = drawing
    files = plan_report.exports(project, summary, dict(plan, ok=False, stakes_ok=True), result, project.folder / "plans/water")
    assert not any(f.endswith(".csv") for f in files) and not list(result.glob("*.csv"))
    assert set(k.gpkg_layers(result / "draft-water-plan.gpkg")) == {"rows", "do_not_rip"}
    for extension, item in (("kml", "Placemark"), ("gpx", "trk")):
        tracks = ET.parse(result / f"draft-water-rows.{extension}").findall(f".//{{*}}{item}")
        assert len(tracks) == 2
        assert all(t.findtext("{*}name").startswith("DRAFT ") for t in tracks)
        assert all("check" in "".join(t.itertext()).lower() and "levels" in "".join(t.itertext()) for t in tracks)


def test_issue_the_checked_pair_even_if_working_files_change(drawing):
    project, summary, plan, result = drawing
    table, points = project.checked_stakes["water"]
    (project.folder / "plans/water/stakeout-stake_points.csv").write_bytes(b"changed")
    (project.folder / "plans/water/stakeout.gpkg").unlink()
    files = plan_report.exports(project, summary, dict(plan, stakes_ok=True), result, project.folder / "plans/water")
    assert "water-stakes.csv" in files and (result / "water-stakes.csv").read_bytes() == table
    path = result / "water-plan.gpkg"
    issued = k.read_gpkg(path, "stake_points")
    assert issued.geometry.equals(points.geometry) and issued.chainage_m.tolist() == [0., 20.]
    assert "on_rip" in points and "on_rip" not in issued and "do_not_rip" in k.gpkg_layers(path)
    assert "rip_length_m" not in k.read_gpkg(path, "rows")
    assert "rip_length_m" in project.layer("plans/water/pattern.gpkg", "rows")


def test_chainage_follows_each_line_before_coordinate_rounding(project):
    p = project("b", cell=10, config={"stakeout.stake_spacing_m": 20.})
    write_valley_lines(p, [LineString([(-50, 480), (-50, 20)])])
    write_guidelines(p, [LineString([(0, 220), (12, 220), (12, 241.001)]), LineString([(0, 200), (35, 200)])])
    assert run_it(p, "stake_out", "--guidelines") == 0
    points = k.read_gpkg(p.path_of.stakeout, "stake_points").sort_values(["line_id", "seq_no"])
    assert points.chainage_m.tolist() == pytest.approx([0, 16.5005, 33.001, 0, 17.5, 35], abs=1e-5)
    table = p.path_of.stakeout_csv.read_bytes()
    assert table.splitlines()[0] == b"line_id,seq_no,x,y,z_plan_m"
    # Feed the issued coordinates back with a measurement at the stake beyond the bend.
    issued = table.splitlines()[2].rsplit(b",", 1)[0]
    field = p.root_dir / "field.csv"
    field.write_bytes(b"line_id,seq_no,x,y,z_measured\n" + issued + b",98.5\n")
    assert run_it(p, "stake_out", "--guidelines", "--field", field) == 0
    assert p.path_of.stakeout_csv.read_bytes() == table


@pytest.mark.parametrize("step,status,decision", [("04-guidelines", "failed", None),
                                                  ("05-bundles", "stopped", "keypoints")])
def test_incomplete_drawing_is_not_reported_as_changed_skew(tmp_path, capsys, step, status, decision):
    keys = ["guidelines.skew_pct"]
    cfg = {"guidelines": {"skew_pct": 0.}}
    entry = dict(status=status, open_decision=decision, config_keys=keys, decision_keys=[],
                 config_sha256=k.config_hash(cfg, keys, []))
    with pytest.raises(SystemExit) as stop:
        stake_out.skew_history(cfg, SimpleNamespace(report_dir=tmp_path), {step: entry}, "09-stakeout", True)
    message = capsys.readouterr().err
    assert stop.value.code == k.CODE_BAD_INPUT and step in message
    assert "drawing checks" in message and "the skew of" not in message
    assert (decision or status) in message
