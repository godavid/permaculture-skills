"""Tests of export_guidance: the ISOXML task data and the WGS84 Shapefile of a finished plan.

The checks on the XML are the ones that the schema and the open parsers miss (references, names,
counts, positions). The schema test itself runs only when KEYLINE_ISOXML_XSD names a folder with
the three published XSD files; nothing here uses the network.
"""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
from pyproj import Geod
from pyproj.transformer import Transformer
import pytest
import shapely
from shapely import LineString

import export_guidance
import plan_io
from plan_folder import finished_plan, record_files

# SHA-256 of the schema files as published on isobus.net, read on 2027-01-01.
XSD = {"ISO11783_TaskFile_V4-3.xsd": "7c95235f8d2bb36e16284e90e2520c0ef05883a01c451acb4c01cd234b5352b8",
       "ISO11783_Common_V4-3.xsd": "7e686a3cbba13b2b607f2742d83abe096fdd620677ad3f1bdf7a28988986e2ec",
       "ISO11783_TaskFile_V3-3.xsd": "eef7b4b2dd982bf66601aded987d2fcb44da4d40337565b797565f5aafa6c8b9"}
NAME = re.compile(r"[A-Z]{3}[A-Z0-9]*")
ID = re.compile(r"[A-Z]{3}[0-9]+")
DEGREES = re.compile(r"-?\d+\.\d{9}")
SHAPEFILE_PARTS = (".shp", ".shx", ".dbf", ".prj", ".cpg")


def line(y, x0=0.0, x1=120.0):
    return LineString([(x0, y), (x1, y)])


def curve(y, x0=0.0, x1=120.0):
    """A wavy line with a vertex every 2 m, and one 8 m gap that the export has to fill."""
    xs = [x for x in np.arange(x0, x1 + 0.5, 2.0) if not 40.0 < x < 48.0]
    return LineString([(x, y + 3.0 * np.sin(x / 20.0)) for x in xs])


def export(folder, *arguments):
    return export_guidance.main([str(folder), *arguments])


def target(folder, name="long"):
    return folder / "result" / f"{name}-guidance"


def summary(folder, name="long"):
    return json.loads((target(folder, name) / "guidance.json").read_text(encoding="utf-8"))


def taskdata(folder, kind, name="long"):
    return ET.parse(target(folder, name) / kind / "TASKDATA" / "TASKDATA.XML").getroot()


def positions(lsg):
    """The points of one LSG as an array of (longitude, latitude)."""
    return np.array([(float(p.get("D")), float(p.get("C"))) for p in lsg.findall("PNT")])


def transformer(plan):
    """The conversion to WGS84 of the planner's own outputs (geopandas `to_crs`)."""
    return Transformer.from_crs(plan.rows.crs, "EPSG:4326", always_xy=True)


def projected(plan, lon_lat):
    """WGS84 positions back in the plan's projection."""
    x, y = transformer(plan).transform(lon_lat[:, 0], lon_lat[:, 1], direction="INVERSE")
    return np.column_stack([x, y])


def box_wgs84(plan, margin=0.001):
    """(west, south, east, north) of the boundary in degrees, a little enlarged."""
    x0, y0, x1, y1 = plan.boundary.bounds
    lon, lat = transformer(plan).transform([x0, x0, x1, x1], [y0, y1, y0, y1])
    return min(lon) - margin, min(lat) - margin, max(lon) + margin, max(lat) + margin


def assert_same_line(plan, lon_lat, drawn):
    """Every exported vertex lies on the drawn line within 1 mm, with the same ends; the drawn line
    stays within the simplifying tolerance (0.02 m) of the exported one."""
    back = projected(plan, lon_lat)
    assert shapely.distance(shapely.points(back), drawn).max() <= 0.001
    assert np.abs(back[0] - drawn.coords[0]).max() <= 0.001 and np.abs(back[-1] - drawn.coords[-1]).max() <= 0.001
    assert shapely.hausdorff_distance(LineString(back), drawn, densify=0.1) <= 0.021
    assert LineString(back).length == pytest.approx(drawn.length, abs=0.05)


def mixed_plan(project, **options):
    rows = {"K1": [curve(100), curve(125), line(150)], "K2": [line(300, 0.0, 2.5)]}
    return finished_plan(project("a"), rows, passes=[curve(112.5), curve(137.5)], **options)


def test_v4_taskdata_follows_the_specification(project, capsys):
    folder = mixed_plan(project)
    assert export(folder) == 0
    plan = plan_io.load(folder)
    west, south, east, north = box_wgs84(plan)
    sources = {"rows": plan.rows.geometry.tolist(),
               "passes": [plan.passes.geometry.iloc[i] for i in np.argsort(plan.passes.id.values)]}
    expected_names = {"rows": ["ROW001", "ROW002", "ROW003", "ROW004"], "passes": ["PASS001", "PASS002"]}
    for kind, drawn in sources.items():
        root = taskdata(folder, kind)
        assert root.tag == "ISO11783_TaskData"
        assert (root.get("VersionMajor"), root.get("VersionMinor"), root.get("DataTransferOrigin")) == ("4", "3", "1")
        assert root.get("ManagementSoftwareManufacturer") == "keyline-design" and root.get("ManagementSoftwareVersion")
        # Every id is unique and every reference points to an existing id.
        ids = [e.get("A") for e in root.iter() if e.tag in ("CTR", "FRM", "PFD", "GGP", "GPN")]
        ids += [e.get("E") for e in root.iter("PLN")]
        assert len(ids) == len(set(ids)) and all(ID.fullmatch(i) and len(i) <= 14 for i in ids)
        field = root.find("PFD")
        assert field.get("E") in ids and field.get("F") in ids and root.find("FRM").get("I") in ids
        assert field.get("E").startswith("CTR") and field.get("F").startswith("FRM")
        assert int(field.get("D")) > 0
        # The boundary: one closed outer ring.
        ring = positions(field.find("PLN/LSG"))
        assert field.find("PLN").get("A") == "1" and field.find("PLN/LSG").get("A") == "1"
        assert (ring[0] == ring[-1]).all() and {p.get("A") for p in field.iter("PNT")} >= {"2"}
        # One group with exactly one pattern per drawn line, nothing to replicate or extend.
        groups = field.findall("GGP")
        assert len(groups) == len(drawn)
        assert [g.get("B") for g in groups] == expected_names[kind]
        for group, source in zip(groups, drawn):
            patterns = group.findall("GPN")
            assert len(patterns) == 1 and len(list(group)) == 1
            pattern = patterns[0]
            assert pattern.get("B") == group.get("B")
            assert NAME.fullmatch(pattern.get("B")) and len(pattern.get("B")) <= 32
            assert (pattern.get("E"), pattern.get("F"), pattern.get("I")) == ("4", "4", "16")
            assert pattern.get("M") == "EPSG:23700"
            strings = pattern.findall("LSG")
            assert len(strings) == 1 and strings[0].get("A") == "5"
            points = strings[0].findall("PNT")
            kinds = [p.get("A") for p in points]
            if len(source.coords) == 2:
                assert pattern.get("C") == "1" and kinds == ["6", "7"]
            else:
                assert pattern.get("C") == "3" and len(points) >= 3
                assert kinds == ["6"] + ["9"] * (len(points) - 2) + ["7"]
            assert all(DEGREES.fullmatch(p.get("C")) and DEGREES.fullmatch(p.get("D")) for p in points)
            where = positions(strings[0])
            # C is the latitude and D the longitude: swapped values fall outside the land.
            assert ((where[:, 0] > west) & (where[:, 0] < east)).all()
            assert ((where[:, 1] > south) & (where[:, 1] < north)).all()
            assert_same_line(plan, where, source)
            if len(points) > 2:
                gaps = np.hypot(*np.diff(projected(plan, where), axis=0).T)
                assert gaps.max() <= 3.0 + 0.001
        ring_box = (ring[:, 0].min() > west, ring[:, 0].max() < east, ring[:, 1].min() > south, ring[:, 1].max() < north)
        assert all(ring_box)
    info = summary(folder)
    assert info["tested_on_display"] is False and info["draft"] is False and info["isoxml_version"] == 4
    assert info["rows"]["lines"] == 4 and info["passes"]["lines"] == 2
    assert info["rows"]["largest_point_count"] == max(len(g.find("GPN/LSG")) for g in taskdata(folder, "rows").iter("GGP"))
    assert info["rows"]["taskdata_bytes"] == (target(folder) / "rows" / "TASKDATA" / "TASKDATA.XML").stat().st_size
    assert [(x["name"], x["source"], x["row_no"]) for x in info["rows"]["names"]] == [
        ("ROW001", "K1-k0", 1), ("ROW002", "K1-k+1", 2), ("ROW003", "K1-k+2", 3), ("ROW004", "K2-k0", 4)]
    assert [(x["name"], x["source"]) for x in info["passes"]["names"]] == [("PASS001", "m0001"), ("PASS002", "m0002")]
    assert info["dropped"] == [] and info["flagged_rows"] == []
    transformation = info["transformation"]
    assert transformation["from"] == "EPSG:23700" and transformation["to"] == "EPSG:4326"
    assert transformation["description"] and transformation["definition"]
    assert isinstance(transformation["best_available"], bool)
    printed = capsys.readouterr().out
    assert "Not tested on a real display" in printed and transformation["description"] in printed


def test_natural_order_of_many_passes(project):
    passes = [line(10.0 + 2.0 * i) for i in range(11)]
    folder = finished_plan(project("a"), [line(100)], passes=passes)
    assert export(folder) == 0
    names = summary(folder)["passes"]["names"]
    assert [x["name"] for x in names] == [f"PASS{i:03d}" for i in range(1, 12)]
    assert [x["source"] for x in names] == [f"m{i:04d}" for i in range(1, 12)]


def test_plan_without_passes_writes_no_pass_files(project):
    folder = finished_plan(project("a"), [curve(100)])
    assert export(folder) == 0
    out = target(folder)
    assert (out / "rows" / "TASKDATA" / "TASKDATA.XML").is_file() and not (out / "passes").exists()
    assert sorted(f.stem for f in (out / "shapefile").iterdir() if f.suffix == ".shp") == ["boundary", "rows"]
    assert summary(folder)["passes"]["lines"] == 0


def test_v3_writes_line_strings_under_the_field(project):
    folder = mixed_plan(project)
    assert export(folder, "--isoxml-version", "3") == 0
    plan = plan_io.load(folder)
    for kind, count in (("rows", 4), ("passes", 2)):
        root = taskdata(folder, kind)
        assert (root.get("VersionMajor"), root.get("VersionMinor")) == ("3", "3")
        assert not list(root.iter("GGP")) and not list(root.iter("GPN"))
        assert all(e.get("E") is None for e in root.iter("PLN"))
        strings = root.findall("PFD/LSG")
        assert len(strings) == count and all(s.get("A") == "5" for s in strings)
        names = [s.get("B") for s in strings]
        assert len(set(names)) == count and all(NAME.fullmatch(n) and len(n) <= 32 for n in names)
        assert all(p.get("A") == "2" for s in strings for p in s.findall("PNT"))
        assert all(len(s.findall("PNT")) >= 2 for s in strings)
    rows = taskdata(folder, "rows").findall("PFD/LSG")
    for string, source in zip(rows, plan.rows.geometry):
        assert_same_line(plan, positions(string), source)
    assert summary(folder)["isoxml_version"] == 3
    assert "ISOXML version 3" in (target(folder) / "README.txt").read_text(encoding="utf-8")


@pytest.mark.parametrize("version", [4, 3])
def test_taskdata_validates_against_the_published_schema(project, version):
    where = os.environ.get("KEYLINE_ISOXML_XSD")
    if not where:
        pytest.skip("KEYLINE_ISOXML_XSD is not set: it names the folder with the ISO 11783-10 XSD files")
    if not shutil.which("xmllint"):
        pytest.skip("xmllint is not installed")
    for name, digest in XSD.items():
        file = Path(where) / name
        assert file.is_file(), f"{name} is missing in KEYLINE_ISOXML_XSD (give an absolute path)"
        assert hashlib.sha256(file.read_bytes()).hexdigest() == digest, f"{name} is not the published file"
    schema = Path(where) / f"ISO11783_TaskFile_V{version}-3.xsd"
    folder = mixed_plan(project, do_not_rip=[LineString([(50, 90), (50, 160)])])
    assert export(folder, "--isoxml-version", str(version), "--cut-rows") == 0
    for kind in ("rows", "passes"):
        file = target(folder) / kind / "TASKDATA" / "TASKDATA.XML"
        result = subprocess.run(["xmllint", "--nonet", "--noout", "--schema", str(schema), str(file)],
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stderr


def test_shapefiles_read_back_as_wgs84_lines(project):
    folder = mixed_plan(project, do_not_rip=[LineString([(50, 110), (50, 115)])])
    assert export(folder) == 0
    plan = plan_io.load(folder)
    west, south, east, north = box_wgs84(plan)
    shapes = target(folder) / "shapefile"
    for kind, count in (("rows", 4), ("passes", 3), ("do_not_rip", 1)):
        assert all((shapes / f"{kind}{part}").is_file() for part in SHAPEFILE_PARTS)
        frame = gpd.read_file(shapes / f"{kind}.shp")
        assert len(frame) == count and frame.crs.to_epsg() == 4326
        assert (frame.geom_type == "LineString").all() and not frame.has_z.any()
        assert frame.Name.is_unique and all(NAME.fullmatch(n) and len(n) <= 32 for n in frame.Name)
        assert set(frame.columns) == {"Name", "id", "source", "geometry"}
        assert all(len(c) <= 10 for c in frame.columns)
        assert frame["id"].tolist() == [0 if len(g.coords) == 2 else 1 for g in frame.geometry]
        x0, y0, x1, y1 = frame.total_bounds    # longitude first in a Shapefile
        assert west < x0 and x1 < east and south < y0 and y1 < north
    assert (shapes / "boundary.cpg").read_text(encoding="ascii").strip().upper() == "UTF-8"
    rows = gpd.read_file(shapes / "rows.shp")
    assert rows.Name.tolist() == ["ROW001", "ROW002", "ROW003", "ROW004"]
    assert rows.source.tolist() == plan.rows.id.tolist()
    # The Shapefile and the task data hold the same positions.
    for group, geometry in zip(taskdata(folder, "rows").iter("GGP"), rows.geometry):
        assert np.abs(positions(group.find("GPN/LSG")) - shapely.get_coordinates(geometry)).max() < 1e-9
    for geometry, source in zip(rows.geometry, plan.rows.geometry):
        assert_same_line(plan, shapely.get_coordinates(geometry), source)
    boundary = gpd.read_file(shapes / "boundary.shp")
    assert all((shapes / f"boundary{part}").is_file() for part in SHAPEFILE_PARTS)
    assert len(boundary) == 1 and boundary.crs.to_epsg() == 4326 and boundary.geom_type.tolist() == ["Polygon"]
    assert boundary.Name.tolist() == ["BOUNDARY"]
    ring = projected(plan, shapely.get_coordinates(boundary.geometry.iloc[0]))
    assert shapely.distance(shapely.points(ring), plan.boundary.exterior).max() <= 0.001


def pieces_of(folder, plan, kind, name="long"):
    """{line name: geometry in the plan's projection} of one exported set."""
    return {group.get("B"): LineString(projected(plan, positions(group.find("GPN/LSG"))))
            for group in taskdata(folder, kind, name).iter("GGP")}


def test_pass_is_cut_at_a_flagged_stretch_and_rows_stay_whole(project, capsys):
    crossing = LineString([(50, 90), (50, 120)])        # crosses the row and the first pass
    along = LineString([(30, 137.5), (60, 137.5)])      # lies on the second pass
    folder = finished_plan(project("a"), [line(100), line(125, 0, 40)],
                           passes=[line(112.5), line(137.5), line(160)], do_not_rip=[crossing, along])
    assert export(folder) == 0
    plan = plan_io.load(folder)
    flagged = shapely.union_all(plan.do_not_rip.geometry.values)
    passes = pieces_of(folder, plan, "passes")
    assert list(passes) == ["PASS001A", "PASS001B", "PASS002A", "PASS002B", "PASS003"]
    for geometry in passes.values():
        assert geometry.distance(flagged) >= 0.5
    assert passes["PASS001A"].length == pytest.approx(49.45, abs=0.01)
    assert passes["PASS001B"].length == pytest.approx(69.45, abs=0.01)
    assert passes["PASS002A"].length == pytest.approx(29.45, abs=0.01)
    assert passes["PASS002B"].length == pytest.approx(59.45, abs=0.01)
    assert passes["PASS003"].length == pytest.approx(120.0, abs=0.01)
    # Pieces run in the direction of the drawn pass, A first.
    start = plan.passes.geometry.iloc[0].coords[0]
    assert np.abs(np.array(passes["PASS001A"].coords[0]) - start).max() <= 0.001
    # The rows are planting lines: whole by default, but the flagged length is said and recorded.
    rows = pieces_of(folder, plan, "rows")
    assert list(rows) == ["ROW001", "ROW002"]
    assert rows["ROW001"].length == pytest.approx(120.0, abs=0.01)
    info = summary(folder)
    assert [(x["name"], x["source"]) for x in info["flagged_rows"]] == [("ROW001", "K1-k0")]
    assert 1.0 <= info["flagged_rows"][0]["flagged_m"] <= 1.1
    assert info["rows_cut"] is False and info["do_not_rip"]["clearance_m"] == 0.5
    assert [(x["name"], x["source"]) for x in info["passes"]["names"]] == [
        ("PASS001A", "m0001"), ("PASS001B", "m0001"), ("PASS002A", "m0002"), ("PASS002B", "m0002"), ("PASS003", "m0003")]
    printed = capsys.readouterr().out
    row_line = next(text for text in printed.splitlines() if "ROW001" in text and "do-not-rip" in text)
    assert f"{info['flagged_rows'][0]['flagged_m']:.1f} m" in row_line and "K1-k0" in row_line
    assert "ROW001" in (target(folder) / "README.txt").read_text(encoding="utf-8")
    stretches = gpd.read_file(target(folder) / "shapefile" / "do_not_rip.shp")
    assert stretches.Name.tolist() == ["NORIP001", "NORIP002"] and info["do_not_rip"]["lines"] == 2
    for geometry, source in zip(stretches.geometry, plan.do_not_rip.geometry):
        assert_same_line(plan, shapely.get_coordinates(geometry), source)


def test_cut_rows_cuts_the_rows_like_passes(project):
    folder = finished_plan(project("a"), [line(100), curve(125)], do_not_rip=[LineString([(50, 90), (50, 110)])])
    assert export(folder, "--cut-rows") == 0
    plan = plan_io.load(folder)
    rows = pieces_of(folder, plan, "rows")
    assert list(rows) == ["ROW001A", "ROW001B", "ROW002"]
    flagged = plan.do_not_rip.geometry.iloc[0]
    assert all(g.distance(flagged) >= 0.5 for g in rows.values())
    assert rows["ROW001A"].length + rows["ROW001B"].length == pytest.approx(120.0 - 1.10, abs=0.01)
    info = summary(folder)
    assert info["rows_cut"] is True and info["flagged_rows"][0]["name"] == "ROW001"
    assert [(x["name"], x["row_no"]) for x in info["rows"]["names"]] == [("ROW001A", 1), ("ROW001B", 1), ("ROW002", 2)]
    assert gpd.read_file(target(folder) / "shapefile" / "rows.shp").Name.tolist() == ["ROW001A", "ROW001B", "ROW002"]


def arc(radius, first, last):
    """A part of a circle around (60, 100) with a vertex at every degree."""
    angles = np.radians(np.arange(first, last + 1))
    return LineString(np.column_stack([60.0 + radius * np.cos(angles), 100.0 + radius * np.sin(angles)]))


def test_pass_beside_a_curved_stretch_keeps_the_clearance(project):
    # Leaving out vertices moves a chord of the outer line towards the stretch by up to 0.02 m:
    # the cut has to be wider than that.
    folder = finished_plan(project("a"), [line(100)], passes=[arc(30.515, 26, 154), arc(30.56, 26, 154)],
                           do_not_rip=[arc(30.0, 20, 160)])
    assert export(folder) == 0
    plan = plan_io.load(folder)
    passes = pieces_of(folder, plan, "passes")
    assert list(passes) == ["PASS002"]
    assert len(passes["PASS002"].coords) < 100      # vertices were left out
    assert passes["PASS002"].distance(plan.do_not_rip.geometry.iloc[0]) >= 0.5
    assert [x["name"] for x in summary(folder)["dropped"]] == ["PASS001"]


def test_pass_inside_a_flagged_stretch_is_dropped_and_reported(project, capsys):
    folder = finished_plan(project("a"), [line(100)], passes=[line(112.5, 40, 60), line(140)],
                           do_not_rip=[line(112.5, 30, 70)])
    assert export(folder) == 0
    info = summary(folder)
    assert [x["name"] for x in info["passes"]["names"]] == ["PASS002"]    # the number of the pass stays
    assert [(x["name"], x["source"]) for x in info["dropped"]] == [("PASS001", "m0001")]
    assert "PASS001" in capsys.readouterr().out
    assert len(taskdata(folder, "passes").findall("PFD/GGP")) == 1


def test_failed_plan_is_refused_unless_draft(project, capsys):
    folder = finished_plan(project("a"), [curve(100), line(125)], ok=False, passes=[curve(112.5)],
                           do_not_rip=[LineString([(50, 90), (50, 120)])])
    before = sorted(str(f) for f in folder.rglob("*"))
    assert export(folder, "--plan", "long") == 2
    assert sorted(str(f) for f in folder.rglob("*")) == before
    assert "--draft" in capsys.readouterr().err

    assert export(folder, "--plan", "long", "--draft") == 0
    assert not target(folder).exists() and target(folder, "draft-long").is_dir()
    names = [g.get("B") for kind in ("rows", "passes") for g in taskdata(folder, kind, "draft-long").iter("GGP")]
    names += [p.get("B") for kind in ("rows", "passes") for p in taskdata(folder, kind, "draft-long").iter("GPN")]
    shapes = target(folder, "draft-long") / "shapefile"
    for kind in ("rows", "passes", "do_not_rip", "boundary"):
        names += gpd.read_file(shapes / f"{kind}.shp").Name.tolist()
    info = summary(folder, "draft-long")
    names += [x["name"] for kind in ("rows", "passes") for x in info[kind]["names"]]
    assert len(names) == 2 * (2 + 2) + (2 + 2 + 1 + 1) + (2 + 2)
    assert all(n.startswith("DRAFT") and NAME.fullmatch(n) and len(n) <= 32 for n in names)
    assert "DRAFTROW001" in names and "DRAFTPASS001A" in names
    assert info["draft"] is True and info["tested_on_display"] is False
    assert "DRAFT" in (target(folder, "draft-long") / "README.txt").read_text(encoding="utf-8").splitlines()[0]
    assert "DRAFT" in capsys.readouterr().out


def test_draft_warns_when_an_export_of_the_passed_plan_is_left(project, capsys):
    p = project("a")
    folder = finished_plan(p, [line(100)])
    assert export(folder) == 0
    finished_plan(p, [line(105)], ok=False)
    capsys.readouterr()
    assert export(folder, "--plan", "long", "--draft") == 0
    printed = capsys.readouterr().out
    assert target(folder).is_dir() and target(folder, "draft-long").is_dir()
    warning = next(text for text in printed.splitlines() if text.startswith("Warning"))
    assert str(target(folder)) in warning and "earlier" in warning


def test_unreadable_input_exits_with_1_and_writes_nothing(project, tmp_path, capsys):
    assert export(tmp_path / "nothing-here") == 1
    folder = finished_plan(project("a"), [line(100)], passes=[line(112.5)])
    (folder / "plans" / "long" / "passes.gpkg").write_bytes(b"not a GeoPackage")
    assert export(folder) == 1
    assert not target(folder).exists()
    assert "cannot be read" in capsys.readouterr().err


def test_second_run_leaves_no_file_of_the_first(project):
    p = project("a")
    folder = finished_plan(p, [line(100)], passes=[line(112.5)])
    assert export(folder) == 0 and (target(folder) / "passes").is_dir()
    finished_plan(p, [line(100)])
    assert export(folder) == 0
    assert not (target(folder) / "passes").exists() and not (target(folder) / "shapefile" / "passes.shp").exists()


def test_out_folder_and_the_not_tested_statement(project, tmp_path):
    folder = mixed_plan(project)
    assert export(folder, "--out", str(tmp_path / "usb")) == 0
    out = tmp_path / "usb" / "long-guidance"
    assert (out / "rows" / "TASKDATA" / "TASKDATA.XML").is_file() and not target(folder).exists()
    readme = (out / "README.txt").read_text(encoding="utf-8")
    assert "Not tested on a real display" in readme and "DRAFT" not in readme
    assert json.loads((out / "guidance.json").read_text(encoding="utf-8"))["tested_on_display"] is False
    raw = (out / "rows" / "TASKDATA" / "TASKDATA.XML").read_bytes()
    assert raw.startswith(b'<?xml version="1.0" encoding="UTF-8"?>') and b"xmlns" not in raw
    page = Path(export_guidance.__file__).resolve().parent.parent / "references" / "guidance-export.md"
    text = page.read_text(encoding="utf-8")
    assert "not tested on a real display" in text.lower()
    assert "lk_technik_path_planner" in text      # the GPL plugin is named by its link


@pytest.mark.parametrize("site", [(15.0, 50.0), (17.22, 48.85)], ids=["bohemia", "skalica"])
def test_positions_use_the_transformation_of_the_site_in_another_projection(project, site):
    # EPSG:5514 has several transformations to WGS84 that differ by metres. The one that fits the
    # site is what PROJ itself picks for a position, and what plan_io uses for the tree positions.
    # Near Skalica the one ranked first for the area of the land is another one, about 1 m off.
    folder = finished_plan(project("a"), [curve(100), line(125)], passes=[line(112.5)])
    layers = [(folder / "data" / "boundary.gpkg", "boundary"), (folder / "plans" / "long" / "pattern.gpkg", "rows"),
              (folder / "plans" / "long" / "pattern.gpkg", "guideline_lines"),
              (folder / "plans" / "long" / "passes.gpkg", "passes")]
    east, north = Transformer.from_crs(4326, 5514, always_xy=True).transform(*site)
    for file, layer in layers:      # the same land, moved to `site` on the S-JTSK grid
        frame = gpd.read_file(file, layer=layer)
        moved = frame.geometry.translate(east - 650_000.0, north - 250_000.0)
        frame.set_geometry(moved.set_crs(5514, allow_override=True)).to_file(file, layer=layer, driver="GPKG")
    record_files(folder)
    assert export(folder) == 0
    plan = plan_io.load(folder)
    assert plan.rows.crs.to_epsg() == 5514
    geod = Geod(ellps="WGS84")

    def metres(lon_lat, expected):
        return geod.inv(lon_lat[:, 0], lon_lat[:, 1], expected.x.values, expected.y.values)[2].max()

    groups = list(taskdata(folder, "rows").iter("GGP"))
    assert [g.get("B") for g in groups] == ["ROW001", "ROW002"]
    trees = plan.trees()
    for group, drawn in zip(groups, plan.rows.itertuples()):
        where = positions(group.find("GPN/LSG"))
        ends = gpd.GeoSeries(shapely.points([drawn.geometry.coords[0], drawn.geometry.coords[-1]]),
                             crs=plan.rows.crs).to_crs(4326)
        assert metres(where[[0, -1]], ends) <= 0.01
        first = trees[(trees.row == drawn.id) & (trees.tree == 1)].iloc[0]      # it stands on the row's first vertex
        assert geod.inv(where[0, 0], where[0, 1], first.lon, first.lat)[2] <= 0.02
        assert group.find("GPN").get("M") == "EPSG:5514"
    outline = gpd.read_file(target(folder) / "shapefile" / "boundary.shp").geometry.iloc[0]
    expected = gpd.GeoSeries([plan.boundary], crs=plan.rows.crs).to_crs(4326).iloc[0]
    assert shapely.hausdorff_distance(outline.exterior, expected.exterior) <= 1e-7      # degrees: about 1 cm
    move = summary(folder)["transformation"]
    assert move["from"] == "EPSG:5514"
    # The operation that is recorded is the one that gave the positions.
    used = transformer(plan)
    used.transform(*plan.rows.geometry.iloc[0].coords[0])
    assert move["description"] == used.get_last_used_operation().description
    assert move["definition"] == used.get_last_used_operation().definition
    assert move["description"] in (target(folder) / "README.txt").read_text(encoding="utf-8")


def test_ripped_rows_of_a_subsoiling_plan_are_always_cut(project, capsys):
    # Without trees the rows are the ripped lines: they must not run through a do-not-rip stretch.
    folder = finished_plan(project("a"), [line(100)], use="subsoiling", do_not_rip=[LineString([(50, 90), (50, 110)])])
    assert export(folder) == 0
    plan = plan_io.load(folder)
    rows = pieces_of(folder, plan, "rows")
    assert list(rows) == ["ROW001A", "ROW001B"]
    assert all(g.distance(plan.do_not_rip.geometry.iloc[0]) >= 0.5 for g in rows.values())
    assert summary(folder)["rows_cut"] is True
    printed = capsys.readouterr().out
    assert "the row is cut there" in printed and "2 ripped rows" in printed
    readme = (target(folder) / "README.txt").read_text(encoding="utf-8")
    assert "ripped rows" in readme and "tree rows" not in readme
    assert "planting" not in readme.lower() and "plant or" not in readme


def test_failed_export_keeps_the_earlier_one_whole(project, monkeypatch, capsys):
    folder = finished_plan(project("a"), [line(100)], passes=[line(112.5)])
    assert export(folder) == 0

    def files():
        return {str(f.relative_to(folder)): f.read_bytes() for f in sorted(folder.rglob("*")) if f.is_file()}

    before = files()

    def no_space(*arguments, **options):
        raise OSError("no space left")

    monkeypatch.setattr(export_guidance, "readme", no_space)      # the last file of the export
    assert export(folder) == 1
    assert files() == before and not list(folder.rglob(".long-guidance*"))
    error = capsys.readouterr().err
    assert error.startswith("Error: ") and "cannot be written" in error


def snapshot(folder):
    return {str(f.relative_to(folder)): f.read_bytes() for f in sorted(folder.rglob("*")) if f.is_file()}


def fail_the_swap(monkeypatch, error):
    """The new export cannot take the place of the old one."""
    rename = Path.rename

    def broken(self, destination):
        if self.name.endswith(".part"):
            raise error
        return rename(self, destination)

    monkeypatch.setattr(Path, "rename", broken)


@pytest.mark.parametrize("error", [OSError("busy"), KeyboardInterrupt()], ids=["error", "interrupted"])
def test_failed_swap_keeps_the_earlier_export(project, monkeypatch, error):
    folder = finished_plan(project("a"), [line(100)], passes=[line(112.5)])
    assert export(folder) == 0
    before = snapshot(target(folder))
    fail_the_swap(monkeypatch, error)
    if isinstance(error, OSError):
        assert export(folder) == 1
    else:
        with pytest.raises(KeyboardInterrupt):
            export(folder)
    assert snapshot(target(folder)) == before


def test_export_left_aside_by_a_stopped_run_survives_a_failed_rerun(project, monkeypatch):
    # A run that was killed between the two renames leaves the only whole export beside the target.
    folder = finished_plan(project("a"), [line(100)])
    assert export(folder) == 0
    before = snapshot(target(folder))
    aside = target(folder).with_name(".long-guidance.old")
    target(folder).rename(aside)
    with monkeypatch.context() as patch:
        fail_the_swap(patch, OSError("busy"))
        assert export(folder) == 1
    assert snapshot(target(folder)) == before
    assert export(folder) == 0 and not aside.exists()


def test_output_folder_that_is_a_file_exits_with_1(project, capsys):
    folder = finished_plan(project("a"), [line(100)])
    (folder / "taken").write_text("a file, not a folder", encoding="utf-8")
    assert export(folder, "--out", str(folder / "taken")) == 1
    assert "cannot be written" in capsys.readouterr().err


def edit_name(folder, name):
    file = folder / "result" / "plan.json"
    file.write_text(json.dumps({**json.loads(file.read_text(encoding="utf-8")), "name": name}), encoding="utf-8")


@pytest.mark.parametrize("version", ["4", "3"])
def test_site_name_cannot_break_the_xml(project, version):
    folder = finished_plan(project("a"), [line(100)])
    edit_name(folder, 'A\x01\uffff"/><TSK A="TSK1"/>&')
    assert export(folder, "--isoxml-version", version) == 0
    root = taskdata(folder, "rows")      # it parses
    assert root.find("PFD").get("C") == 'A"/><TSK A="TSK1"/>&' and not list(root.iter("TSK"))


@pytest.mark.parametrize("name", [".long-guidance.part", ".long-guidance.old", "long-guidance"])
def test_a_link_in_the_place_of_a_working_folder_is_not_followed(project, tmp_path, name):
    folder = finished_plan(project("a"), [line(100)])
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "README.txt").write_text("mine", encoding="utf-8")
    (folder / "result" / name).symlink_to(outside)
    for _ in range(2):
        assert export(folder) == 0
    assert snapshot(outside) == {"README.txt": b"mine"}
    assert target(folder).is_dir() and not target(folder).is_symlink()
    assert not list((folder / "result").glob(".long-guidance*"))
