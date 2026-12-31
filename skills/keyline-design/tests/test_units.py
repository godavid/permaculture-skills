"""Checks of the units, polygons and switches used in planning."""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box

import common as k
from conftest import run_it, write_config, toml_text


@pytest.mark.parametrize("gradient", [0.0, 0.01])
@pytest.mark.parametrize("info", ["complete", "partial_mask", "none"])
def test_skew_with_and_without_valley_distance(gradient, info, capsys):
    f = k.synthetic_surface("b")
    original = f.z.copy()
    vdist = np.full_like(f.z, 25.0)
    if info == "partial_mask":
        vdist[0] = np.nan
    elif info == "none":
        vdist[:] = np.nan
    if gradient and info == "none":
        with pytest.raises(SystemExit) as error:
            k.skewed(f, vdist, gradient)
        assert error.value.code == 1
        message = capsys.readouterr().err
        assert all(word in message for word in ("valley distance", "0%", "guide point", "block planning"))
    else:
        got = k.skewed(f, vdist, gradient)
        expected = original + 0.25 if gradient else original
        if gradient and info == "partial_mask":
            expected[0] = np.nan
        np.testing.assert_array_equal(got.z, expected)
    np.testing.assert_array_equal(f.z, original)


def test_skew_without_a_valley_stops_both_planners(project, capsys):
    from conftest import (write_workable_area, write_ridge_lines, write_keypoints, write_layer, write_catchments,
                          write_valley_distance, write_valley_lines)

    p = project("b", config={"guidelines.skew_pct": 1.0},
                decisions={"guide_points": ["GP1"], "guideline_directions": {"GL1": "down"}})
    write_valley_lines(p, [])
    write_ridge_lines(p, [])
    write_catchments(p, [], [])
    write_workable_area(p)
    write_valley_distance(p, lambda x, y: np.full_like(x, np.nan))
    write_keypoints(p, [])
    write_layer(p, "keypoint", "guide_point_candidates", [Point(0, 250)], id="GP1",
             method="lowest", z_m=100.0)
    original = p.config.read_bytes()
    for script in ("draw_guidelines", "draw_bundles"):
        assert run_it(p, script) == 1
        assert "valley distance" in capsys.readouterr().err
    assert p.config.read_bytes() == original
    assert not p.path_of.guidelines.exists() and not p.path_of.pattern.exists()


@pytest.mark.parametrize("key_of,value", [
    ("bundle.water_rule_flag_only", "false"),
    ("bundle.separate_tree_row_and_rip", "true"),
    ("bundle.no_headland_beside_foreign_row", 0),
    ("bundle.foreign_spacing_in_bundle_build", 1),
])
def test_bundle_switch_must_be_boolean(project, key_of, value, capsys):
    p = project("b")
    with pytest.raises(SystemExit) as error:
        write_config(p, {key_of: value})
    assert error.value.code == 1
    message = capsys.readouterr().err
    assert key_of in message and "true" in message and "false" in message


@pytest.mark.parametrize("key_of,value", [
    ("equipment.max_width_m", True),
    ("equipment.min_turning_radius_m", True),
    ("equipment.min_turning_radius_m", "12"),
    ("equipment.max_width_m", float("inf")),
    ("keypoint.contour_intervals_m", [False, 1.]),
    *[("project.excluded_layers", v) for v in
      (False, "", "road.gpkg", [" "], ["|layer"], ["road.gpkg|"], ["road.gpkg|road|layer"], [False])],
])
def test_wrongly_narrow_machine_and_vanishing_exclusion(project, capsys, key_of, value):
    p = project("b")
    with pytest.raises(SystemExit) as error:
        write_config(p, {key_of: value})
    assert error.value.code == 1
    assert key_of in capsys.readouterr().err


@pytest.mark.parametrize("crs", ["EPSG:4326", "EPSG:2263", "EPSG:9999999"])
def test_bad_project_crs_writes_no_boundary(project, crs, capsys):
    p = project("b")
    p.cfg["project"].update(crs=crs, boundary="data/new-boundary.gpkg|boundary")
    p.config.write_text(toml_text(p.cfg), encoding="utf-8")
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/boundary.gpkg|boundary") == 1
    assert "project.crs" in capsys.readouterr().err
    assert not Path("data/new-boundary.gpkg").exists()


def test_wgs84_boundary_into_metric_project_crs(project):
    from prepare_terrain import reproject_boundary

    p = project("b")
    g = k.read_gpkg("data/boundary.gpkg", "boundary").to_crs("EPSG:4326")
    g.to_file("data/boundary.geojson", driver="GeoJSON")
    write_config(p, {"project.crs": "EPSG:32634", "project.boundary": "data/new-boundary.gpkg|boundary"})
    reproject_boundary(p.cfg, "data/boundary.geojson")
    target = k.read_gpkg("data/new-boundary.gpkg", "boundary")
    assert target.crs.to_epsg() == 32634
    assert target.geometry.area.sum() == pytest.approx(g.to_crs(target.crs).area.sum(), rel=1e-5)


def test_empty_exclusion_allowed_empty_boundary_fails(project, capsys):
    p = project("b")
    k.write_gpkg("data/empty.gpkg", "strip_zone", [], [], p.crs, schema=("Polygon", {"id": "str"}))
    empty_value = "data/empty.gpkg|strip_zone"
    write_config(p, {"project.excluded_layers": [empty_value], "project.boundary": empty_value})
    assert k.read_excluded_layers(p.cfg) is None
    with pytest.raises(SystemExit) as error:
        k.read_boundary(p.cfg)
    assert error.value.code == 1 and "project.boundary" in capsys.readouterr().err
    obstacle = MultiPolygon([box(650000, 250010, 650010, 250020)])
    k.write_gpkg("data/road.gpkg", "road", [{"id": "A"}], [obstacle], p.crs)
    write_config(p, {"project.excluded_layers": [empty_value, "data/road.gpkg|road"]})
    assert k.read_excluded_layers(p.cfg).equals(obstacle)


def test_do_not_pick_the_first_of_several_layers(project, capsys):
    from prepare_terrain import reproject_boundary
    p = project("b")
    f = "data/multi.gpkg"
    k.write_gpkg(f, "empty_value", [], [], p.crs, schema=("Polygon", {"id": "str"}))
    write_config(p, {"project.excluded_layers": [f], "project.boundary": f})
    assert k.read_excluded_layers(p.cfg) is None
    excluded = box(650000, 250010, 650010, 250020)
    k.write_gpkg(f, "exclusion", [{"id": "A"}], [excluded], p.crs)
    for read_file in (k.read_boundary, k.read_excluded_layers, lambda c: reproject_boundary(c, f)):
        with pytest.raises(SystemExit) as error:
            read_file(p.cfg)
        assert error.value.code == 1 and "file|layer" in capsys.readouterr().err
    write_config(p, {"project.excluded_layers": [f+"|exclusion"]})
    assert k.read_excluded_layers(p.cfg).equals(excluded)


def test_empty_line_or_non_spatial_layer_is_not_a_polygon(project, capsys):
    p = project("b")
    for layer_name, geom_info, type_name in [("path_of", [], "LineString"), ("table_data", None, None)]:
        k.write_gpkg("data/empty.gpkg", layer_name, [], geom_info, p.crs, schema=(type_name, {"id": "str"}))
        write_config(p, {"project.excluded_layers": [f"data/empty.gpkg|{layer_name}"]})
        with pytest.raises(SystemExit) as error:
            k.read_excluded_layers(p.cfg)
        assert error.value.code == 1 and "polygon" in capsys.readouterr().err


@pytest.mark.parametrize("faulty", [
    None, Polygon(), Point(2, 3), LineString([(2, 3), (3, 4)]),
    Polygon([(0, 0), (5, 5), (5, 0), (0, 4)]),
], ids=["null", "empty_value", "point_item", "line", "self_intersecting"])
def test_bad_geometry_beside_a_valid_polygon_is_not_skipped(project, faulty, capsys):
    p = project("b")
    g = gpd.GeoDataFrame(geometry=[p.boundary, faulty], crs=p.crs)
    g.to_file("data/faulty.gpkg", layer="strip_zone", driver="GPKG")
    file_path = "data/faulty.gpkg|strip_zone"
    write_config(p, {"project.boundary": file_path, "project.excluded_layers": [file_path]})
    for read_file in (k.read_boundary, k.read_excluded_layers):
        with pytest.raises(SystemExit) as error:
            read_file(p.cfg)
        assert error.value.code == 1
        message = capsys.readouterr().err
        assert "polygon" in message and "faulty.gpkg" in message


@pytest.mark.parametrize("source", ["project.dem", "--reference"])
@pytest.mark.parametrize("field_name,value,error", [
    ("units", "ft", "elevation"),
    ("units", "cm", "elevation"),
    ("scales", 0.01, "scale"),
    ("offsets", 120.0, "offset"),
])
def test_not_directly_metres_fails(project, source, field_name, value, error, capsys):
    p = project("b", decisions={"dem_accepted": True})
    ref = source == "--reference"
    file_path = p.path_of.source_dem
    if ref:
        # The output work-dem.tif as an input would fail before the unit check.
        file_path = file_path.with_name("ref.tif")
        file_path.write_bytes(p.path_of.work_dem.read_bytes())
    with rasterio.open(file_path, "r+") as ds:
        setattr(ds, field_name, (value,))
    args = ["--reference", file_path] if ref else []
    assert run_it(p, "prepare_terrain", *args) == 1
    message = capsys.readouterr().err
    assert source in message and error in message
    assert not (p.path_of.report_dir / "01-prepare.json").exists()


@pytest.mark.parametrize("unit", [None, "m", "Meters", "metre"])
def test_direct_metres_accepted(project, unit):
    p = project("b", decisions={"dem_accepted": True})
    if unit:
        with rasterio.open(p.path_of.source_dem, "r+") as ds:
            ds.set_band_unit(1, unit)
    assert run_it(p, "prepare_terrain") == 0

@pytest.mark.parametrize("target", ["source.gpkg|other", "other.gpkg|PROTECTED", "other.gpkg"])
def test_reprojection_needs_a_separate_new_target(project, target):
    p = project("b", decisions={"dem_accepted": True})
    a, b = Path("data/source.gpkg"), Path("data/other.gpkg")
    k.write_gpkg(a, "boundary", [{"id": "H"}], [p.boundary], p.crs)
    k.write_gpkg(b, "protected", [{"id": "V"}], [p.boundary.buffer(-1)], p.crs)
    original = a.read_bytes(), b.read_bytes()
    write_config(p, {"project.boundary": "data/"+target})
    assert run_it(p, "prepare_terrain", "--boundary-source", str(a)) == 1
    assert (a.read_bytes(), b.read_bytes()) == original
    write_config(p, {"project.boundary": "data/other.gpkg|new"})
    assert run_it(p, "prepare_terrain", "--boundary-source", str(a)) == 0
    assert k.read_gpkg(b, "protected").id.tolist() == ["V"]
    assert k.read_gpkg(b, "new").id.tolist() == ["H1"]


def test_too_narrow_boundary_is_not_dropped(project, capsys):
    p = project("b", decisions={"dem_accepted": True})
    g = MultiPolygon([p.boundary, box(0, 0, .0003, 12)])
    gpd.GeoDataFrame(geometry=[g], crs=p.crs).to_file("data/narrow.gpkg", layer="h")
    write_config(p, {"project.boundary": "data/output.gpkg|h"})
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/narrow.gpkg|h") == 1
    assert "millimetres" in capsys.readouterr().err
    assert not Path("data/output.gpkg").exists()


def test_distorting_crs_and_empty_exclusion_are_reported(project, capsys):
    p = project("b", decisions={"dem_accepted": True})
    k.write_gpkg("data/none.gpkg", "empty_value", [], [], p.crs, schema=("Polygon", {"id": "str"}))
    write_config(p, {"project.excluded_layers": ["data/none.gpkg|empty_value"]})
    assert k.read_excluded_layers(p.cfg) is None
    assert "no excluded area" in capsys.readouterr().err
    write_config(p, {"project.crs": "EPSG:3857"})
    assert run_it(p, "prepare_terrain") == 1
    assert "Web Mercator" in capsys.readouterr().err
