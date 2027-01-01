"""Tests of `prepare_terrain.py` (step 01): acceptance tests, determinism and bad input."""
import json
from decimal import Decimal
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
import shapely
from affine import Affine
from shapely.geometry import MultiPolygon, Point, Polygon, box

import common as k
from conftest import write_decision, run_it, local_grid, write_config


def report(p):
    return json.loads((p.path_of.report_dir / "01-prepare.json").read_text(encoding="utf-8"))


def write_dem(p, z, crs=None):
    """Overwrite the source DEM (data/dem.tif) on the grid of the project."""
    k.Surface(z, p.surface.transform, crs or p.crs).write_grid(p.path_of.source_dem)


# --- Acceptance tests ----------------------------------------------------------------------

def test_b_surface_from_half_metre_cells(project):
    p = project("b", cell=0.5)
    code = run_it(p, "prepare_terrain")
    assert code == 3                       # no decisions.dem_accepted
    with rasterio.open(p.path_of.work_dem) as ds:
        assert ds.res == pytest.approx((1.0, 1.0))
        assert ds.crs.to_epsg() == 23700
    j = report(p)
    assert j["dem"]["work_cell_size_m"] == 1.0
    assert j["statistics"]["slope_mean_pct"] == pytest.approx(9.00, abs=0.05)
    assert j["coverage_share"] == 1.0
    # The slope raster gives the same inside the boundary.
    slope = k.Surface.open_raster(p.path_of.slope_raster)
    inside = k.rasterize_it(p.boundary, slope)
    assert float(np.nanmean(slope.z[inside])) == pytest.approx(9.00, abs=0.05)
    assert "dem_accepted" in j["todos"][0]


def test_referencing_raster_is_refused(project, capsys):
    from rasterio.shutil import copy

    p = project("b", cell=0.5)
    target = p.path_of.source_dem
    source = target.with_name("actual.tif")
    target.rename(source)
    # The extension stays tif even though the file holds only a descriptor.
    copy(str(source), str(target), driver="VRT")
    before = p.path_of.work_dem.read_bytes()
    assert run_it(p, "prepare_terrain") == 1
    assert "VRT" in capsys.readouterr().err
    assert p.path_of.work_dem.read_bytes() == before
    with pytest.raises(ValueError, match="VRT"):
        k.Surface.open_raster(target)


@pytest.mark.parametrize("symbolic", [True, False])
def test_mask_of_the_file_name_is_not_lost(project, symbolic):
    p = project("b")
    original = p.path_of.source_dem
    other = p.root_dir/"link.tif"
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"):
        with rasterio.open(original, "r+") as ds:
            m = np.ones(ds.shape, dtype=bool)
            m[2, 3] = False
            ds.write_mask(m)
    assert Path(str(original)+".msk").is_file()
    if symbolic:
        other.symlink_to(original.absolute())
    else:
        other.hardlink_to(original)
    with pytest.raises(ValueError, match="file link"):
        k.Surface.open_raster(other)


def test_both_kinds_of_gap_before_averaging(project):
    from prepare_terrain import source_mean

    p = project("b", cell=0.5)
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"):
        with rasterio.open(p.path_of.source_dem, "r+") as ds:
            ds.nodata = -9999
            z = ds.read(1)
            z[10:12, 10:12] = -9999
            ds.write(z, 1)
            m = np.ones(ds.shape, bool)
            m[10:12, 12:14] = False
            ds.write_mask(m)
    with rasterio.open(p.path_of.source_dem) as ds:
        tr = ds.transform @ ds.transform.translation(10, 10) @ ds.transform.scale(2)
        a = source_mean(ds, tr, (2, 3), ds.crs)
        assert np.isnan(a[0, :2]).all()
        assert a[0, 2] == pytest.approx(np.mean(z[10:12, 14:16], dtype=float))
    f = k.Surface.open_raster(p.path_of.source_dem)
    assert np.isnan(f.z[10:12, 10:14]).all()


def test_internal_mask_stays_and_external_is_refused(project):
    p = project("b")
    path_of = p.path_of.work_dem
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"):
        with rasterio.open(path_of, "r+") as ds:
            m = np.ones(ds.shape, dtype=bool)
            m[10:13, 10:13] = False
            ds.write_mask(m)
    f = k.Surface.open_raster(path_of)
    assert np.isnan(f.z[10:13, 10:13]).all()
    assert np.isfinite(f.z[13, 13])
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"):
        with rasterio.open(p.path_of.source_dem, "r+") as ds:
            ds.write_mask(m)
    assert Path(str(p.path_of.source_dem)+".msk").exists()
    with pytest.raises(ValueError, match="mask"):
        k.Surface.open_raster(p.path_of.source_dem)
    old = path_of.read_bytes()
    assert run_it(p, "prepare_terrain") == 1
    assert path_of.read_bytes() == old


def test_wgs84_dem_is_bad_input(project):
    p = project("b", cell=0.5)
    write_dem(p, p.surface.z, crs="EPSG:4326")
    assert run_it(p, "prepare_terrain") == 1
    assert not (p.path_of.report_dir / "01-prepare.json").exists()


def test_reference_half_percent_plane(project, capsys):
    p = project("b", cell=0.5)
    x, _ = local_grid(p)
    k.Surface(p.surface.z + 0.005 * x, p.surface.transform, p.crs).write_grid("data/ref.tif")
    code = run_it(p, "prepare_terrain", "--reference", "data/ref.tif")
    assert code == 3
    ref = report(p)["reference"]
    assert ref["flat_tilt_pct"] == pytest.approx(0.50, abs=0.02)
    assert ref["tilt_ok"] is False
    assert ref["excluded_count"] == 0
    assert any("tilt measured from the reference" in t for t in report(p)["todos"])
    assert "Decision needed" in capsys.readouterr().out


def test_reference_outlier_is_excluded(project):
    # A 2 m bump in the reference (for example a building): it does not distort the tilt.
    p = project("b", decisions={"dem_accepted": True})
    x, y = local_grid(p)
    bump = np.where((np.abs(x - 100) < 15) & (np.abs(y - 100) < 15), 2.0, 0.0)
    k.Surface(p.surface.z + 0.001 * y - bump, p.surface.transform, p.crs).write_grid("data/ref.tif")
    assert run_it(p, "prepare_terrain", "--reference", "data/ref.tif") == 0
    ref = report(p)["reference"]
    assert ref["excluded_count"] > 0
    assert ref["flat_tilt_pct"] == pytest.approx(0.10, abs=0.01)
    assert ref["flat_direction_deg"] == pytest.approx(180.0, abs=1.0)   # the DEM is higher to the south


def test_missing_row_spacing(project, capsys):
    p = project("b", config={"pattern.row_spacing_m": float("nan")}, decisions={"dem_accepted": True})
    assert run_it(p, "prepare_terrain") == 3
    j = report(p)
    assert "pattern.row_spacing_m" in j["missing_keys"]
    assert "pattern.row_spacing_m" in capsys.readouterr().out


# --- Further cases ----------------------------------------------------------------------

def test_accepted_dem_done_and_status(project):
    p = project("b", cell=0.5, decisions={"dem_accepted": "concept"})
    assert run_it(p, "prepare_terrain", "--quiet") == 0
    st = json.loads(p.path_of.status.read_text(encoding="utf-8"))["steps"]["01-prepare"]
    assert st["status"] == "done"
    assert st["open_decision"] is None
    assert st["decision_keys"] == ["dem_accepted"]
    j = report(p)
    assert j["config"]["dem.smoothing_sigma_m"]["rule"] == "T-9, M-23"
    assert j["noise_std_m"] < 0.01       # plane: smoothing changes almost nothing
    # The key of the optional step 08 does not stop step 01.
    assert j["missing_keys"] == []
    assert "tree_belt.tree_height_m" in j["missing_optional"]


def test_accepted_dem_with_reference_tilt_warns(project, capsys):
    # Acceptance answers the tilt question too (see the script header).
    p = project("b", decisions={"dem_accepted": True})
    x, _ = local_grid(p)
    k.Surface(p.surface.z + 0.005 * x, p.surface.transform, p.crs).write_grid("data/ref.tif")
    assert run_it(p, "prepare_terrain", "--reference", "data/ref.tif") == 0
    output = capsys.readouterr().out
    assert "Warning: The tilt measured from the reference is 0.500%" in output


def test_incomplete_dem_fails_coverage(project):
    p = project("b", decisions={"dem_accepted": True})
    x, y = local_grid(p)
    z = p.surface.z.copy()
    z[(np.abs(x) < 30) & (np.abs(y - 250) < 30)] = np.nan     # 60 × 60 m hole
    write_dem(p, z)
    assert run_it(p, "prepare_terrain") == 2
    j = report(p)
    assert j["coverage_share"] < 0.995
    assert j["conditions"]["coverage_share"] is False
    # In the hole the working DEM stays NaN too (smoothing does not fill it).
    dem = k.Surface.open_raster(p.path_of.work_dem)
    assert np.isnan(dem.z_xy(*k.level_coords(0.0, 250.0)))


def test_too_large_cell_is_bad_input(project):
    p = project("b", cell=2.0)
    assert run_it(p, "prepare_terrain") == 1


def test_missing_dem_is_bad_input(project):
    p = project("b")
    p.path_of.source_dem.unlink()
    assert run_it(p, "prepare_terrain") == 1


@pytest.mark.parametrize("target_name, link_kind, reference", [
    ("work_dem", "same", False),
    ("slope_raster", "symbolic", True),
    ("coverage_raster", "same", False),
    ("flow_raster", "hard", False),
    ("valley_distance_raster", "same", True),
])
def test_raster_does_not_overwrite_input(project, capsys, target_name, link_kind, reference):
    p = project("b")
    target = getattr(p.path_of, target_name)
    if not target.exists():
        p.surface.write_grid(target)
    source = Path("data/other-name.tif")
    if link_kind == "symbolic":
        source.symlink_to(target.absolute())
    elif link_kind == "hard":
        source.hardlink_to(target)
    else:
        source = target
    args = ["--reference", source] if reference else []
    if not reference:
        write_config(p, {"project.dem": str(source)})
    original = {f: f.read_bytes() for f in p.root_dir.rglob("*") if f.is_file()}
    assert run_it(p, "prepare_terrain", *args) == 1
    assert "would overwrite the input" in capsys.readouterr().err
    assert {f: f.read_bytes() for f in p.root_dir.rglob("*") if f.is_file()} == original


def test_determinism(project):
    p = project("a", cell=0.5, decisions={"dem_accepted": True})
    x, _ = local_grid(p)
    k.Surface(p.surface.z + 0.001 * x, p.surface.transform, p.crs).write_grid("data/ref.tif")

    def one_run():
        assert run_it(p, "prepare_terrain", "--reference", "data/ref.tif", "--quiet") == 0
        output = {}
        for path_of in (p.path_of.work_dem, p.path_of.slope_raster):
            with rasterio.open(path_of) as ds:
                output[path_of] = (ds.read(1).tobytes(), tuple(ds.transform))
        output["report"] = (p.path_of.report_dir / "01-prepare.json").read_bytes()
        return output

    assert one_run() == one_run()


# --- Boundary reprojection (--boundary-source) ------------------------------------------------------

def test_boundary_source_from_wgs84_geojson(project):
    """WGS84 GeoJSON with two touching parcels: the union of the two polygons goes to
    `project.boundary` in the project CRS, and the step runs with it."""
    p = project("b", decisions={"dem_accepted": True})
    left_side, right_side = k.level_geom(box(-239, 1, 0, 499)), k.level_geom(box(0, 1, 239, 499))
    gpd.GeoDataFrame({"title": ["A", "B"]}, geometry=[left_side, right_side], crs=p.crs) \
        .to_crs("EPSG:4326").to_file("data/parcels.geojson", driver="GeoJSON")
    write_config(p, {"project.boundary": "data/new-boundary.gpkg|boundary"})
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/parcels.geojson") == 0
    h = k.read_gpkg("data/new-boundary.gpkg", "boundary")
    assert h.crs.to_epsg() == 23700 and len(h) == 1
    assert h.geometry.iloc[0].geom_type == "Polygon"
    assert h.geometry.iloc[0].area == pytest.approx(p.boundary.area, rel=1e-4)
    assert h.geometry.iloc[0].symmetric_difference(p.boundary).area < 1.0
    j = report(p)
    assert j["boundary_preparation"]["source_polygon_count"] == 2
    assert j["boundary_preparation"]["target_crs"] == "EPSG:23700"
    operation = j["boundary_preparation"]["reprojection"]
    assert "HD72" in operation["operation"] and "ballpark" not in operation["operation"].lower()
    assert operation["accuracy_m"] is not None and operation["accuracy_m"] >= 0


def test_boundary_source_errors(project):
    p = project("b", decisions={"dem_accepted": True})
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/missing.geojson") == 1
    write_config(p, {"project.boundary": "data/boundary.geojson"})
    k.write_gpkg("data/source.gpkg", "h", [{"id": "H"}], [p.boundary], p.crs)
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/source.gpkg|h") == 1   # the target is not a GPKG


@pytest.mark.parametrize("crs", ["EPSG:4326", "EPSG:32634", "EPSG:23700"])
def test_three_parcels_utm34_with_own_dem(project, crs):
    """The shared 600 m edge has a vertex on the lower parcel only. One hole and two parts stay."""
    target = "EPSG:32634"
    p = project("b", config={"project.crs": target, "project.boundary": "data/new.gpkg|boundary"},
                decisions={"dem_accepted": True})
    z = 120.0 + 0.03 * np.indices((320, 820))[1]  # 3% slope towards the west
    k.Surface(z, Affine(1, 0, 499940, 0, -1, 5205430), target).write_grid(p.path_of.source_dem)
    x = 21.007892081
    hole = box(21.001, 47.0003, 21.002, 47.0007)
    edge = [(x, 47.001), (21, 47.001)]
    if crs == "EPSG:4326":
        # In the other two sources the straight line between the projected corners is the shared edge.
        edge.insert(1, ((21 + x) / 2, 47.001))
    lower = Polygon([(21, 47), (x, 47), *edge], [hole.exterior])
    upper = box(21, 47.001, x, 47.002)
    separate = box(x + 0.0004, 47, x + 0.0014, 47.001)
    df = gpd.GeoDataFrame(geometry=[lower, upper, separate], crs=4326)
    f = Path("data/parcels.geojson" if crs == "EPSG:4326" else "data/parcels.gpkg")
    df.to_crs(crs).to_file(f)
    original = f.read_bytes()
    assert run_it(p, "prepare_terrain", "--boundary-source", f) == 0
    assert f.read_bytes() == original
    j = report(p)
    a = j["boundary_preparation"]
    g = k.read_boundary(p.cfg)
    assert a["source_parts_count"] == 3 and a["saved"]
    assert a["parts_count"] == len(g.geoms) == 2
    assert a["holes_count"] == sum(len(s.interiors) for s in g.geoms) == 1
    assert a["reprojection"]["within_validity_area"]
    assert a["reprojection"]["definition"]
    # Calculation independent of PROJ. On the central meridian at 21° the northing is 0.9996
    # times the WGS84 meridian arc. The local scales at 47.001° are given in m per degree.
    point_item = [500000, 5205164.110]
    assert np.linalg.norm(shapely.get_coordinates(g) - point_item, axis=1).min() <= 0.5
    expected = 76024.157 * 111126.393 * (0.007892081 * 0.002 - 0.001 * 0.0004 + 0.001 * 0.001)
    assert a["area_m2"] == pytest.approx(g.area, abs=0.000051)  # four decimals in the report
    assert g.area == pytest.approx(expected, rel=0.001)
    assert j["coverage_share"] == 1.0
    assert j["statistics"]["slope_mean_pct"] == pytest.approx(3, abs=0.01)
    assert j["dem"]["boundary_cells_count"] == k.rasterize_it(g, k.Surface.open_raster(p.path_of.work_dem)).sum()
    assert all(g.contains(Point(*xy)) for xy in [(500300, 5205200), (500300, 5205320),
                                                 (500650, 5205200)])
    assert not g.contains(Point(500100, 5205220))  # the real inner hole


@pytest.mark.parametrize("error", ["axis_swap", "out_of", "hole", "datum", "dem", "reference"])
def test_wrong_place_or_source_writes_nothing(project, error, capsys):
    p = project("b", decisions={"dem_accepted": True})
    write_config(p, {"project.boundary": "data/boundary.gpkg|new"})
    crs, g = p.crs, p.boundary
    args = []
    if error == "axis_swap":
        crs, g = "EPSG:4326", box(47, 19, 47.001, 19.001)
    elif error == "out_of":
        g = box(651000, 250100, 651100, 250200)
    elif error == "hole":
        g = p.boundary.buffer(100).difference(p.boundary.buffer(10))
    elif error == "datum":
        crs, g = "+proj=longlat +ellps=clrk66 +type=crs", box(19, 47, 19.001, 47.001)
    elif error == "dem":
        write_dem(p, p.surface.z, crs="EPSG:4326")
    else:
        args = ["--reference", "data/missing.tif"]
    gpd.GeoDataFrame(geometry=[g], crs=crs).to_file("data/source.gpkg", layer="h")

    def files_list():
        return {f: f.read_bytes() for f in p.root_dir.rglob("*") if f.is_file()}

    original = files_list()
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/source.gpkg|h", *args) == 1
    message = capsys.readouterr().err
    if error in ("axis_swap", "out_of", "hole"):
        assert "DEM extent" in message
    if error == "axis_swap":
        assert "area of use" in message
    if error == "datum":
        assert "approximate" in message
    assert files_list() == original


@pytest.mark.parametrize("overhang, expected_code", [(1.3, 0), (20, 2)])
def test_partial_dem_threshold_decides(project, overhang, expected_code):
    p = project("b", config={"project.boundary": "data/new.gpkg|boundary"},
                decisions={"dem_accepted": True})
    g = k.level_geom(box(-230, 10, 240 + overhang, 490))
    k.write_gpkg("data/source.gpkg", "h", [{"id": 1}], [g], p.crs)
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/source.gpkg") == expected_code
    j = report(p)
    assert 0 < j["coverage_share"] < 1
    assert j["boundary_preparation"]["saved"] == Path("data/new.gpkg").exists() == (expected_code == 0)


def test_import_can_be_rerun_after_decision(project):
    p = project("b", config={"project.boundary": "data/new.gpkg|boundary"})
    args = ["prepare_terrain", "--boundary-source", "data/boundary.gpkg"]
    assert run_it(p, *args) == 3
    assert not Path("data/new.gpkg").exists()
    write_decision(p, "dem_accepted", True)
    assert run_it(p, *args) == 0
    assert k.read_boundary(p.cfg).equals(p.boundary)


@pytest.mark.parametrize("overlaps", [False, True])
def test_multipart_record_and_overlap(project, overlaps, capsys):
    p = project("b", config={"project.boundary": "data/new.gpkg|boundary"},
                decisions={"dem_accepted": True})
    a, b = [k.level_geom(box(x, 10, x + 50, 60)) for x in (0, 25 if overlaps else 75)]
    geometries = [a, b] if overlaps else [MultiPolygon([a, b])]
    gpd.GeoDataFrame(geometry=geometries, crs=p.crs).to_file("data/source.gpkg", layer="h")
    assert run_it(p, "prepare_terrain", "--boundary-source", "data/source.gpkg", "--quiet") == 0
    message = capsys.readouterr().err
    assert "2 polygons" in message and ("overlap each other" in message) == overlaps
    a = report(p)["boundary_preparation"]
    assert a["source_polygon_count"] == len(geometries) and a["source_parts_count"] == 2
    assert a["source_area_sum_m2"] == 5000
    assert a["area_m2"] == (3750 if overlaps else 5000)


@pytest.mark.parametrize("mask_arr", [False, True])
def test_partial_source_coverage_in_window(tmp_path, mask_arr):
    from prepare_terrain import source_mean

    path_of = tmp_path/"partial_mask.tif"
    tr = Affine(.49993, 0, 600000, 0, -.49985, 200000)
    z = (100+np.arange(18*28).reshape(18, 28)/16.).astype(float)
    z[12, 24], z[13, 24] = -9999, np.nan
    valid = np.isfinite(z) & (z != -9999)
    m = np.ones_like(valid)
    if mask_arr:
        m[14, 24] = False
        valid &= m
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"):
        with rasterio.open(path_of, "w", driver="GTiff", width=28, height=18, count=1, dtype="float64",
                           transform=tr, crs="EPSG:23700", nodata=-9999) as f:
            f.write(z, 1)
            if mask_arr:
                f.write_mask(m)
    target = Affine(1.1, 0, 600010.3, 0, -1.1, 199994.7)
    with rasterio.open(path_of) as f:
        a, b = source_mean(f, target, (5, 5), f.crs, with_coverage=True)
    # Rectangle intersection, independent of the GDAL averaging.
    items = [(box(*(tr @ (j, i+1)), *(tr @ (j+1, i))), z[i, j]) for i, j in zip(*np.nonzero(valid))]
    for i, j in np.ndindex(a.shape):
        g = box(*(target @ (j, i+1)), *(target @ (j+1, i)))
        cell_area = [(g.intersection(k).area, v) for k, v in items if k.intersects(g)]
        s = sum(x for x, _ in cell_area)
        assert b[i, j] == pytest.approx(s/g.area, abs=1.e-8)
        if s:
            assert a[i, j] == pytest.approx(sum(x*v for x, v in cell_area)/s, abs=1.e-8)
        else:
            assert np.isnan(a[i, j])
    assert 0 < b[1, 1] < 1
    assert 0 < b[3, 3] < 1
    assert b[-1, -1] == 0


@pytest.mark.parametrize("ny,nx,dy,dx,phase_y,phase_x,mask_arr", [
    (17, 17, .25, .25, 0., 0., False),
    (17, 17, .25, .25, .41, .123, True),
    (17, 17, .1, .1, 0., 0., False),
    (41, 53, .33, .20, .61, 1.32, True),
    (49, 29, .49985, .49993, 2.73, 7.11, True),
    (17, 8193, .25, .25, .5, .625, True),
    (8193, 17, .25, .25, .625, .5, True),
    (2, 3, .05, .05, .8, .5, True),
])
def test_source_edge_on_full_working_grid(tmp_path, ny, nx, dy, dx, phase_y, phase_x, mask_arr):
    """Extending the target grid on the far side must not shift the source edge either."""
    from prepare_terrain import source_mean

    file_path = tmp_path/"breadth.tif"
    tr = Affine(dx, 0., 302555.123, 0., -dy, 5731427.)
    target = Affine(1., 0., tr.c-phase_x, 0., -1., tr.f+phase_y)
    shape_hw = (int(np.ceil(ny*dy+phase_y))+20, int(np.ceil(nx*dx+phase_x))+20)
    z = 20. + np.arange(ny*nx).reshape(ny, nx) / 1024.
    valid = np.ones(z.shape, dtype=bool)
    if mask_arr:
        z[::4, -1] = -9999.
        z[-1, ::6] = np.nan
        valid[-1, 1::3] = False
        valid[1::4, 0] = False
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"):
        with rasterio.open(file_path, "w", driver="GTiff", width=nx, height=ny, count=1,
                           dtype="float64", transform=tr, crs="EPSG:32632", nodata=-9999.) as f:
            f.write(z, 1)
            if mask_arr:
                f.write_mask(valid)
    with rasterio.open(file_path) as f:
        avg, ratio = source_mean(f, target, shape_hw, f.crs, with_coverage=True)
        smooth_mask = source_mean(f, target, shape_hw, f.crs)
    assert np.array_equal(smooth_mask, avg, equal_nan=True)

    # The product of the overlaps measured on the two axes gives the common area.
    # On a long grid, measure in the edge and middle strips.
    def section_cut(n, step, offset, size_val):
        place = np.arange(size_val) if size_val < 200 else np.unique(np.r_[
            0:8, size_val//2-1:size_val//2+2, size_val-28:size_val])
        left_side = np.arange(n)*step + offset
        length = np.minimum(left_side+step, place[:, None]+1.) - np.maximum(left_side, place[:, None])
        return place, np.maximum(length, 0.)

    i, sy = section_cut(ny, dy, target.f-tr.f, shape_hw[0])
    j, sx = section_cut(nx, dx, tr.c-target.c, shape_hw[1])
    good = valid & np.isfinite(z) & (z != -9999.)
    area_val = sy @ good @ sx.T
    total_sum = sy @ np.where(good, z, 0.) @ sx.T
    expected = np.divide(total_sum, area_val, where=area_val > 0, out=np.full_like(total_sum, np.nan))
    assert np.allclose(ratio[np.ix_(i, j)], area_val, rtol=0, atol=1e-8)
    assert np.allclose(avg[np.ix_(i, j)], expected, rtol=0, atol=1e-8, equal_nan=True)
    assert ratio.sum() == pytest.approx(good.sum()*dx*dy, abs=1.e-6)


@pytest.mark.parametrize("vertical", [False, True])
@pytest.mark.parametrize("intrusion", [0., .0001, -.0001])
def test_cutout_edge_intersecting_or_touching(tmp_path, vertical, intrusion):
    """The common edge of the full file and the cut window has to be measured in the same place."""
    from prepare_terrain import source_mean

    path_of = tmp_path/"cutout.tif"
    tr = Affine(.1, 0., 302555.123, 0., -.1, 5731427.)
    separation = 1.1 - intrusion
    target = Affine(1., 0., tr.c + (0 if vertical else separation), 0., -1., tr.f - (separation if vertical else 0))
    shape_hw, size_val = ((251, 17), (26, 1)) if vertical else ((17, 251), (1, 26))
    with rasterio.open(path_of, "w", driver="GTiff", width=shape_hw[1], height=shape_hw[0], count=1,
                       dtype="float64", transform=tr, crs="EPSG:32632") as f:
        f.write(np.full(shape_hw, 100.), 1)
    with rasterio.open(path_of) as f:
        z, a = source_mean(f, target, size_val, f.crs, with_coverage=True)
        assert np.array_equal(z, source_mean(f, target, size_val, f.crs), equal_nan=True)
    assert a.flat[24] == pytest.approx(max(intrusion, 0.), abs=1e-9)
    assert np.array_equal(np.isfinite(z), a > 0)
    assert np.isfinite(z.flat[24]) == (intrusion > 0.)


@pytest.mark.parametrize("crs,a,b,cell", [
    ("EPSG:32632", 302555.123, 5731427., 1),
    ("EPSG:23700", 600000.123, 200000., 2),
    ("EPSG:32632", 302555.123, 5731427., 5),
    ("EPSG:23700", 600000.123, 200000., 10),
])
@pytest.mark.parametrize("side", ["east", "west", "south", "north"])
@pytest.mark.parametrize("inner", [False, True])
def test_edge_within_one_float_step(crs, a, b, cell, side, inner):
    """A bare touch, right next to it a real strip and a gap, with the mask too."""
    from prepare_terrain import source_mean

    tr = Affine(.2, 0., a, 0., -.2, b)
    z = np.full((137, 251), 100., dtype="float32")
    vertical = side in ("south", "north")
    finish_end = side in ("east", "south")
    rows = z if vertical else z.T
    boundary = len(rows) if finish_end else 0
    if inner:
        boundary = 91 if finish_end else 31
        rows[slice(boundary, None) if finish_end else slice(boundary)] = -9999.
    rows[boundary-1 if finish_end else boundary] = 125.
    # The first or last edge of the target cell falls exactly on the examined boundary.
    breadth = Decimal(str(-b if vertical else a)) + boundary*Decimal("0.2")
    starts = float(breadth-(2 if finish_end else 1)*cell)
    place = 2 if finish_end else 0
    ij = (place, 0) if vertical else (0, place)
    with rasterio.io.MemoryFile() as mem:
        with mem.open(driver="GTiff", width=z.shape[1], height=z.shape[0], count=1,
                      dtype="float32", transform=tr, crs=crs, nodata=-9999.) as f:
            f.write(z, 1)
        with mem.open() as f:
            for p in (starts, np.nextafter(starts, -np.inf), np.nextafter(starts, np.inf)):
                target = Affine(cell, 0., a+7 if vertical else p, 0., -cell, -p if vertical else b-5)
                avg, ratio = source_mean(f, target, (3, 3), f.crs, with_coverage=True)
                smooth_mask = source_mean(f, target, (3, 3), f.crs)
                assert np.array_equal(smooth_mask, avg, equal_nan=True)
                assert np.array_equal(np.isfinite(avg), ratio > 0)
                separation = Decimal(str(p)) - breadth
                length = -separation-2*cell if finish_end else separation+cell
                if length > 0:
                    assert ratio[ij] == pytest.approx(float(length/cell), rel=1.e-12, abs=0.)
                    assert avg[ij] == pytest.approx(125., abs=1.e-10)
                else:
                    assert ratio[ij] == 0. and np.isnan(avg[ij])


def test_decimal_offset_at_internal_mask_edge():
    """The nominal 2.2 m and the slightly larger target start passed after an addition."""
    from prepare_terrain import source_mean

    tr = Affine(.2, 0., 302555.123, 0., -.2, 5731427.)
    z = np.full((137, 251), 100., dtype="float32")
    valid = np.ones(z.shape, dtype=bool)
    valid[11:27, 23:31] = False
    z[:, 31] = 123.
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"), rasterio.io.MemoryFile() as mem:
        with mem.open(driver="GTiff", width=251, height=137, count=1,
                      dtype="float32", transform=tr, crs="EPSG:32632") as f:
            f.write(z, 1)
            f.write_mask(valid)
        with mem.open() as f:
            for x, expected in [(302557.323, 0.), (tr.c+2.2, 3.e-11)]:
                # The cutout starts at source row 17. Row 27 is already outside the mask.
                target = Affine(1., 0., x, 0., -1., 5731423.6)
                avg, ratio = source_mean(f, target, (23, 26), f.crs, with_coverage=True)
                assert np.allclose(ratio[:2, 3], expected, rtol=1.e-12, atol=0.)
                assert np.allclose(avg[:2, 3], 123. if expected else np.nan, equal_nan=True)


def test_share_in_tiny_corner():
    from prepare_terrain import share

    tr = Affine(.2, 0., 302555.123, 0., -.2, 5731427.)
    weight = np.full((137, 251), .25)
    boundaries = rasterio.transform.array_bounds(*weight.shape, tr)
    x, y = np.nextafter(302605.323, -np.inf), np.nextafter(5731399.6, np.inf)
    target = Affine(1., 0., x, 0., -1., y)
    ratio = share(weight, boundaries, target, (2, 2), "EPSG:32632",
                      src_transform=tr, src_crs="EPSG:32632")
    dx = Decimal("302605.323")-Decimal(str(x))
    dy = Decimal(str(y))-Decimal("5731399.6")
    assert ratio[0, 0] == pytest.approx(float(dx*dy/4), rel=1.e-12, abs=0.)
    assert np.count_nonzero(ratio) == 1


@pytest.mark.parametrize("a,b,d,p", [
    (500000.1, 5500024.1, .1, 17),
    (500000.1, 5500024.1, .03, 16),
    (500000.1, 5500024.1, .05, 15),
    (744000.1, 303580.1, .05, 17),
])
def test_working_grid_after_cutting_two_rows_and_columns(a, b, d, p):
    """Leaving out whole source cells outside the buffer must not shift the working grid."""
    from prepare_terrain import work_grid

    def point_item(i, j):
        return (float(Decimal(str(a))+i*Decimal(str(d))),
                float(Decimal(str(b))-j*Decimal(str(d))))

    boundary = (*point_item(p, p+40), *point_item(p+40, p))
    for first in (0, 2):
        source_bounds = (*point_item(first, 88), *point_item(86, first))
        tr, shape_hw = work_grid(source_bounds, (d, d), boundary, float(6*Decimal(str(d))), 2*d)
        assert (tr.c, tr.f) == point_item(p-6, p-6)
        assert shape_hw == (26, 26)


@pytest.mark.parametrize("cell,shape_hw", [(.1, (22, 24)), (.2, (11, 12))])
def test_working_grid_buffer_clipped_to_source(cell, shape_hw):
    """The computed south boundary is 5500021.899999999. The source is exactly 22 rows."""
    from prepare_terrain import work_grid

    tr = Affine(.1, 0., 500000.1, 0., -.1, 5500024.1)
    source = rasterio.transform.array_bounds(22, 24, tr)
    parcel = (500000.7, 5500023.1, 500001.1, 5500023.5)
    target, size_val = work_grid(source, (.1, .1), parcel, 100., cell)
    assert (target.c, target.f) == (tr.c, tr.f)
    assert size_val == shape_hw
    # If the parcel itself reaches beyond the source, it still has to be covered.
    excess = (parcel[0], 5500021.86, 500002.54, parcel[3])
    _, size_val = work_grid(source, (.1, .1), excess, 100., cell)
    assert size_val == (shape_hw[0]+1, shape_hw[1]+1)


@pytest.mark.parametrize("hole", [False, True])
def test_full_coverage_on_same_utm_cells(hole):
    from prepare_terrain import coverage_grid, source_mean

    tr = Affine(.1, 0., 500000.1, 0., -.1, 5500024.1)
    target = Affine(.1, 0., 499999.8, 0., -.1, 5500024.4)
    z = np.full((22, 24), 114.2)
    if hole:
        z[7:12, 8:13] = np.nan
    with rasterio.io.MemoryFile() as mem:
        with mem.open(driver="GTiff", width=24, height=22, count=1, dtype="float64",
                      transform=tr, crs="EPSG:32633", nodata=np.nan) as f:
            f.write(z, 1)
        with mem.open() as f:
            _, covered = source_mean(f, target, (20, 20), f.crs, with_coverage=True)
    expected = np.isfinite(z[:17, :17]).astype(float)
    assert np.array_equal(covered[3:, 3:], expected)
    assert np.array_equal(coverage_grid(covered[3:, 3:], 1.), coverage_grid(expected, 1.))


@pytest.mark.parametrize("cell,x,y,weight,expected", [
    (.5, 500000.1, 5500024.100000001, 1., 1.-2.e-9),
    (1., 500000.1, 5500024.100000001, 1., 1.-1.e-9),
    (2., 500000.1, 5500024.100000001, 1., 1.),
    # The common corner of two 5·10⁻¹⁰ wide gaps is subtracted only once.
    (2., 500000.099999999, 5500024.100000001, 1., 1.),
    (.5, 500000.1, 5500023.100000001, .5, 1.-1.e-9),
    (1., 500000.1, 5500023.100000001, .5, 1.),
])
def test_full_coverage_at_tolerance_limit(cell, x, y, weight, expected):
    """A gap of exactly 10⁻⁹ is still partial, a smaller gap is already full coverage."""
    from prepare_terrain import share

    tr = Affine(.1, 0., 500000.1, 0., -.1, 5500024.1)
    info = np.ones((64, 64))
    info[:10] = weight
    target = Affine(cell, 0., x, 0., -cell, y)
    boundaries = rasterio.transform.array_bounds(*info.shape, tr)
    ratio = share(info, boundaries, target, (2, 2), "EPSG:32633",
                      src_transform=tr, src_crs="EPSG:32633")
    assert ratio[0, 0] == expected


def test_covered_working_cell_can_be_incomplete(project):
    p = project("b", cell=.5, decisions={"dem_accepted": True})
    z = p.surface.z.copy()
    z[::2, ::2] = np.nan
    write_dem(p, z)
    assert run_it(p, "prepare_terrain") == 2
    j = report(p)
    assert j["coverage_share"] == 1.
    assert j["source_coverage"]["empty_count"] == 0
    assert j["source_coverage"]["valid_fraction"] == pytest.approx(.75)
    assert j["source_coverage"]["missing_m2"] == pytest.approx(j["source_coverage"]["area_m2"]*.25)
    assert not j["conditions"]["coverage_share"]


def test_smoothing_unit_weight_and_open_hole():
    from prepare_terrain import normalized_gauss
    z = np.full((13, 13), np.nan)
    z[6, 5:8] = [100., 100., 110.]
    m = normalized_gauss(z, 1.)
    g = np.exp(-.5)
    assert m[6, 6] == pytest.approx(100. + 10*g/(1 + 2*g), abs=1e-12)
    assert np.array_equal(np.isfinite(m), np.isfinite(z))
    assert np.array_equal(normalized_gauss(z, 0.), z, equal_nan=True)


def test_two_incomplete_squares_do_not_count_in_tilt(project):
    from prepare_terrain import compare_reference
    p = project("b")
    tr = Affine(1., 0., k.LEVEL_E0, 0., -1., k.LEVEL_N0+100)
    boundary = box(k.LEVEL_E0, k.LEVEL_N0, k.LEVEL_E0+100, k.LEVEL_N0+100)
    z = np.full((100, 100), 122.)
    ref = z.copy()
    ref[:10, :10] = np.nan
    ref[5, 5] = 180.
    z[11, 21] = 125.
    w = np.ones_like(z)
    w[11, 21] = .01
    path_of = Path("data/ref.tif")
    k.Surface(ref, tr, p.crs).write_grid(path_of)
    j = compare_reference(p.cfg, path_of, z, tr, p.crs, boundary, w)
    assert j["work_incomplete_count"] == j["reference_incomplete_count"] == 1
    assert (j["cells_count"], j["incomplete_count"], j["excluded_count"]) == (98, 2, 0)
    assert j["flat_tilt_pct"] == pytest.approx(0., abs=1.e-9)


def test_single_row_gives_no_plane_reference_tilt():
    from prepare_terrain import _fit
    with pytest.raises(SystemExit) as h:
        _fit(np.arange(20.), np.zeros(20), np.ones(20), False)
    assert h.value.code == k.CODE_BAD_INPUT


def test_buffer_with_empty_and_partial_outer_cell():
    from prepare_terrain import buffer_coverage
    z = np.ones((15, 15))
    b = np.zeros(z.shape, bool)
    b[7, 7] = True
    z[5, 7], z[9, 8] = .75, 0.
    q = buffer_coverage(z, b, 2., 6., 2.)
    assert q["examined_outer_count"] == 28
    assert q["outer_coverage"]["missing_m2"] == 5.
    assert q["outer_coverage"]["partial_count"] == q["outer_coverage"]["empty_count"] == 1
    assert q["first_incomplete_middle_m"] == 4.
    assert q["first_empty_middle_m"] == pytest.approx(2*np.sqrt(5))
    assert q["first_off_grid_middle_m"] == 16.
    assert q["smoothing_incomplete_count"] == 1
    assert 0 < q["smoothing_min_source"] < 1


def test_buffer_without_outer_room_or_empty_area():
    from prepare_terrain import buffer_coverage
    z = np.ones((9, 9))
    k = buffer_coverage(z, z > 0, .5, 0., .5)
    assert k["outer_coverage"] is None and k["first_incomplete_middle_m"] is None
    assert k["first_off_grid_middle_m"] == .5
    assert k["smoothing_incomplete_count"] == 80
    empty_value = buffer_coverage(z*0, z > 0, .5, 1., 0.)
    assert empty_value["smoothing_min_source"] is None and empty_value["smoothing_valid_count"] == 0
    with pytest.raises(ValueError):
        buffer_coverage(z, z < 0, .5, 1., 0.)


def test_buffer_warning_about_open_outer_strip(project):
    p = project("b", config={"dem.buffer_m": 1000.})
    run_it(p, "prepare_terrain")
    j = report(p)
    strip_zone = j["buffer_coverage_share"]
    assert "real_buffer_m" in j["dem"] and strip_zone["requested_m"] > 0
    assert strip_zone["first_off_grid_middle_m"] <= strip_zone["requested_m"]
    assert any("edge of the working grid" in v for v in j["warning"])


def test_coverage_codes_with_last_low_weight_cell():
    from prepare_terrain import coverage_grid
    z = np.ones((29, 32))
    z[3, 4] = 0
    z[4, 6] = .99999
    a = coverage_grid(z, 2.)
    assert a[3, 4] == 0 and a[4, 6] == 1
    assert a[12, 14] == 2 and a[13, 14] == 3 and a[14, 14] == 4
    assert a[15, 7] == 2 and a[15, 8] == 3 and a[15, 9] == 4
    b = coverage_grid(z, 0.)
    assert b[3, 3] == 3 and b[2, 2] == 4
    assert b[0, 0] == 3 and b[3, 4] == 0
    assert (coverage_grid(np.ones((2, 3)), 3.) == 2).all()


def test_requested_buffer_full_denominator_and_size_limit():
    from prepare_terrain import buffer_coverage
    ratio = np.ones((4, 4))
    b = np.zeros_like(ratio, dtype=bool)
    b[0, 0] = True
    ratio[0, 1] = .25
    s = buffer_coverage(ratio, b, .5, 1., 0.)
    assert (s["requested_outer_count"], s["examined_outer_count"], s["off_grid_count"]) == (12, 5, 7)
    assert s["requested_outer_coverage"]["missing_m2"] == 7.75*.25
    assert s["requested_outer_coverage"]["valid_fraction"] == pytest.approx(4.25/12)
    s = buffer_coverage(ratio, b, .5, 0., 0.)
    assert s["requested_outer_count"] == s["off_grid_count"] == 0 and s["requested_outer_coverage"] is None
    s = buffer_coverage(ratio, b, .5, 1e6, 2.)
    assert s["requested_outer_count"] is None and s["requested_outer_coverage"] is None
    assert s["examined_outer_count"] == 15
    for cell, separation, sigma in [(0,0,0), (1,-1,0), (1,np.inf,0), (1,2,-1)]:
        with pytest.raises(ValueError):
            buffer_coverage(ratio, b, cell, separation, sigma)


def test_coverage_grid_repeat_and_change(project):
    import project_status
    p = project("b")
    assert k.read_coverage(p.cfg, p.surface) is None
    assert run_it(p, "prepare_terrain") == 3
    dem = k.Surface.open_raster(p.path_of.work_dem)
    f = k.read_coverage(p.cfg, dem)
    assert f.transform == dem.transform and f.crs == dem.crs
    assert np.array_equal(f.z > 0, np.isfinite(dem.z))
    assert str(p.path_of.coverage_raster) in report(p)["output_files"]
    def expect_faulty():
        with pytest.raises(SystemExit) as error:
            k.read_coverage(p.cfg, dem)
        assert error.value.code == 1
        q = project_status.check(p.cfg)[0]
        assert "coverage grid" in str(q)

    trace_path = k.grid_fingerprint(p.path_of)
    f.write_grid(p.path_of.coverage_raster, np.zeros_like(dem.z))
    expect_faulty()
    p.path_of.coverage_raster.unlink()
    expect_faulty()
    assert run_it(p, "prepare_terrain") == 3
    assert k.grid_fingerprint(p.path_of) == trace_path
    dem.write_grid(p.path_of.work_dem, dem.z + .1)
    expect_faulty()


def test_incomplete_neighbourhood_without_elevation_gap(project, monkeypatch):
    import prepare_terrain as e
    p = project("b")
    measure_it = e.buffer_coverage

    def only_neighbour(*args, **kw):
        strip_zone, code = measure_it(*args, **kw)
        code.fill(4)
        i, j = np.argwhere(args[1])[0]
        code[i,j] = 3
        strip_zone["coverage_codes_inside"] = [0, 0, 0, 1, int(args[1].sum())-1]
        strip_zone["smoothing_incomplete_count"] = 0
        return strip_zone, code

    monkeypatch.setattr(e, "buffer_coverage", only_neighbour)
    assert run_it(p, "prepare_terrain") == 3
    assert any("checked for slope (0–3): 1." in s and "0 have partial coverage" in s
               and "Another 0 have full coverage" in s for s in report(p)["warning"])
