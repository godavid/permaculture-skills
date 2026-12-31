"""Offline tests for fetch_terrain.py. All data is synthetic; the network is blocked.

Run from the repository root:
uv run --no-project --with pytest==9.2.0 --with numpy==2.6.0 --with pyogrio==0.13.0 \
  --with pyproj==3.8.0 --with rasterio==1.5.2 --with shapely==2.2.0 \
  pytest skills/keyline-design/tests
"""

import importlib.util
import io
import json
import socket
from pathlib import Path

import numpy as np
import pyogrio.raw
import pytest
import rasterio
import shapely
from rasterio.crs import CRS
from rasterio.transform import from_origin

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "fetch_terrain.py"
spec = importlib.util.spec_from_file_location("fetch_terrain", SCRIPT)
ft = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ft)

# A made-up square of about 200 m in the middle of the US, so every branch has a source.
LON, LAT = -99.0, 39.0
SQUARE = shapely.box(LON - 0.0012, LAT - 0.0009, LON + 0.0012, LAT + 0.0009)
UTM = CRS.from_epsg(32614)


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("a test tried to use the network")

    monkeypatch.setattr(socket.socket, "connect", refuse)


def geojson(path, geometry):
    path.write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {}, "geometry": shapely.geometry.mapping(geometry)}]}))
    return path


def piece(area_wgs84=SQUARE, cell=1.0, value=100.0, margin=300, crs=UTM, offset=0.0):
    bounds = ft.project(area_wgs84, crs).buffer(margin).bounds
    transform, width, height = ft.make_grid(bounds, cell, (offset, offset))
    return np.full((height, width), value, "float32"), transform, crs


def fake_source(monkeypatch, *pieces, error=None):
    def pieces_for(source_id, *args):
        if error:
            raise error
        return iter(pieces)

    monkeypatch.setattr(ft, "pieces_for", pieces_for)


# --- boundary reading --------------------------------------------------------

def test_reads_geojson(tmp_path):
    boundary = ft.read_boundary(geojson(tmp_path / "site.geojson", SQUARE))
    assert boundary.equals_exact(SQUARE, 1e-9) or boundary.symmetric_difference(SQUARE).area < 1e-12


def test_reads_kml_polygon_with_heights(tmp_path):
    ring = " ".join(f"{x},{y},12" for x, y in SQUARE.exterior.coords)
    path = tmp_path / "site.kml"
    path.write_text('<?xml version="1.0"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document><Placemark>'
                    f"<Polygon><outerBoundaryIs><LinearRing><coordinates>{ring}</coordinates></LinearRing>"
                    "</outerBoundaryIs></Polygon></Placemark></Document></kml>")
    boundary = ft.read_boundary(path)
    assert not boundary.has_z
    assert boundary.area == pytest.approx(SQUARE.area)


def test_reads_projected_geopackage(tmp_path):
    projected = ft.project(SQUARE, UTM)
    path = tmp_path / "site.gpkg"
    pyogrio.raw.write(path, np.array([shapely.to_wkb(projected)], dtype=object), field_data=[], fields=[],
                      layer="field", driver="GPKG", crs="EPSG:32614", geometry_type="Polygon")
    assert ft.read_boundary(path).centroid.x == pytest.approx(LON, abs=1e-6)


def test_closed_line_counts_as_a_drawn_outline(tmp_path):
    line = shapely.LineString(SQUARE.exterior.coords)
    assert ft.read_boundary(geojson(tmp_path / "a.geojson", line)).area == pytest.approx(SQUARE.area)


@pytest.mark.parametrize("name, content, message", [
    ("missing.geojson", None, "not found"),
    ("site.shp", "x", "unsupported boundary format"),
    ("broken.geojson", "{not json", "cannot read"),
])
def test_boundary_file_errors_say_what_to_do(tmp_path, name, content, message):
    if content is not None:
        (tmp_path / name).write_text(content)
    with pytest.raises(ft.TerrainError, match=message) as error:
        ft.read_boundary(tmp_path / name)
    assert "Next step" in error.value.next_step


def test_rejects_points_and_projected_coordinates_without_crs(tmp_path):
    with pytest.raises(ft.TerrainError, match="no polygon"):
        ft.read_boundary(geojson(tmp_path / "p.geojson", shapely.Point(LON, LAT)))
    with pytest.raises(ft.TerrainError, match="not longitude/latitude"):
        ft.read_boundary(geojson(tmp_path / "m.geojson", shapely.box(500000, 4000000, 500100, 4000100)))


# --- CRS and sources ---------------------------------------------------------

def test_utm_zone():
    assert ft.utm_crs(-99.0, 39.0) == "EPSG:32614"
    assert ft.utm_crs(36.8, -1.2) == "EPSG:32737"
    assert ft.utm_crs(180.0, 10.0) == "EPSG:32601"
    with pytest.raises(ft.TerrainError):
        ft.utm_crs(0, 85)


def test_keeps_a_metric_source_crs_and_replaces_others():
    assert ft.choose_crs("EPSG:28992", 5.8, 52.0).to_epsg() == 28992
    assert ft.choose_crs("EPSG:4326", 5.8, 52.0).to_epsg() == 32631
    assert ft.choose_crs("EPSG:2227", -121.0, 37.0).to_epsg() == 32610  # US survey feet


def test_covering_sources_are_ordered_best_first():
    assert ft.covering_sources(SQUARE) == ["usgs-3dep-1m", "copernicus-glo30"]
    assert ft.covering_sources(shapely.box(5.8, 52.0, 5.81, 52.01)) == ["nl-ahn", "copernicus-glo30"]
    assert ft.covering_sources(shapely.box(36.8, -1.3, 36.81, -1.29)) == ["copernicus-glo30"]


def test_glo30_tile_names_in_all_hemispheres():
    names = [url.rsplit("/", 1)[1] for url in ft.glo30_urls((-0.001, -1.001, 0.001, -0.999))]
    assert names == [f"Copernicus_DSM_COG_10_{tile}_DEM.tif" for tile in
                     ("S02_00_W001_00", "S02_00_E000_00", "S01_00_W001_00", "S01_00_E000_00")]


def test_wcs_urls_are_snapped_and_split():
    source = ft.SOURCES["nl-ahn"]
    urls = ft.wcs_urls(source, (190000.2, 450000.2, 192500.1, 450100.1))
    assert [u.split("&subset=")[1:] for u in urls] == [
        ["x(190000.0,192000.0)", "y(450000.0,450100.5)"],
        ["x(192000.0,192500.5)", "y(450000.0,450100.5)"]]
    with pytest.raises(ft.NoData):
        ft.wcs_urls(source, (0, 0, 10, 10))


# --- clipping and mosaic -----------------------------------------------------

def test_clips_to_boundary_plus_buffer_on_the_source_grid():
    data, transform, crs = piece(offset=0.25)
    data[:] = np.arange(data.size, dtype="float32").reshape(data.shape)
    dem = ft.build_dem([(data, transform, crs)], "usgs-3dep-1m", SQUARE, 50)
    grid = dem["transform"]
    assert dem["crs"] == UTM and grid.a == 1 and grid.e == -1 and grid.b == grid.d == 0
    col, row = round(grid.c - transform.c), round(transform.f - grid.f)
    height, width = dem["data"].shape
    original = data[row:row + height, col:col + width]
    valid = np.isfinite(dem["data"])
    assert np.array_equal(dem["data"][valid], original[valid])  # not resampled
    property_shape = ft.project(SQUARE, UTM)
    assert valid.sum() == pytest.approx(property_shape.buffer(50).area, rel=0.03)
    assert not valid[0, 0]  # the grid corner is outside the rounded buffer
    assert dem["valid_fraction"] == 1.0


def test_first_piece_wins_and_later_ones_fill_holes():
    new, old = piece(value=10), piece(value=20)
    new[0][:, : new[0].shape[1] // 2] = np.nan
    values = ft.build_dem([new, old], "usgs-3dep-1m", SQUARE, 20)["data"]
    assert set(np.unique(values[np.isfinite(values)])) == {10, 20}


def test_geographic_source_is_reprojected_at_its_own_cell():
    data = np.full((60, 60), 5.0, "float32")
    transform = from_origin(LON - 0.0083, LAT + 0.0083, 1 / 3600, 1 / 3600)
    dem = ft.build_dem([(data, transform, CRS.from_epsg(4326))], "copernicus-glo30", SQUARE, 100)
    assert dem["crs"].to_epsg() == 32614
    assert dem["cell_m"] == dem["native_cell_m"] == 30
    assert ft.terrain_info("copernicus-glo30", dem, 100)["usable_for"] == "sketch"


def test_a_coarser_file_is_never_reported_as_fine():
    dem = ft.build_dem([piece(cell=10)], "usgs-3dep-1m", SQUARE, 50)
    assert dem["native_cell_m"] == dem["cell_m"] == 10
    assert ft.terrain_info("usgs-3dep-1m", dem, 50)["usable_for"] == "sketch"


def test_empty_data_is_no_data():
    with pytest.raises(ft.NoData):
        ft.build_dem([piece(value=np.nan)], "usgs-3dep-1m", SQUARE, 50)
    with pytest.raises(ft.NoData):
        ft.build_dem([], "usgs-3dep-1m", SQUARE, 50)


def test_too_large_grid_is_refused():
    with pytest.raises(ft.TerrainError, match="too large"):
        ft.make_grid((0, 0, 20000, 20000), 1)


@pytest.mark.parametrize("cell, model, expected", [
    (0.5, "DTM", "rows"), (1.0, "DTM", "rows"), (1.01, "DTM", "sketch"),
    (30, "DSM", "sketch"), (1.0, "DSM", "sketch"),
])
def test_usable_for(cell, model, expected):
    assert ft.usable_for(cell, model) == expected


# --- the command and its exit codes ------------------------------------------

def run(tmp_path, *extra):
    site = geojson(tmp_path / "site.geojson", SQUARE)
    return ft.main(["--boundary", str(site), "--out", str(tmp_path / "out"), *extra])


def test_writes_the_three_files_and_exits_0(tmp_path, monkeypatch):
    fake_source(monkeypatch, piece())
    assert run(tmp_path) == 0
    out = tmp_path / "out"
    assert sorted(p.name for p in out.iterdir()) == ["boundary.gpkg", "dem.tif", "terrain.json"]
    info = json.loads((out / "terrain.json").read_text("utf-8"))
    assert info["source_id"] == "usgs-3dep-1m" and info["usable_for"] == "rows"
    assert info["native_cell_m"] == 1 and info["licence"] and info["attribution"]
    with rasterio.open(out / "dem.tif") as dem:
        assert dem.count == 1 and dem.dtypes[0] == "float32" and dem.nodata == -9999
        assert dem.crs.to_epsg() == 32614 and dem.res == (1.0, 1.0)
    meta = pyogrio.raw.read(out / "boundary.gpkg", layer="boundary")[0]
    assert meta["crs"] == "EPSG:32614"


def test_coarse_data_exits_3_and_says_what_next(tmp_path, monkeypatch, capsys):
    fake_source(monkeypatch, piece(cell=30, margin=600))
    assert run(tmp_path, "--source", "copernicus-glo30") == 3
    printed = capsys.readouterr().out
    assert "SKETCH ONLY" in printed and "drone" in printed and "SURFACE model" in printed


def test_server_failure_exits_1_without_falling_back(tmp_path, monkeypatch, capsys):
    fake_source(monkeypatch, error=ft.ServerError("host answered HTTP 429"))
    assert run(tmp_path) == 1
    printed = capsys.readouterr().err
    assert "429" in printed and "Retry later" in printed and "--source copernicus-glo30" in printed
    assert "trying copernicus-glo30" not in printed
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("answer", ["nothing", "holes"])
def test_auto_goes_on_when_a_source_lacks_data(tmp_path, monkeypatch, answer):
    def pieces_for(source_id, *args):
        if source_id == "copernicus-glo30":
            return iter([piece(cell=30, margin=600)])
        if answer == "nothing":
            raise ft.NoData("no tile")
        half = piece()
        half[0][:, : half[0].shape[1] // 2] = np.nan
        return iter([half])

    monkeypatch.setattr(ft, "pieces_for", pieces_for)
    assert run(tmp_path) == 3
    assert json.loads((tmp_path / "out" / "terrain.json").read_text())["source_id"] == "copernicus-glo30"


def test_no_data_anywhere_and_wrong_source_exit_1(tmp_path, monkeypatch, capsys):
    fake_source(monkeypatch, error=ft.NoData("nothing"))
    assert run(tmp_path) == 1
    assert "no source has data" in capsys.readouterr().err
    assert run(tmp_path, "--source", "nl-ahn") == 1
    assert "does not cover" in capsys.readouterr().err


def test_list_needs_no_out_and_usage_errors_exit_1(tmp_path, capsys):
    site = geojson(tmp_path / "site.geojson", SQUARE)
    assert ft.main(["--boundary", str(site), "--list"]) == 0
    assert "usgs-3dep-1m" in capsys.readouterr().out
    for arguments in (["--boundary", str(site)], ["--boundary", str(site), "--out", "x", "--buffer-m", "-1"]):
        with pytest.raises(SystemExit) as stop:
            ft.main(arguments)
        assert stop.value.code == 1


# --- network guards ----------------------------------------------------------

def test_only_https():
    for url in ("http://example.org/a.tif", "file:///etc/passwd", "ftp://example.org/a"):
        with pytest.raises(ft.TerrainError, match="not https"):
            ft.http_get(url)


def test_download_cap(monkeypatch):
    class Response(io.BytesIO):
        status, headers = 200, {}

    class Opener:
        def open(self, request, timeout):
            assert timeout and request.get_header("User-agent") == ft.USER_AGENT
            return Response(b"x" * 2000)

    monkeypatch.setattr(ft.urllib.request, "build_opener", lambda *handlers: Opener())
    monkeypatch.setattr(ft, "MAX_DOWNLOAD", 1000)
    monkeypatch.setattr(ft, "_downloaded", 0)
    with pytest.raises(ft.TerrainError, match="download limit"):
        ft.http_get("https://example.org/a")


def test_remote_geotiff_window_is_read_through_ranges(monkeypatch):
    data, transform, crs = piece()
    with rasterio.MemoryFile() as memory:
        with memory.open(driver="GTiff", height=data.shape[0], width=data.shape[1], count=1,
                         dtype="float32", crs=crs, transform=transform, tiled=True,
                         blockxsize=256, blockysize=256) as dst:
            dst.write(data, 1)
        content = bytes(memory.read())

    def http_get(url, byte_range=None):
        first, last = byte_range
        return content[first:last + 1], {"Content-Range": f"bytes {first}-{last}/{len(content)}"}

    monkeypatch.setattr(ft, "http_get", http_get)
    monkeypatch.setattr(ft, "CHUNK", 4096)
    bounds = SQUARE.bounds
    window, window_transform, window_crs = ft.read_cog("https://example.org/t.tif", bounds, ft.WGS84)
    assert window_crs == crs and window.size < data.size
    assert window_transform.a == 1 and np.all(window == 100)

    def fails_after_header(url, byte_range=None):
        if byte_range[0]:
            raise ft.ServerError("connection lost")
        return http_get(url, byte_range)

    monkeypatch.setattr(ft, "http_get", fails_after_header)
    with pytest.raises(ft.TerrainError, match="connection lost"):
        ft.read_cog("https://example.org/t.tif", bounds, ft.WGS84)


@pytest.mark.parametrize("name, content", [
    ("a.geojson", "<OGRVRTDataSource><OGRVRTLayer name='x'/></OGRVRTDataSource>"),
    ("a.kml", "<OGRVRTDataSource></OGRVRTDataSource>"),
    ("a.gpkg", "<OGRVRTDataSource></OGRVRTDataSource>"),
])
def test_rejects_a_disguised_virtual_dataset_before_gdal_opens_it(tmp_path, monkeypatch, name, content):
    (tmp_path / name).write_text(content)
    monkeypatch.setattr(ft.pyogrio, "list_layers", lambda path: pytest.fail("GDAL opened the file"))
    with pytest.raises(ft.TerrainError, match="does not match"):
        ft.read_boundary(tmp_path / name)


def test_never_overwrites_the_boundary_file(tmp_path, capsys):
    site = tmp_path / "boundary.gpkg"
    site.write_bytes(b"keep me")
    assert ft.main(["--boundary", str(site), "--out", str(tmp_path)]) == 1
    assert "overwrite" in capsys.readouterr().err
    assert site.read_bytes() == b"keep me"


def test_an_oversized_service_raster_is_not_read(monkeypatch):
    with rasterio.MemoryFile() as memory:
        with memory.open(driver="GTiff", height=5000, width=5000, count=1, dtype="float32",
                         crs="EPSG:28992", transform=from_origin(190000, 450000, 0.5, 0.5),
                         sparse_ok=True, tiled=True):
            pass
        content = bytes(memory.read())
    monkeypatch.setattr(ft, "http_get", lambda url: (content, {}))
    with pytest.raises(ft.ServerError, match="larger raster"):
        list(ft.wcs_pieces(ft.SOURCES["nl-ahn"], (190000, 450000, 190100, 450100)))


def test_a_truncated_download_is_retried(monkeypatch):
    class Response(io.BytesIO):
        status, headers, length = 200, {}, 7  # 7 bytes never arrive

    attempts = []

    class Opener:
        def open(self, request, timeout):
            attempts.append(1)
            return Response(b"abc")

    monkeypatch.setattr(ft.urllib.request, "build_opener", lambda *handlers: Opener())
    monkeypatch.setattr(ft.time, "sleep", lambda seconds: None)
    with pytest.raises(ft.ServerError, match="cannot reach"):
        ft.http_get("https://example.org/a")
    assert len(attempts) == 3


def test_a_size_error_is_not_presented_as_a_server_problem(tmp_path, monkeypatch, capsys):
    fake_source(monkeypatch, error=ft.TerrainError("property is too large", ft.SIZE_STEP))
    assert run(tmp_path) == 1
    printed = capsys.readouterr().err
    assert "split the boundary" in printed and "Retry" not in printed


def test_a_buffer_across_the_antimeridian_is_refused():
    with pytest.raises(ft.TerrainError, match="antimeridian"):
        ft.pieces_for("copernicus-glo30", shapely.box(179.998, -17.001, 179.9995, -17.0), 500,
                      179.999, -17.0005)
