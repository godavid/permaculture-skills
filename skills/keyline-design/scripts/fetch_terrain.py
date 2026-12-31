#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "numpy==2.5.5",
#     "pyogrio==0.13.0",
#     "pyproj==3.8.0",
#     "rasterio==1.5.2",
#     "shapely==2.2.0",
# ]
# ///
"""Fetch a terrain model for a property boundary.

Writes dem.tif, boundary.gpkg and terrain.json under --out.
Exit codes: 0 = good enough for tree rows (native cell 1 m or finer),
3 = sketch only (coarser data), 1 = error.

The data providers receive the bounding box of the property (plus buffer).
Nothing else about the user is sent.
"""

from __future__ import annotations

import argparse
import datetime
import http.client
import io
import json
import math
import os
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pyogrio
import pyogrio.raw
import rasterio
import shapely
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.features import geometry_mask
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform_bounds
from rasterio.windows import Window, from_bounds

USER_AGENT = "keyline-design-fetch-terrain/0.1"
TIMEOUT_S = 60  # per socket operation
DEADLINE_S = 600  # per request
MAX_DOWNLOAD = 600 * 1024 * 1024  # bytes per run
MAX_CELLS = 64_000_000  # output grid
MAX_BOUNDARY_BYTES = 20 * 1024 * 1024
MIN_VALID = 0.8  # share of the property with data before "auto" accepts a source
CHUNK = 512 * 1024
NODATA = -9999.0
ROWS_MAX_CELL_M = 1.0
WGS84 = "EPSG:4326"
EXIT_ROWS, EXIT_ERROR, EXIT_SKETCH = 0, 1, 3

NEXT_STEP = (
    "Next step: get a bare-earth terrain model (DTM) with cells of 1 m or finer from the "
    "national or regional survey portal (see references/terrain-sources.md), or commission "
    "a drone flight."
)
BOUNDARY_STEP = "Next step: export the boundary as a polygon in GeoJSON, KML or GeoPackage."
SIZE_STEP = "Next step: reduce --buffer-m or split the boundary into smaller parts."
# How a boundary file must begin. GDAL picks its driver from the content, so a file named
# .geojson could otherwise be a virtual dataset that reads other files or web addresses.
SIGNATURES = {
    ".geojson": rb"(?:\xef\xbb\xbf)?\s*\{",
    ".json": rb"(?:\xef\xbb\xbf)?\s*\{",
    ".kml": rb"(?:\xef\xbb\xbf)?\s*(?:<\?xml[^>]*>\s*)?(?:<!--.*?-->\s*)*<(?:\w+:)?kml[\s>]",
    ".gpkg": rb"SQLite format 3\x00",
}
OUTPUTS = ("dem.tif", "boundary.gpkg", "terrain.json")

# Coverage boxes are (west, south, east, north) in degrees. They only pre-select a source;
# the downloaded data decides whether the property is really covered.
SOURCES = {
    "usgs-3dep-1m": {
        "name": "USGS 3D Elevation Program, 1 m DEM",
        "url": "https://www.usgs.gov/3d-elevation-program",
        "licence": "Public domain (U.S. Geological Survey)",
        "licence_url": "https://www.usgs.gov/faqs/what-are-terms-uselicensing-map-services-and-data-national-map",
        "attribution": "Map services and data available from U.S. Geological Survey, National Geospatial Program.",
        "native_cell_m": 1.0,
        "model": "DTM",
        "vertical_datum": "NAVD88 (other local datums may apply outside the conterminous US)",
        "survey_date": None,
        "coverage": [(-125.0, 24.0, -66.9, 49.5), (-170.0, 51.0, -129.0, 72.0),
                     (-161.0, 18.8, -154.7, 22.4), (-68.0, 17.5, -64.5, 18.7)],
        "notes": [],
    },
    "nl-ahn": {
        "name": "Actueel Hoogtebestand Nederland (AHN), 0.5 m DTM",
        "url": "https://www.ahn.nl/open-data",
        "licence": "CC0 1.0",
        "licence_url": "http://creativecommons.org/publicdomain/zero/1.0/deed.nl",
        "attribution": "AHN, via PDOK (CC0, attribution not required).",
        "native_cell_m": 0.5,
        "model": "DTM",
        "vertical_datum": "NAP (EPSG:5709)",
        "survey_date": "2020/2022 (AHN4, as described by the PDOK service)",
        "coverage": [(3.2, 50.7, 7.3, 53.6)],
        "notes": ["Water and buildings are holes (nodata) in this terrain model."],
        "wcs": "https://service.pdok.nl/rws/ahn/wcs/v1_0?SERVICE=WCS&VERSION=2.0.1"
               "&REQUEST=GetCoverage&COVERAGEID=dtm_05m&FORMAT=image/tiff",
        "crs": "EPSG:28992",
        "axes": ("x", "y"),
        "envelope": (10000, 306250, 280000, 618750),
        "max_pixels": 4000,
    },
    "copernicus-glo30": {
        "name": "Copernicus DEM GLO-30 Public (surface model)",
        "url": "https://registry.opendata.aws/copernicus-dem/",
        "licence": "Licence for Copernicus DEM GLO-30 (free for the general public)",
        "licence_url": "https://documentation.dataspace.copernicus.eu/APIs/SentinelHub/Data/DEM/resources/license/License-COPDEM-30.pdf",
        "attribution": (
            "produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space "
            "GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved. "
            "The organisations in charge of the Copernicus programme by law or by delegation do not incur "
            "any liability for any use of the Copernicus WorldDEM-30."
        ),
        "native_cell_m": 30.0,
        "model": "DSM",
        "vertical_datum": "EGM2008 (EPSG:3855)",
        "survey_date": "2011/2015 (TanDEM-X; gaps filled from older models)",
        "coverage": [(-180.0, -90.0, 180.0, 90.0)],
        "notes": ["SURFACE model, not terrain: heights include trees and buildings."],
    },
}

_downloaded = 0


class TerrainError(Exception):
    def __init__(self, message, next_step=NEXT_STEP, status=None):
        super().__init__(message)
        self.next_step = next_step
        self.status = status


class NoData(TerrainError):
    """The source has nothing here; "auto" goes on to the next one."""


class ServerError(TerrainError):
    """The network or a provider failed; trying again later may work."""


# --- network -----------------------------------------------------------------

def require_https(url):
    if urllib.parse.urlsplit(url).scheme != "https":
        raise TerrainError("refused a download that is not https")


class _HttpsRedirects(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        require_https(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def http_get(url, byte_range=None):
    """Return (body, headers). https only, size-capped, with timeouts and two retries."""
    global _downloaded
    require_https(url)
    host = urllib.parse.urlsplit(url).hostname
    headers = {"User-Agent": USER_AGENT}
    if byte_range:
        headers["Range"] = "bytes=%d-%d" % byte_range
    opener = urllib.request.build_opener(_HttpsRedirects)
    for attempt in range(3):
        started = time.monotonic()
        try:
            with opener.open(urllib.request.Request(url, headers=headers), timeout=TIMEOUT_S) as response:
                if byte_range and response.status != 206:
                    raise ServerError(f"{host} ignored a range request")
                parts = []
                while part := response.read1(64 * 1024):  # returns early, so the deadline holds
                    _downloaded += len(part)
                    if _downloaded > MAX_DOWNLOAD:
                        raise TerrainError(
                            "download limit reached", SIZE_STEP)
                    if time.monotonic() - started > DEADLINE_S:
                        raise ServerError(f"download from {host} took too long")
                    parts.append(part)
                if getattr(response, "length", None):  # closed before Content-Length
                    raise http.client.IncompleteRead(b"")
                return b"".join(parts), response.headers
        except urllib.error.HTTPError as error:
            if error.code not in (429, 500, 502, 503, 504) or attempt == 2:
                # server text is untrusted: no markup or control characters, kept short
                detail = re.sub(r"<[^>]*>", " ", error.read(600).decode("ascii", "replace"))
                detail = " ".join("".join(c for c in detail if c.isprintable() or c.isspace()).split())[:200]
                raise ServerError(f"{host} answered HTTP {error.code}: {detail}",
                                  status=error.code) from None
        except (urllib.error.URLError, OSError, http.client.HTTPException) as error:
            if attempt == 2:
                raise ServerError(f"cannot reach {host}: {error}") from None
        time.sleep(5 * (attempt + 1))


class RangeFile(io.RawIOBase):
    """A read-only remote file for GDAL, so that only the needed part of a large GeoTIFF is loaded."""

    def __init__(self, url, shared):
        self.url, self.shared, self.pos = url, shared, 0
        if "size" not in shared:
            body, headers = http_get(url, (0, CHUNK - 1))
            shared.update(size=int(headers["Content-Range"].rsplit("/", 1)[1]),
                          chunks={0: body}, errors=[])

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        base = {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.shared["size"]}[whence]
        self.pos = base + offset
        return self.pos

    def read(self, size=-1):
        end = self.shared["size"] if size < 0 else min(self.pos + size, self.shared["size"])
        out = bytearray()
        while self.pos < end:
            index = self.pos // CHUNK
            chunk = self.shared["chunks"].get(index)
            if chunk is None:
                last = min((index + 1) * CHUNK, self.shared["size"]) - 1
                try:
                    chunk = self.shared["chunks"][index] = http_get(self.url, (index * CHUNK, last))[0]
                except TerrainError as error:
                    self.shared["errors"].append(error)  # GDAL would hide the exception
                    raise
            start = self.pos - index * CHUNK
            part = chunk[start:start + end - self.pos]
            if not part:
                break
            out += part
            self.pos += len(part)
        return bytes(out)


# --- boundary and CRS --------------------------------------------------------

def read_boundary(path):
    """Return the property as a (Multi)Polygon in WGS 84 longitude/latitude."""
    path = Path(path)

    def fail(reason):
        raise TerrainError(f"{reason}: {path.name}", BOUNDARY_STEP)

    if not path.is_file():
        fail("boundary file not found")
    if path.suffix.lower() not in SIGNATURES:
        fail("unsupported boundary format")
    if path.stat().st_size > MAX_BOUNDARY_BYTES:
        fail("boundary file is larger than 20 MB")
    with path.open("rb") as file:
        if not re.match(SIGNATURES[path.suffix.lower()], file.read(4096), re.DOTALL):
            fail("the file content does not match its extension")
    polygons = []
    try:
        layers = [str(name) for name, _ in pyogrio.list_layers(path)]
        for layer in ["boundary"] if "boundary" in layers else layers:
            meta, _, wkb, _ = pyogrio.raw.read(path, layer=layer, columns=[])
            if wkb is None:
                continue
            geometries = [shapely.force_2d(g) for g in shapely.from_wkb(wkb) if g is not None]
            to_wgs84 = Transformer.from_crs(meta["crs"] or WGS84, WGS84, always_xy=True)
            for geometry in shapely.get_parts(geometries):
                if geometry.geom_type == "LineString" and geometry.is_closed and len(geometry.coords) > 3:
                    geometry = shapely.Polygon(geometry.coords)  # a drawn outline
                if geometry.geom_type in ("Polygon", "MultiPolygon"):
                    geometry = shapely.transform(geometry, to_wgs84.transform, interleaved=False)
                    polygons.append(shapely.make_valid(geometry))
    except TerrainError:
        raise
    except Exception as error:  # untrusted file: any parser failure is the same answer
        fail(f"cannot read the boundary ({type(error).__name__})")
    parts = [p for p in shapely.get_parts(shapely.get_parts(polygons))
             if p.geom_type == "Polygon" and p.area > 0]
    if not parts:
        fail("no polygon in the boundary file")
    boundary = shapely.union_all(parts)
    west, south, east, north = boundary.bounds
    if not (-180 <= west <= east <= 180 and -90 <= south <= north <= 90):
        fail("coordinates are not longitude/latitude (set the file's coordinate system)")
    if east - west > 2 or north - south > 2:
        fail("boundary spans more than 2 degrees (too large, or it crosses the antimeridian)")
    return boundary


def utm_crs(lon, lat):
    if not -80 <= lat <= 84:
        raise TerrainError("latitude is outside the UTM zones (80 S to 84 N)")
    zone = int((lon + 180) // 6) % 60 + 1
    return f"EPSG:{(32600 if lat >= 0 else 32700) + zone}"


def choose_crs(source_crs, lon, lat):
    """Keep a source CRS that is projected in metres, otherwise use the UTM zone."""
    crs = CRS.from_user_input(source_crs)
    if crs.is_projected and abs(crs.linear_units_factor[1] - 1.0) < 1e-9:
        return crs
    return CRS.from_user_input(utm_crs(lon, lat))


def project(geometry, crs, source_crs=WGS84):
    transformer = Transformer.from_crs(source_crs, str(crs), always_xy=True)
    return shapely.transform(geometry, transformer.transform, interleaved=False)


def covering_sources(boundary):
    return [sid for sid, source in SOURCES.items()
            if any(shapely.box(*box).intersects(boundary) for box in source["coverage"])]


# --- sources -----------------------------------------------------------------
# A "piece" is (float32 array with NaN for nodata, affine transform, CRS).

def clean(data, nodata):
    data = data.astype("float32")
    bad = ~np.isfinite(data) | (np.abs(data) > 1e5)
    if nodata is not None:
        bad |= data == np.float32(nodata)
    data[bad] = np.nan
    return data


def read_window(src, bounds, bounds_crs):
    """Read the part of an open raster that covers bounds (plus two cells)."""
    if src.crs is None or src.transform.b or src.transform.d or src.transform.e >= 0:
        raise TerrainError("downloaded raster is not a north-up georeferenced grid")
    box = transform_bounds(bounds_crs, src.crs, *bounds, densify_pts=21)
    wanted = from_bounds(*box, transform=src.transform)
    col0, row0 = max(0, math.floor(wanted.col_off) - 2), max(0, math.floor(wanted.row_off) - 2)
    col1 = min(src.width, math.ceil(wanted.col_off + wanted.width) + 2)
    row1 = min(src.height, math.ceil(wanted.row_off + wanted.height) + 2)
    if col1 <= col0 or row1 <= row0:
        raise NoData("tile does not touch the property")
    if (col1 - col0) * (row1 - row0) > MAX_CELLS:
        raise TerrainError("property is too large", SIZE_STEP)
    window = Window(col0, row0, col1 - col0, row1 - row0)
    return clean(src.read(1, window=window), src.nodata), src.window_transform(window), src.crs


def read_cog(url, bounds, bounds_crs):
    shared = {}
    RangeFile(url, shared)  # fails here with a readable HTTP error

    def opener(path, mode="rb"):
        if path != url:
            raise FileNotFoundError(path)  # GDAL probes for side files
        return RangeFile(url, shared)

    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"), \
                rasterio.open(url, driver="GTiff", opener=opener) as src:
            piece = read_window(src, bounds, bounds_crs)
    except rasterio.errors.RasterioError as error:
        if shared["errors"]:
            raise shared["errors"][0] from None
        raise ServerError(f"cannot read the downloaded raster ({type(error).__name__})") from None
    if shared["errors"]:
        raise shared["errors"][0]
    return piece


def wcs_urls(source, bounds):
    """GetCoverage URLs for bounds in the service's CRS, snapped to its grid and split to its size limit."""
    cell = source["native_cell_m"]
    west, south, east, north = source["envelope"]
    x0 = max(west, math.floor(bounds[0] / cell) * cell)
    y0 = max(south, math.floor(bounds[1] / cell) * cell)
    x1 = min(east, math.ceil(bounds[2] / cell) * cell)
    y1 = min(north, math.ceil(bounds[3] / cell) * cell)
    if x1 <= x0 or y1 <= y0:
        raise NoData("property is outside the service area")
    step = source["max_pixels"] * cell
    ax, ay = source["axes"]
    return [f"{source['wcs']}&subset={ax}({x},{min(x + step, x1)})&subset={ay}({y},{min(y + step, y1)})"
            for x in np.arange(x0, x1, step).tolist() for y in np.arange(y0, y1, step).tolist()]


def wcs_pieces(source, bounds):
    limit = source["max_pixels"] + 2
    for url in wcs_urls(source, bounds):
        body, _ = http_get(url)
        if body[:4] not in (b"II*\0", b"MM\0*", b"II+\0", b"MM\0+"):
            raise ServerError(f"{urllib.parse.urlsplit(url).hostname} did not return a GeoTIFF")
        try:
            with MemoryFile(body) as memory, memory.open(driver="GTiff") as src:
                # a tiny sparse file can declare a huge raster: check before reading it
                if src.width > limit or src.height > limit:
                    raise ServerError("the service returned a larger raster than was asked for")
                if src.crs is None or src.transform.b or src.transform.d or src.transform.e >= 0:
                    raise ServerError("downloaded raster is not a north-up georeferenced grid")
                yield clean(src.read(1), src.nodata), src.transform, src.crs
        except rasterio.errors.RasterioError as error:
            raise ServerError(f"cannot read the downloaded raster ({type(error).__name__})") from None


def usgs_pieces(bounds, lon, lat):
    """1 m tiles for bounds in WGS 84, newest first (UTM zone of the property first among equals)."""
    query = urllib.parse.urlencode({
        "datasets": "Digital Elevation Model (DEM) 1 meter",
        "bbox": ",".join(f"{v:.6f}" for v in bounds),
        "prodFormats": "GeoTIFF", "max": 100,
    })
    body, _ = http_get(f"https://tnmaccess.nationalmap.gov/api/v1/products?{query}")
    try:
        answer = json.loads(body)
        items = [(str(i["publicationDate"]), str(i["downloadURL"])) for i in answer["items"]]
        total = int(answer["total"])
    except (ValueError, KeyError, TypeError):
        raise ServerError("the USGS catalogue returned an unexpected answer") from None
    if total > len(items):
        raise TerrainError("too many USGS tiles", SIZE_STEP)
    items = [i for i in items if i[1].startswith("https://prd-tnm.s3.amazonaws.com/")]
    if not items:
        raise NoData("USGS has no 1 m tile here")
    zone = f"/USGS_1M_{int(utm_crs(lon, lat)[-2:])}_"
    for _, url in sorted(items, key=lambda i: (i[0], zone in i[1]), reverse=True):
        try:
            yield read_cog(url, bounds, WGS84)
        except NoData:
            continue


def glo30_urls(bounds):
    west, south, east, north = bounds
    for lat in range(math.floor(south), math.floor(north) + 1):
        for lon in range(math.floor(west), math.floor(east) + 1):
            name = (f"Copernicus_DSM_COG_10_{'N' if lat >= 0 else 'S'}{abs(lat):02d}_00_"
                    f"{'E' if lon >= 0 else 'W'}{abs((lon + 180) % 360 - 180):03d}_00_DEM")
            yield f"https://copernicus-dem-30m.s3.amazonaws.com/{name}/{name}.tif"


def glo30_pieces(bounds):
    for url in glo30_urls(bounds):
        try:
            yield read_cog(url, bounds, WGS84)
        except NoData:
            continue
        except ServerError as error:
            if error.status != 404:  # no tile over open sea
                raise


def pieces_for(source_id, area_wgs84, buffer_m, lon, lat):
    """Yield pieces that cover the buffered property."""
    source = SOURCES[source_id]
    metric = utm_crs(lon, lat)
    buffered = project(area_wgs84, metric).buffer(buffer_m)
    if source_id in ("usgs-3dep-1m", "copernicus-glo30"):
        # pad by about two coarse cells so that resampling has neighbours at the edge
        bounds = project(shapely.box(*buffered.buffer(60).bounds), WGS84, metric).bounds
        if bounds[2] - bounds[0] > 3:  # wrapped around: would ask for hundreds of tiles
            raise TerrainError("the property and its buffer cross the antimeridian",
                               "Next step: split the boundary at 180 degrees or reduce --buffer-m.")
        return usgs_pieces(bounds, lon, lat) if source_id == "usgs-3dep-1m" else glo30_pieces(bounds)
    native = project(buffered, source["crs"], metric)
    return wcs_pieces(source, native.bounds)


# --- mosaic, clip, write -----------------------------------------------------

def make_grid(bounds, cell, origin=(0.0, 0.0)):
    """North-up square-cell grid around bounds, aligned to origin."""
    left = origin[0] + math.floor((bounds[0] - origin[0]) / cell) * cell
    top = origin[1] + math.ceil((bounds[3] - origin[1]) / cell) * cell
    width = math.ceil((bounds[2] - left) / cell)
    height = math.ceil((top - bounds[1]) / cell)
    if width * height > MAX_CELLS:
        raise TerrainError("property is too large", SIZE_STEP)
    return from_origin(left, top, cell, cell), width, height


def build_dem(pieces, source_id, boundary, buffer_m):
    """Mosaic pieces (first one wins), clip to boundary + buffer. Returns a dict describing the DEM."""
    lon, lat = boundary.centroid.x, boundary.centroid.y
    native_cell = SOURCES[source_id]["native_cell_m"]
    dem = None
    for data, transform, src_crs in pieces:
        if src_crs.is_projected:
            # never claim finer data than the file holds
            native_cell = max(native_cell, abs(transform.a), abs(transform.e))
        if dem is None:
            crs = choose_crs(src_crs, lon, lat)
            keep = crs == src_crs
            cell = native_cell
            property_shape = project(boundary, crs)
            area = property_shape.buffer(buffer_m)
            grid, width, height = make_grid(area.bounds, cell, (transform.c, transform.f) if keep else (0, 0))
            dem = np.full((height, width), np.nan, "float32")
            inside = geometry_mask([area], dem.shape, grid, invert=True, all_touched=True)
        offsets = ((transform.c - grid.c) / cell, (transform.f - grid.f) / cell)
        aligned = (src_crs == crs and abs(transform.a - cell) < 1e-6
                   and all(abs(o - round(o)) < 1e-3 for o in offsets))
        layer = np.full(dem.shape, np.nan, "float32")
        reproject(data, layer, src_transform=transform, src_crs=src_crs, src_nodata=np.nan,
                  dst_transform=grid, dst_crs=crs, dst_nodata=np.nan,
                  resampling=Resampling.nearest if aligned else Resampling.bilinear)
        dem = np.where(np.isnan(dem), layer, dem)
        if not np.isnan(dem[inside]).any():
            break  # no holes left, older tiles are not needed
    if dem is None:
        raise NoData("no data here")
    dem[~inside] = np.nan
    on_property = geometry_mask([property_shape], dem.shape, grid, invert=True, all_touched=True)
    valid = float(np.isfinite(dem[on_property]).mean())
    if valid == 0:
        raise NoData("no data on the property")
    return {"data": dem, "transform": grid, "crs": crs, "boundary": property_shape,
            "native_cell_m": native_cell, "cell_m": cell, "valid_fraction": valid}


def usable_for(native_cell_m, model="DTM"):
    return "rows" if native_cell_m <= ROWS_MAX_CELL_M and model == "DTM" else "sketch"


def terrain_info(source_id, dem, buffer_m):
    source = SOURCES[source_id]
    info = {"source_id": source_id}
    for key in ("name", "url", "licence", "licence_url", "attribution", "model",
                "vertical_datum", "survey_date"):
        info[key] = source[key]
    info.update(
        native_cell_m=dem["native_cell_m"], cell_m=dem["cell_m"], crs=dem["crs"].to_string(),
        usable_for=usable_for(dem["native_cell_m"], source["model"]),
        valid_fraction=math.floor(dem["valid_fraction"] * 10000) / 10000, buffer_m=buffer_m,
        retrieved=datetime.date.today().isoformat(), notes=list(source["notes"]))
    if dem["valid_fraction"] < 0.999:
        info["notes"].append(f"{1 - dem['valid_fraction']:.1%} of the property has no data.")
    return info


def write_outputs(out, dem, info):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    data = np.where(np.isnan(dem["data"]), np.float32(NODATA), dem["data"])
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        tmp = Path(tmp)
        with rasterio.open(tmp / "dem.tif", "w", driver="GTiff", height=data.shape[0], width=data.shape[1],
                           count=1, dtype="float32", crs=dem["crs"], transform=dem["transform"],
                           nodata=NODATA, compress="deflate") as dst:
            dst.write(data, 1)
            dst.units = ("metre",)
        shape = dem["boundary"]
        pyogrio.raw.write(tmp / "boundary.gpkg", np.array([shapely.to_wkb(shape)], dtype=object),
                          field_data=[], fields=[], layer="boundary", driver="GPKG",
                          crs=dem["crs"].to_string(), geometry_type=shape.geom_type)
        (tmp / "terrain.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n", "utf-8")
        for name in OUTPUTS:
            os.replace(tmp / name, out / name)  # replaces a link instead of following it


# --- command line ------------------------------------------------------------

def fetch(boundary, source_id, buffer_m):
    """Return (source id, DEM) from the chosen source, or from the best one that has data."""
    covering = covering_sources(boundary)
    if source_id != "auto":
        if source_id not in covering:
            raise TerrainError(f"source {source_id} does not cover this place; see --list")
        candidates = [source_id]
    else:
        candidates = covering  # SOURCES is ordered best first
    lon, lat = boundary.centroid.x, boundary.centroid.y
    for candidate in candidates:
        print(f"trying {candidate} ...", file=sys.stderr)
        try:
            dem = build_dem(pieces_for(candidate, boundary, buffer_m, lon, lat),
                            candidate, boundary, buffer_m)
        except NoData as error:
            print(f"{candidate}: {error}", file=sys.stderr)
            continue
        except ServerError as error:
            # do not fall back silently to coarse data because a server had a bad day
            step = f"Retry later. {error.next_step}"
            if source_id == "auto" and candidate != "copernicus-glo30":
                step += " For a sketch without rows now, use --source copernicus-glo30."
            raise TerrainError(f"{candidate} failed: {error}", step) from None
        if source_id == "auto" and dem["valid_fraction"] < MIN_VALID and candidate != "copernicus-glo30":
            print(f"{candidate}: data for only {dem['valid_fraction']:.0%} of the property, "
                  f"skipped (use --source {candidate} to keep it)", file=sys.stderr)
            continue
        return candidate, dem
    raise TerrainError("no source has data for this property")


class Parser(argparse.ArgumentParser):
    def error(self, message):  # argparse would exit 2; this script uses 1 for every error
        self.print_usage(sys.stderr)
        self.exit(EXIT_ERROR, f"error: {message}\n")


def main(argv=None):
    global _downloaded
    _downloaded = 0
    parser = Parser(description="Fetch a terrain model for a property boundary.")
    parser.add_argument("--boundary", required=True, help="GeoJSON, KML or GeoPackage file")
    parser.add_argument("--out", help="output folder (required unless --list)")
    parser.add_argument("--buffer-m", type=float, default=100, help="margin around the property, metres")
    parser.add_argument("--source", default="auto", choices=["auto", *SOURCES])
    parser.add_argument("--list", action="store_true", help="list the sources that may cover the property")
    args = parser.parse_args(argv)
    if not args.list and not args.out:
        parser.error("--out is required")
    if not 0 <= args.buffer_m <= 5000:
        parser.error("--buffer-m must be between 0 and 5000")
    try:
        if args.out and not args.list:
            targets = [Path(args.out, name) for name in OUTPUTS]
            if Path(args.boundary).resolve() in [target.resolve() for target in targets]:
                raise TerrainError("the output would overwrite the boundary file",
                                   "Next step: choose another --out folder.")
        boundary = read_boundary(args.boundary)
        if args.list:
            for sid in covering_sources(boundary):
                source = SOURCES[sid]
                print(f"{sid}\t{source['native_cell_m']} m {source['model']}\t"
                      f"{usable_for(source['native_cell_m'], source['model'])}\t{source['name']}")
            print("Coverage is by rough bounding box; the download shows whether data really exists.")
            return EXIT_ROWS
        source_id, dem = fetch(boundary, args.source, args.buffer_m)
        info = terrain_info(source_id, dem, args.buffer_m)
        write_outputs(args.out, dem, info)
    except TerrainError as error:
        print(f"error: {error}\n{error.next_step}", file=sys.stderr)
        return EXIT_ERROR
    except Exception as error:  # keep the exit-code contract for disk and library failures
        print(f"error: {type(error).__name__}: {error}\nNext step: check the input and --out, then retry.",
              file=sys.stderr)
        return EXIT_ERROR
    print(f"{info['name']}: {info['native_cell_m']} m {info['model']}, {info['crs']}, "
          f"data on {info['valid_fraction']:.1%} of the property. Wrote {args.out}")
    for note in info["notes"]:
        print(f"note: {note}")
    if info["usable_for"] == "sketch":
        print(f"SKETCH ONLY: these data are not good enough to draw tree rows. {NEXT_STEP}")
        return EXIT_SKETCH
    return EXIT_ROWS


if __name__ == "__main__":
    sys.exit(main())
