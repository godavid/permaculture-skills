"""Terrain in metres, exact line-grid intersections and soil data for one rain trial."""
import math
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, localcontext
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
import unicodedata

import numpy as np
import pyogrio
import rasterio
from rasterio.windows import Window
from scipy import ndimage
import shapely


def _attachments(ds):
    """A GDAL setting can hide an external mask or the descriptor."""

    main = Path(ds.name)
    if not main.is_file():
        return  # A view opened in memory has no local sidecar file.
    # GDAL looks for the mask next to the opened name. Under another name the same
    # cells can come with a different sidecar.
    if main.is_symlink() or main.stat().st_nlink > 1:
        raise ValueError(f"The raster is a file link, so its mask cannot be verified. Use a standalone GeoTIFF: {main}")
    title = unicodedata.normalize("NFC", main.name)
    ends = (".msk", ".aux.xml")
    found = set()
    for p in main.parent.iterdir():
        mark = unicodedata.normalize("NFC", p.name)
        if not mark.casefold().startswith(title.casefold()) or mark[len(title):].lower() not in ends:
            continue
        end = mark[len(title):]
        if end not in ends or end in found or not p.is_file() or not Path(str(main)+end).is_file():
            raise ValueError(f"Sidecar file not recognized. Use the ending .msk or .aux.xml: {p}")
        found.add(end)
    if ".msk" in found:
        from rasterio.enums import MaskFlags
        from rasterio.errors import NotGeoreferencedWarning
        import warnings

        mask_arr = Path(str(main)+".msk")
        if mask_arr not in map(Path, ds.files):
            raise ValueError(f"Sidecar file cannot be used as the validity mask: {main}")
        # GDAL may read the internal mask even when it lists the external one.
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_PAM_ENABLED="NO"):
            # A plain .msk inherits the grid of the main file. With its own georeferencing it must match.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", NotGeoreferencedWarning)
                with rasterio.open(mask_arr) as m:
                    if (m.driver != "GTiff" or m.shape != ds.shape or m.count not in (1, ds.count)
                            or set(m.dtypes) != {"uint8"}):
                        raise ValueError(f"Sidecar file has the wrong mask format or size: {mask_arr}")
                    # Even an identical affine grid does not prove that alternative georeferencing matches.
                    if m.gcps[0] or m.tags(ns="RPC") or m.tags(ns="GEOLOCATION"):
                        raise ValueError(f"Sidecar file has its own georeferencing (GCP, RPC or GEOLOCATION): {mask_arr}")
                    if ((m.crs is not None and m.crs != ds.crs)
                            or ((m.crs is not None or not m.transform.is_identity) and m.transform != ds.transform)):
                        raise ValueError(f"Sidecar file has a different CRS or cell positions: {mask_arr}")
                    # GDAL RFC 15. A shared mask is a single band. Otherwise GDAL would
                    # read only the first mask for the bands marked as shared.
                    for n, marks in enumerate(ds.mask_flag_enums, 1):
                        mark = m.get_tag_item(f"INTERNAL_MASK_FLAGS_{n}")
                        if (mark != str(sum(x.value for x in marks)) or MaskFlags.all_valid in marks
                                or (MaskFlags.nodata in marks and MaskFlags.alpha in marks)
                                or (ds.count > 1 and (MaskFlags.per_dataset in marks) != (m.count == 1))):
                            raise ValueError(f"Sidecar file has wrong mask flags: {mask_arr}, band {n}")
            with rasterio.open(main) as base:
                if any(MaskFlags.per_dataset in s and MaskFlags.nodata not in s
                       for s in base.mask_flag_enums):
                    raise ValueError(f"Sidecar file and internal validity mask at the same time: {main}")
    if ".aux.xml" in found and Path(str(main)+".aux.xml") not in map(Path, ds.files):
        # Statistics are accepted even if the caller turned PAM reading off.
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="FALSE", GDAL_PAM_ENABLED="YES"):
            with rasterio.open(main) as complete:
                if Path(str(main)+".aux.xml") not in map(Path, complete.files) or _description(complete) != _description(ds):
                    raise ValueError(f"Sidecar file can change how the raster is read: {main}")


def _description(ds):
    return (ds.scales, ds.offsets, ds.units, ds.transform, ds.crs, repr(ds.nodatavals),
            ds.get_tag_item("NODATA_VALUES"))


def _raster_nodata(ds):
    """The nodata tag of the whole raster must be compared in the stored cell type."""
    mark = ds.get_tag_item("NODATA_VALUES")
    if mark is None:
        return None
    if ds.count != 1:
        raise ValueError(f"A NODATA_VALUES tag on a multi-band raster cannot be used: {ds.name}")
    type_name = np.dtype(ds.dtypes[0])
    try:
        if not mark.isascii() or "_" in mark:
            raise ValueError
        x = float(mark)
        if type_name.kind in "iu":
            if not x.is_integer() or Decimal(mark) != x:
                raise ValueError
            return type_name.type(int(x))
        with np.errstate(over="ignore"):
            value = type_name.type(x)
        if np.isinf(value) or (value == 0 and Decimal(mark) != 0):
            raise ValueError
        return value
    except (ValueError, OverflowError, InvalidOperation) as error:
        raise ValueError(f"Invalid NODATA_VALUES tag: {ds.name}") from error


def standalone_raster(src):
    """The plan fingerprint covers the main file and the .msk and .aux.xml sidecars."""
    _attachments(src)
    main = Path(src.name)
    known = {main, Path(str(main)+".msk"), Path(str(main)+".aux.xml")}
    if src.driver != "GTiff" or any(Path(f) not in known for f in src.files):
        raise ValueError(f"The external raster cannot be identified from the given file. "
                         f"Export it to a standalone GeoTIFF: {main}")
    # A separate mask is part of the input. Units and grid must be authoritative in the main file.
    if Path(str(main)+".aux.xml") in {Path(f) for f in src.files}:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_PAM_ENABLED="NO"):
            with rasterio.open(main) as base:
                # The explicitly identified external mask is an intended difference.
                if _description(base) != _description(src):
                    raise ValueError(f"Sidecar file changes how the raster is read: {main}")
    if any(t.startswith("complex") for t in src.dtypes):
        raise ValueError(f"A real-valued raster is required: {main}")


def valid_values(ds, win=None, strip_zone=1):
    """Apply the mask and also the nodata values of the band and of the whole raster."""
    mark = _raster_nodata(ds)
    a = ds.read(strip_zone, window=win, masked=True)
    z = a.astype(float).filled(np.nan)
    for missing in (ds.nodatavals[strip_zone-1], mark):
        if missing is not None:
            z[a.data == missing] = np.nan
    if np.isinf(z).any():
        raise ValueError(f"Infinite value in the raster: {ds.name}")
    return z


def number(x, title, lower=0, upper=math.inf):
    if type(x) not in (float, int) or not math.isfinite(x) or not lower <= x <= upper:
        raise ValueError(f"Invalid value ({title}): {x}")
    return x


def vector_source(title):
    """The input list needs a layer stored in one closed file."""
    path_of, divider, layer_name_of = title.rpartition("|")
    if not divider or not layer_name_of:
        raise ValueError("Give a vector source as file.gpkg|layer.")
    if any(Path(path_of+end).exists() for end in ("-wal", "-journal")):
        raise ValueError(f"Unclosed file: {path_of}. Save and close the editor.")
    if pyogrio.read_info(path_of, layer=layer_name_of)["driver"] != "GPKG":
        raise ValueError(f"The layer may depend on other files. Export it to a standalone GeoPackage: {title}")
    return path_of, layer_name_of


def layer_name(title, crs, line=False, may_be_blank=False):
    path_of, layer_name_of = vector_source(title)
    df = pyogrio.read_dataframe(path_of, layer=layer_name_of)
    type_name = ("LineString",) if line else ("Polygon", "MultiPolygon")
    if df.empty and may_be_blank and not line and df.crs is not None and df.crs.equals(crs):
        return shapely.GeometryCollection()
    if (df.empty or df.crs is None or not df.crs.equals(crs) or not df.geom_type.isin(type_name).all()
            or not df.is_valid.all() or df.is_empty.any()):
        raise ValueError(f"Invalid geometry, empty layer or different CRS: {title}")
    if line:
        if ("id" not in df or df.id.isna().any() or not df.id.astype(str).is_unique
                or not df.is_simple.all() or df.is_closed.any()):
            raise ValueError(f"Simple, open lines with a unique id are required: {title}")
        return df
    return df.geometry.union_all()


def merge_up(array_data, n):
    h, w = array_data.shape
    return array_data.reshape(h // n, n, w // n, n).mean(axis=(1, 3))


def exact_entry(r, i, j, k, px, py, boundary):
    """Decide with the decimal coordinates of the task and the whole DEM, with no metre tolerance."""
    def axis_line(p, starts, step, edge):
        h = Fraction(str(step))
        x = Fraction(str(p)) - Fraction(str(starts)) - h*edge
        return x-h*r["n"]/2, h*r["n"]

    # Distance east and south from the center of cell (0, 0) of the window.
    x, dx = axis_line(px, r["east_m"], r["dx_m"], r["column0"])
    y, dy = axis_line(-py, -r["north_m"], -r["dy_m"], r["row0"])
    limit = Fraction(str(boundary))
    u, v = abs(x-dx*int(j[k])), abs(y-dy*int(i[k]))
    d2 = u*u+v*v
    if 2*u >= dx or 2*v >= dy:
        # Inside the open interior of its own cell the winner is unique. Outside it, the u+v
        # distance of the first candidate surely covers all closer cell centers.
        b = min(u+v, limit)
        possible = np.flatnonzero((j >= math.ceil((x-b)/dx)) & (j <= math.floor((x+b)/dx))
                               & (i >= math.ceil((y-b)/dy)) & (i <= math.floor((y+b)/dy)))
        def distance_val(p):
            # Both rim lists are sorted by row, then column.
            return (x-dx*int(j[p]))**2 + (y-dy*int(i[p]))**2, int(p)

        d2, k = min(map(distance_val, possible), default=(d2, k))
    if limit < 0 or d2 > limit*limit:
        raise ValueError(f"External inflow point for run-on is too far away: {px}, {py} (limit: {boundary} m)")
    # Only the reported square root is rounded to the float used in JSON.
    with localcontext() as c:
        c.prec = 50
        return k, float((Decimal(d2.numerator)/Decimal(d2.denominator)).sqrt())


@dataclass
class Terrain:
    dem: Path
    crs: object
    win: Window
    original: object
    boundary: object
    z: np.ndarray
    is_inside: np.ndarray
    n: int
    boundary_path: str
    complete: object = None
    old_grid: bool = False

    @property
    def transform_fn(self):
        return self.original @ self.original.scale(self.n)

    @property
    def cell(self):
        return self.transform_fn.a

    def read_file(self, mit, quantity=None):
        """The rasters must cover the area on the same original grid."""
        if isinstance(mit, str):
            with rasterio.open(mit) as src, rasterio.open(self.dem) as base:
                standalone_raster(src)
                if (src.count != 1 or src.crs != self.crs or src.shape != base.shape
                        or src.scales != (1.,) or src.offsets != (0.,)
                        or not src.transform.almost_equals(base.transform, precision=1e-8)):
                    raise ValueError(f"Different raster or CRS: {mit}")
                unit = (src.units[0] or "").casefold().strip().replace(" ", "")
                if quantity is not None and unit:
                    expected = {"k_mm_h": ("mm/h", "mm/hr", "mmh-1", "mmh⁻¹", "mm/hour"),
                            "suction_mm": ("mm", "millimeter", "millimetre")}
                    if unit not in expected[quantity]:
                        raise ValueError(f"Different soil unit ({quantity}): {unit}, expected {expected[quantity][0]}.")
                return valid_values(src, self.win)
        return np.full(self.z.shape, number(mit, "soil"), dtype=float)

    def soil(self, mit, quantity="k_mm_h"):
        original = self.read_file(mit, quantity)
        valid = np.isfinite(original) & (original >= 0)
        if not (merge_up(valid, self.n)[self.is_inside] == 1).all():
            raise ValueError("Missing or negative soil value inside the area.")
        return np.where(self.is_inside, merge_up(original, self.n), 0.)

    def index(self, x, y):
        j, i = (~self.transform_fn) @ (np.asarray(x), np.asarray(y))
        i, j = np.floor(i).astype(int), np.floor(j).astype(int)
        if ((i < 0) | (i >= self.is_inside.shape[0]) | (j < 0) | (j >= self.is_inside.shape[1])).any():
            raise ValueError("The location is outside the grid being studied.")
        return i, j

    def raster(self, file_path, array_data):
        none = float(np.finfo("float32").min)
        with rasterio.open(file_path, "w", driver="GTiff", count=1, width=self.is_inside.shape[1],
                           height=self.is_inside.shape[0], crs=self.crs, transform=self.transform_fn,
                           dtype="float32", nodata=none, compress="deflate", predictor=3) as dst:
            dst.write(np.where(self.is_inside, array_data, none).astype("float32"), 1)

    def entry_grid(self, old=False):
        # The top left corner of a clipped raster already has rounded coordinates.
        win = self.win if not old and self.complete is not None else None
        a = self.complete if win is not None else self.original
        return dict(east_m=a.c, north_m=a.f, dx_m=a.a, dy_m=a.e, n=self.n,
                    column0=int(win.col_off) if win is not None else 0,
                    row0=int(win.row_off) if win is not None else 0,
                    row_count=self.is_inside.shape[0], column_count=self.is_inside.shape[1])

    def influx(self, points, max_dist, old=False):
        """On another grid the center of the old rim cell is matched only within a finite distance."""
        outer = np.zeros(self.is_inside.shape)
        largest_one = 0.
        if points:
            # The engine passes water across the four cell edges only; touching at a corner is not enough.
            breadth = self.is_inside & ~ndimage.binary_erosion(self.is_inside, ndimage.generate_binary_structure(2, 1))
            i, j = np.nonzero(breadth)
            x, y = self.transform_fn @ (j + .5, i + .5)
            grid = self.entry_grid()
            for px, py, area_val in points:
                separation = np.hypot(x - number(px, "east", -math.inf), y - number(py, "north", -math.inf))
                k = int(separation.argmin())
                d = float(separation[k])
                if not old:
                    k, d = exact_entry(grid, i, j, k, px, py, max_dist)
                elif d > max_dist:
                    raise ValueError(f"External inflow point is too far away: {px}, {py} ({d:.2f} m)")
                outer[i[k], j[k]] += number(area_val, "outer area")
                largest_one = max(largest_one, d)
        return outer, largest_one


def grid_axes(a, n=1, win=None):
    """First cell center and step per axis, from the decimal data of the whole DEM."""
    def axis_line(starts, step, edge):
        h = Fraction(str(step))
        return Fraction(str(starts)) + h*int(edge) + h*n/2, h*n

    return (axis_line(a.c, a.a, win.col_off if win is not None else 0),
            axis_line(a.f, a.e, win.row_off if win is not None else 0))


def water_axes(t):
    if getattr(t, "complete", None) is not None:
        return grid_axes(t.complete, t.n, t.win)
    if hasattr(t, "original"):
        return grid_axes(t.original, t.n)
    return grid_axes(t.transform_fn)


def middle_mask(g, shape_hw, axes):
    """Even-odd count of crossings along the rows. A hole is two boundary crossings too."""
    (x0, dx), (y0, dy) = axes
    switch_points = np.zeros(shape_hw, dtype=np.uint8)
    for ring_geom in shapely.get_parts(g.boundary):
        points = ((Fraction(str(x)), Fraction(str(y))) for x, y in shapely.get_coordinates(ring_geom))
        for (x, y), (u, v) in pairwise(points):
            if y == v:
                continue
            if y < v:
                x, y, u, v = u, v, x, y
            # Exactly on the boundary, decide a hair to the south-east. An edge
            # touches the row of its upper vertex, not that of its lower one.
            starts = max(0, math.ceil((y-y0)/dy))
            end = min(shape_hw[0], math.ceil((v-y0)/dy))
            if starts >= end:
                continue
            m = (u-x)/(y-v)  # Eastward offset per metre south.
            first = (x-x0 + m*(y-y0))/dx
            step = -m*dy/dx
            for i in range(starts, end):
                j = first + i*step
                # The south-east nudge puts us west of the edge only when m > 1.
                # Along an exactly south-east edge the east side wins.
                k = math.ceil(j) + (j.denominator == 1 and m > 1)
                if k < shape_hw[1]:
                    switch_points[i, max(0, k)] ^= 1
    np.bitwise_xor.accumulate(switch_points, axis=1, out=switch_points)
    return switch_points.view(bool)


def _old_mask(g, aff, shape_hw, n):
    """Earlier measurements keep the rounding and offset of their clip."""
    x = aff.c + (np.arange(shape_hw[1]) + .5)*aff.a*n
    y = aff.f + (np.arange(shape_hw[0]) + .5)*aff.e*n
    shapely.prepare(g)
    x, y = np.nextafter(x, np.inf), np.nextafter(y, -np.inf)
    is_inside = shapely.contains_xy(g, x, y[:, None])
    i, j = np.nonzero(~is_inside & shapely.intersects_xy(g, x, y[:, None]))
    if len(i):
        is_inside[i, j] = shapely.contains_xy(g, np.nextafter(x[j], np.inf), y[i])
    return is_inside


def read_in(dem, boundary, n=1, offset=(0, 0), old_grid=False):
    if (type(n) is not int or n <= 0 or len(offset) != 2
            or any(type(x) is not int or not 0 <= x < n for x in offset)):
        raise ValueError("Merging must be a positive integer and the grid offset two integers from 0 to n-1.")
    with rasterio.open(dem) as src:
        standalone_raster(src)
        a = src.transform
        if (src.scales != (1.,) or src.offsets != (0.,) or not np.isfinite(a).all()
                or (src.units[0] and src.units[0].lower() not in {"m", "metre", "meter", "metres", "meters"})):
            raise ValueError("Terrain elevation must be in metres, with no scaling or offset.")
        if (src.count != 1 or not src.crs or not src.crs.is_projected
                or src.crs.linear_units_factor[1] != 1 or a.a <= 0 or a.e >= 0 or a.b or a.d
                or not math.isclose(a.a, -a.e, abs_tol=1e-9)):
            raise ValueError("A north-up, square-cell, single-band DEM in a metre-based projected CRS is required.")
        g = layer_name(boundary, src.crs)
        xmin, ymin, xmax, ymax = g.bounds
        if old_grid:
            j0, i0 = ~a @ (xmin, ymax)
            j1, i1 = ~a @ (xmax, ymin)
        else:
            def index(p, starts, step):
                return (Fraction(str(p)) - Fraction(str(starts))) / Fraction(str(step))
            j0, i0 = index(xmin, a.c, a.a), index(ymax, a.f, a.e)
            j1, i1 = index(xmax, a.c, a.a), index(ymin, a.f, a.e)
        x, y = offset
        j0, i0 = (math.floor((j0-x)/n)-1)*n+x, (math.floor((i0-y)/n)-1)*n+y
        j1, i1 = (math.ceil((j1-x)/n)+1)*n+x, (math.ceil((i1-y)/n)+1)*n+y
        if j0 < 0 or i0 < 0 or j1 > src.width or i1 > src.height:
            raise ValueError("At least one intact simulation cell is needed outside the boundary on every side.")
        win = Window(j0, i0, j1-j0, i1-i0)
        aff = src.window_transform(win)
        z = valid_values(src, win)
        shape_hw = (z.shape[0]//n, z.shape[1]//n)
        is_inside = (_old_mask(g, aff, shape_hw, n) if old_grid
                else middle_mask(g, shape_hw, grid_axes(a, n, win)))
        if not is_inside.any() or not np.isfinite(merge_up(z, n)[ndimage.binary_dilation(is_inside, np.ones((3, 3)))]).all():
            raise ValueError("Empty area, or missing elevation inside the boundary or on the drainage rim.")
        return Terrain(Path(dem), src.crs, win, aff, g, z, is_inside, n, boundary, a, old_grid)


def section_cuts(line, aff):
    """Cross-sections of the line at the grid edges. A corner appears once; the end points always."""
    p = shapely.get_coordinates(line)
    d = np.linalg.norm(np.diff(p, axis=0), axis=1)
    s = np.r_[0., d.cumsum()]
    # A grid edge crossed at a vertex belongs to neither adjacent open segment.
    # chain() later merges vertices inside a cell.
    cut_list = list(s)
    for axis_line in (~aff) @ (p[:, 0], p[:, 1]):
        for a, b, base, length in zip(axis_line[:-1], axis_line[1:], s, d):
            for k in range(math.floor(min(a, b)) + 1, math.ceil(max(a, b))):
                cut_list.append(base + length * ((k - a) / (b - a)))
    cut_list = np.sort(cut_list)
    return cut_list[np.r_[True, np.diff(cut_list) > 1e-8]]


def chain(cell_area, z, line):
    """True cell lengths and the bilinear elevation at the arc midpoint inside each cell."""
    s = section_cuts(line, cell_area.transform_fn)
    p = shapely.line_interpolate_point(line, (s[1:] + s[:-1])/2)
    i, j = cell_area.index(shapely.get_x(p), shapely.get_y(p))
    if not cell_area.is_inside[i, j].all():
        raise ValueError("The subsoiling leaves the inner area of the grid. Use a finer grid.")
    c = i * cell_area.is_inside.shape[1] + j
    # An arc can touch the same side of an edge. Merge identical neighboring cells.
    starts = np.flatnonzero(np.r_[True, np.diff(c) != 0])
    c, s = c[starts], np.r_[s[starts], s[-1]]
    p = shapely.line_interpolate_point(line, (s[1:] + s[:-1])/2)
    x, y = (~cell_area.original) @ (shapely.get_x(p), shapely.get_y(p))
    h = ndimage.map_coordinates(z, [y-.5, x-.5], order=1, prefilter=False)
    if not np.isfinite(h).all() or not math.isclose(sum(np.diff(s)), line.length, abs_tol=1e-6):
        raise ValueError("Invalid elevation or segment length on the subsoiling line.")
    return np.column_stack((c, np.diff(s), h))


def strip_profile(cell_area, z, line, spacing=None, width_value=None, half_spacing=False, rim=None):
    """Internal stores of fixed arc length, exact cell overlap and the high point between them.

    One row is the intersection of a surface cell and a store. The columns are the cell
    index, the length, the level and number of the store, then the highest ground level
    of the edge toward the next store.
    """
    spacing = cell_area.original.a if spacing is None else number(spacing, "strip_length", .001)
    # The middle of the row is the point of symmetry. A few mm of length difference
    # must not move all inner sections to other terrain points.
    half = line.length/2
    positive_i = np.arange(spacing*(.5 if half_spacing else 1.), half, spacing)
    positive_i = positive_i[half-positive_i>1.e-8]
    inside = np.r_[-positive_i[::-1], [] if half_spacing else [0.], positive_i]
    boundary = np.r_[0., half+inside, line.length]
    n_items = len(boundary)-1
    middle = (boundary[1:]+boundary[:-1])/2

    def elevation(s):
        p = shapely.line_interpolate_point(line, s)
        x, y = (~cell_area.original) @ (shapely.get_x(p), shapely.get_y(p))
        h = ndimage.map_coordinates(z, [y-.5, x-.5], order=1, prefilter=False)
        if not np.isfinite(h).all():
            raise ValueError("Missing terrain on the subsoiling line.")
        return h

    h = elevation(middle)
    threshold = h.copy()
    if n_items > 1:
        # Along a straight line between two pixel-center lines the bilinear surface
        # is at most quadratic. Cut at the line's vertices too. Choose between the
        # end points and the interior maximum.
        cut_list = section_cuts(line, cell_area.original @ cell_area.original.translation(.5, .5))
        s = np.unique(np.r_[middle, cut_list[(cut_list > middle[0]) & (cut_list < middle[-1])]])
        half = (s[:-1]+s[1:])/2
        p = elevation(s)
        a = 2*(p[:-1]+p[1:]-2*elevation(half))
        b = p[1:]-p[:-1]-a
        apex = np.maximum(p[:-1], p[1:])
        inner = (b > 0.) & (2*a+b < 0.)
        apex[inner] = p[:-1][inner] - b[inner]**2/(4*a[inner])
        # The formula of the interior maximum may lose a few rounding units. The end
        # point belongs to the section too. Do not hide a larger difference.
        estimated = np.maximum.reduceat(apex, np.searchsorted(s, middle[:-1]))
        end = np.maximum(h[:-1], h[1:])
        if np.any(end-estimated > 8*np.spacing(np.abs(end))):
            raise ValueError("The estimated high point of the strip fell below the level of its section.")
        threshold[:-1] = np.where(estimated < end, end, estimated)

    if width_value is not None:
        k, c, length = strip_area(cell_area, line, boundary, number(width_value, "strip_width", 1e-6), rim)
        return np.column_stack((c, length, h[k], k, threshold[k]))

    # No strip point is inserted when stepping onto the surface grid.
    intersect_it = section_cuts(line, cell_area.transform_fn)
    s = np.sort(np.r_[boundary, intersect_it])
    s = s[np.r_[True, np.diff(s) > 1e-8]]
    s[-1] = line.length
    half = (s[:-1]+s[1:])/2
    p = shapely.line_interpolate_point(line, half)
    i, j = cell_area.index(shapely.get_x(p), shapely.get_y(p))
    if not cell_area.is_inside[i, j].all():
        raise ValueError("The subsoiling leaves the inner area of the grid. Use a finer grid.")
    c = i*cell_area.is_inside.shape[1]+j
    k = np.searchsorted(boundary[1:], half)
    begin_at = np.flatnonzero(np.r_[True, (np.diff(c) != 0) | (np.diff(k) != 0)])
    c, k = c[begin_at], k[begin_at]
    length = np.diff(np.r_[s[begin_at], s[-1]])
    return np.column_stack((c, length, h[k], k, threshold[k]))


def strip_axis(line, width_value):
    """Cut off short turn-backs of the buffer, keeping both end points.

    Only vertices of invalid trapezoids may be dropped. The whole original piece of line
    must stay within the band around the chord. The allowed deviation is at most 5% of the
    subsoiling width and at most 2 cm. The computation uses the shorter length; the
    original drawing stays.
    """
    p = shapely.get_coordinates(line)
    p = p[np.r_[True, np.any(np.diff(p, axis=0), axis=1)]]
    index = np.arange(len(p))
    boundary = min(.02, width_value/20)
    repair = []
    while len(index) >= 3:
        d = np.diff(p[index], axis=0)
        h = np.linalg.norm(d, axis=1)
        n = np.column_stack((-d[:, 1], d[:, 0])) / h[:, None]
        den = 1.+np.sum(n[1:]*n[:-1], axis=1)
        if np.any(den < 2/5**2):
            raise ValueError("The strip turns back too sharply.")
        m = np.vstack((n[0], (n[:-1]+n[1:])/den[:, None], n[-1]))*width_value/2
        bad = np.flatnonzero(np.abs(np.sum(np.diff(m, axis=0)*d, axis=1)) >= h*h)
        if not len(bad):
            break
        possible = []
        for j in np.unique(np.r_[bad, bad+1]):
            if not 0 < j < len(index)-1:
                continue
            # Distance of the original vertices from the finite chord. Its ε-neighborhood
            # is convex, so the bound also holds for the straight pieces between them.
            a, b = index[j-1], index[j+1]
            x = p[a+1:b]-p[a]
            v = p[b]-p[a]
            if not np.dot(v, v):
                continue
            t = np.clip((x@v)/np.dot(v, v), 0., 1.)
            separation = float(np.linalg.norm(x-t[:, None]*v, axis=1).max())
            shortens = float(np.linalg.norm(np.diff(p[a:b+1], axis=0), axis=1).sum()-np.linalg.norm(v))
            if max(separation, shortens) <= boundary:
                # The coordinate breaks ties, not the walking direction.
                possible.append((separation, shortens, tuple(p[index[j]]), j))
        if not possible:
            raise ValueError("The strip's turn-back cannot be repaired within the local tolerance.")
        separation, _, _, j = min(possible)
        index = np.delete(index, j)
        repair.append(separation)
    if not repair:
        return line, []
    new = shapely.LineString(p[index])
    if not new.is_simple or new.is_closed:
        raise ValueError("The straightened strip touches itself.")
    return new, repair


def strip_area(cell_area, line, boundary, width_value, rim=None):
    """Shared area of the actual strip and each grid cell, divided by the width."""
    if cell_area.boundary is not None and not cell_area.boundary.covers(
            line.buffer(width_value/2, cap_style="flat", join_style="mitre")):
        raise ValueError("The full width of the subsoiling does not fit inside the boundary.")
    # Local coordinates for computing areas of small polygons.
    p = shapely.get_coordinates(line)
    base = p[0].copy()
    p = p-base
    p = p[np.r_[True, np.any(np.diff(p, axis=0), axis=1)]]
    d = np.diff(p, axis=0)
    length = np.linalg.norm(d, axis=1)
    s = np.r_[0., np.cumsum(length)]
    n = np.column_stack((-d[:, 1], d[:, 0])) / length[:, None]
    # Extend to the intersection of the matching parallel lines. The mean length of
    # the two sides stays the original arc length.
    den = 1.+np.sum(n[1:]*n[:-1], axis=1)
    # The same limit of five as the buffer uses to extend offset edges.
    if np.any(den < 2/5**2):
        raise ValueError("The strip turns back too sharply.")
    m = np.vstack((n[0], (n[:-1]+n[1:])/den[:, None], n[-1]))*width_value/2
    # A centerline can be simple even when the two wide tracks would cover the
    # same ground twice.
    if not shapely.Polygon(np.vstack((p+m, (p-m)[::-1]))).is_valid:
        raise ValueError("The wide subsoiled strip touches itself.")
    m0, m1 = m[:-1], m[1:]
    if np.any(np.abs(np.sum((m1-m0)*d, axis=1))>=length**2):
        raise ValueError("The edge of the strip turns back. Check the line.")
    # The trapezoid is split in the same ratio on both banks.
    cross_section = np.unique(np.r_[boundary, s[(s>0.) & (s<boundary[-1])]])
    half = (cross_section[:-1]+cross_section[1:])/2
    # The length summed in local and in full coordinates can differ by rounding.
    # The negligible last piece removed by the filter still belongs to the last edge.
    if not math.isclose(float(s[-1]), float(boundary[-1]), rel_tol=1.e-12, abs_tol=1.e-9):
        raise ValueError("The section boundary differs from the length of the line.")
    ind = np.searchsorted(s[1:], np.minimum(half, s[-1]))
    t0 = (cross_section[:-1]-s[ind])/length[ind]
    t1 = (cross_section[1:]-s[ind])/length[ind]
    def corner(t, mark):
        return p[ind]+mark*m0[ind]+t[:, None]*(d[ind]+mark*(m1[ind]-m0[ind]))
    part_no = np.searchsorted(boundary[1:], half)
    n_items = len(boundary)-1
    good = np.diff(cross_section)>1e-10
    trapez = np.stack([corner(t0, 1), corner(t0, -1), corner(t1, -1), corner(t1, 1)], axis=1)[good]
    part_no = part_no[good]
    grid = cell_area.transform_fn
    # Local grid coordinates of the north-up, square DEM, increasing downward.
    trapez = ((trapez+(base-[grid.c, grid.f]))/[grid.a, grid.e])
    starts = np.floor(trapez.min(axis=1)).astype(int)
    end = np.floor(trapez.max(axis=1)).astype(int)
    ny, nx = cell_area.is_inside.shape
    if np.any(starts<0) or np.any(end>=[nx, ny]):
        raise ValueError("The full subsoiling strip reaches beyond the computation grid.")
    spans = end-starts+1
    piece = spans.prod(axis=1)
    index = np.repeat(np.arange(len(trapez)), piece)
    nth = np.arange(len(index)) - (np.cumsum(piece)-piece)[index]
    i, j = divmod(nth, spans[index, 0])
    j += starts[index, 0]
    i += starts[index, 1]
    section_cut = piece[index]>1
    size_val = np.diff(cross_section)[good][index]
    if section_cut.any():
        x, y = j[section_cut], i[section_cut]
        shared = shapely.intersection(shapely.polygons(trapez[index[section_cut]]), shapely.box(x, y, x+1, y+1))
        size_val[section_cut] = shapely.area(shared)*cell_area.cell**2/width_value
    exists_flag = size_val>1.e-10
    is_inside = cell_area.is_inside[i, j]
    if np.any(exists_flag & ~is_inside):
        # Even with a valid polygon a piece of the strip can fall on a cell whose center
        # is outside. Only the inner contacts of the same store may receive it.
        if rim is None or cell_area.boundary is None or not cell_area.boundary.covers(
                line.buffer(width_value/2, cap_style="flat", join_style="mitre")):
            raise ValueError("The edge of the subsoiling sticks out of the inner area of the grid. Use a finer grid.")
        rim.append(float(size_val[exists_flag & ~is_inside].sum()*width_value))
        exists_flag &= is_inside
    key_of, back = np.unique((part_no[index]*cell_area.is_inside.size+i*nx+j)[exists_flag], return_inverse=True)
    k, c = divmod(key_of, cell_area.is_inside.size)
    l = np.bincount(back, weights=size_val[exists_flag])
    together = np.bincount(k, weights=l, minlength=n_items)
    if np.any(together<=0.):
        raise ValueError("A store on the rim has no inner cell. Use a finer grid.")
    complete = np.bincount(part_no[index], weights=size_val, minlength=n_items)
    if not np.allclose(complete, np.diff(boundary), atol=1e-8, rtol=1e-8):
        raise ValueError("The strip area measured in the cells differs from the nominal strip area.")
    return k, c, l*(np.diff(boundary)/together)[k]
