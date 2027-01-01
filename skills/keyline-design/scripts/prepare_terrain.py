"""Step 01: data preparation and configuration.

From the source DEM (`project.dem`) this makes one smoothed working DEM and a slope raster in the
project CRS, and measures whether the DEM is fit to plan on.

Input: the project configuration (`project.*`, `dem.*`, the `nan` keys of the whole
configuration, `decisions.dem_accepted`), `project.dem` (single-band floating-point GeoTIFF),
`project.boundary`; optional: `--reference <tif>`, an independent reference DEM;
`--boundary-source <file[|layer]>`: the boundary in another CRS (WGS84 GeoJSON, KML), which is
reprojected to `project.crs` and, after a successful check, written to a new GPKG layer at
`project.boundary`.
Output: `R/work-dem.tif` (smoothed working DEM, m), `R/slope.tif` (slope, %),
`R/coverage.tif` (source and surroundings, 0–4), `K/report/01-prepare.json`, the `01-prepare`
entry of the status file.
Exit code: 1 = bad input (missing file, wrong CRS, wrong cell size, DEM not single-band
floating point); 3 = missing configuration value, missing `decisions.dem_accepted`, or (without
acceptance) the tilt against the reference is above the limit; 2 = coverage is below
`dem.min_coverage_share`; otherwise 0.

Run from the project root:
  bash <skill>/scripts/run.sh prepare_terrain \
      --config <config file> [--reference <tif>] [--boundary-source <geojson|kml>]

Algorithm:
  1. DEM CRS = `project.crs`, one band, floating point, north-up grid, cell size ≤
     `dem.max_cell_size_m`; boundary CRS = `project.crs`.
     The values of the DEM and the reference are elevations in metres. If the band has no unit,
     check this in the description of the source.
  2. Window: bounding box of the boundary + `dem.buffer_m`, clipped to the DEM extent but always
     covering the boundary; the grid is aligned to the source cell edges. Resampling to
     `dem.work_grid_m` cells by averaging (`Resampling.average`, nodata left out).
     Two experimental warnings only: isolated source cells before averaging, and repeated
     elevations in both directions on the working grid before smoothing.
  3. Normalised Gaussian smoothing with standard deviation `dem.smoothing_sigma_m` on the valid
     cells only: G(z·m) / G(m), m = valid.
  4. Slope %: |∇z| · 100 on the smoothed grid.
  5. Coverage: share of valid working cells and share of the area covered by the source.
  6. Noise estimate: standard deviation of unsmoothed minus smoothed working DEM inside the
     boundary.
  7. With a reference: working DEM (unsmoothed) and reference averaged on a 10 m grid, the
     difference (DEM − reference) on the cells inside the boundary; plane fit, cells more than
     3 standard deviations off the plane excluded, then a new plane fit and a quadratic fit.
     Reports the tilt of the plane (%), its direction, the residual standard deviations and the
     trough (range of the quadratic term, m).
  8. `missing_values` on the whole configuration; the sections of the optional step 08
     (`[water]`, `[tree_belt]`) for information only.

Design notes:
  - The tilt against the reference gives code 3 only without `decisions.dem_accepted`.
    Acceptance answers exactly that question, and without this the step could never finish
    with a reference. With an accepted DEM it is a warning.
  - Missing coverage is code 2 (a measurable condition) if there is no reason for code 3.
  - Code 1 also covers a DEM that is not single-band or not floating point (an RGBA or DSM
    export).
  - `decisions.dem_accepted` is present if its value is not `false`.
  - The source cell may be slightly rectangular (a drone DTM of 0.49993 × 0.49985 m); the cell
    size limit applies to the longer side. Only a rotated grid is bad input.
  - Extra output: `real_buffer_m`, and a warning if the DEM does not reach the buffer.
  - Missing values of the optional step 08 sections (`[water]`, `[tree_belt]`; in the default
    file `tree_belt.tree_height_m` = nan) give no code 3, they only go to `missing_optional` in
    the report. Step 08 stops by itself if they are missing, and without this step 01 would
    stop in every project that does not use step 08.
"""
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from affine import Affine
from scipy.ndimage import distance_transform_edt, gaussian_filter, maximum_filter, minimum_filter

import common as k

STEP = "01-prepare"
CONFIG_KEYS = ["project.crs", "project.dem", "project.boundary", "project.output_dir",
                  "project.raster_dir", "dem.*"]
DECISION = "dem_accepted"
REF_GRID_M = 10.0      # grid of the comparison with the reference
REF_OUTLIER_STD = 3.0
REF_OUTLIER_MIN_M = 0.001   # a smaller difference is no outlier (level of rounding and numerical noise)
REF_MIN_CELLS = 10     # fewer shared cells: the reference does not cover the boundary
OPTIONAL_SECTIONS = ("water", "tree_belt")   # sections of step 08 (optional)


# --- Grid and resampling -----------------------------------------------------------------

def _check_source(cfg, ds, title):
    """The cell may be slightly rectangular. Resampling gives a square working grid."""
    try:
        return k.elevation_cell(cfg, ds, title)
    except ValueError as error:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: {error}")


def work_grid(dem_bounds, dem_cell_xy, boundary_bounds, buffer_m_val, cell):
    """Grid of the working DEM: (transform, (rows, columns)).

    The window is boundary + buffer, clipped to the DEM extent but always covering the boundary.
    The upper left corner falls on a source cell edge (so a whole-number cell ratio gives an
    exact block average)."""
    # The difference of projected coordinates can slip across a cell edge already before
    # rounding down. Calculate with the buffer as decimal fractions.
    dx0, dy0, dx1, dy1 = (Fraction(str(v)) for v in dem_bounds)
    hx0, hy0, hx1, hy1 = (Fraction(str(v)) for v in boundary_bounds)
    cx, cy = (Fraction(str(v)) for v in dem_cell_xy)
    buffer_m_val, step = Fraction(str(buffer_m_val)), Fraction(str(cell))
    tolerance = Fraction(1, 10**9)
    # Width and height of a north-up DEM are a whole number of source cells.
    # One addition error on the computed east or south edge would add a working cell.
    dx1 = dx0 + round((dx1-dx0)/cx)*cx
    dy0 = dy1 - round((dy1-dy0)/cy)*cy
    x0 = min(max(hx0 - buffer_m_val, dx0), hx0)
    x1 = max(min(hx1 + buffer_m_val, dx1), hx1)
    y0 = min(max(hy0 - buffer_m_val, dy0), hy0)
    y1 = max(min(hy1 + buffer_m_val, dy1), hy1)
    x0 = dx0 + math.floor((x0 - dx0) / cx + tolerance) * cx
    y1 = dy1 - math.floor((dy1 - y1) / cy + tolerance) * cy
    nx = max(math.ceil((x1 - x0) / step - tolerance), 1)
    ny = max(math.ceil((y1 - y0) / step - tolerance), 1)
    return Affine(cell, 0.0, float(round(x0, 6)), 0.0, -cell, float(round(y1, 6))), (ny, nx)


def resample(source, transform, shape_hw, crs, **kw):
    """Averaging resampling (`Resampling.average`) to the given grid; nodata is left out, an
    uncovered cell is NaN. `source`: rasterio band or ndarray (then src_transform is needed)."""
    from rasterio.enums import Resampling
    from rasterio.warp import reproject
    output = np.full(shape_hw, np.nan, dtype=np.float64)
    reproject(source, output, dst_transform=transform, dst_crs=crs, dst_nodata=np.nan,
              resampling=Resampling.average, num_threads=1, **kw)
    return output


# The tolerance of full coverage applies to the re-measurement of the rim too.
COVERAGE_TOL = Fraction(1, 10**9)
FULL_COVERAGE = float(1 - COVERAGE_TOL)


def _edge_remeasure(z, source, avg, target, boundaries):
    """Measure the common rim of two north-up grids with real area intersections."""
    def axis_line(size_val, n_items, first, step, n, starts, end):
        # Because projected coordinates are rounded, the offset of the cutout can turn a touch
        # into an apparent intersection. The edge of the full source decides the coverage.
        place = np.arange(n+1)*step
        ratio = np.clip(np.diff(np.clip(place, starts, end))/step, 0., 1.)
        h = np.clip((first + place)/size_val, 0., n_items)
        exists_flag = (ratio > 0.) & (h[1:] > h[:-1])
        breadth = ((place[:-1] < starts) | (place[1:] > end)) & (ratio <= FULL_COVERAGE)
        return h, exists_flag, np.flatnonzero(exists_flag & breadth), ratio

    def section_cut(h, i):
        a, b = h[i:i+2]
        place = slice(math.floor(a), math.ceil(b))
        x = np.arange(place.start, place.stop)
        return place, np.minimum(b, x+1.) - np.maximum(a, x)

    ny, nx = z.shape
    my, mx = avg.shape
    left_side, below_down, right_side, above = boundaries
    x, column_names, is_side, dx = axis_line(source.a, nx, target.c-source.c, target.a, mx, left_side-target.c, right_side-target.c)
    y, rows, ends, dy = axis_line(-source.e, ny, source.f-target.f, -target.e, my, target.f-above, target.f-below_down)

    avg[~rows] = np.nan
    avg[:, ~column_names] = np.nan

    def cell(i, j):
        si, dy = section_cut(y, i)
        rips_j, dx = section_cut(x, j)
        # One intersecting source row is enough, even with a large difference in resolution.
        area_val = total_sum = 0.
        for row_line, elevation in zip(z[si, rips_j], dy):
            good = np.isfinite(row_line)
            weight = dx[good] * elevation
            area_val += weight.sum()
            total_sum += weight @ row_line[good]
        avg[i, j] = total_sum/area_val if area_val else np.nan

    for i in ends:
        for j in np.flatnonzero(column_names):
            cell(i, j)
    for j in is_side:
        for i in np.flatnonzero(rows):
            if i not in ends:
                cell(i, j)
    return dx, dy


def _exact_intersection(source, size_val, offset, n_items, target, step, n):
    """Per axis from the decimal data of the full grid, with the whole-cell offset of the cutout."""
    a, d, b, h = (Fraction(str(v)) for v in (source, size_val, target, step))
    # The four values are whole in a common unit. Only the final length ratio is floating point.
    unit = math.lcm(a.denominator, d.denominator, b.denominator, h.denominator)
    x, d, h = (int(v*unit) for v in (b-a-offset*d, d, h))
    breadth = [max(0, min(n_items*d, x+j*h)) for j in range(n+1)]
    first = np.array([s//d for s in breadth[:-1]])
    end = np.array([-(-s//d) for s in breadth[1:]])

    partial_mask = np.array([b-a != h for a, b in zip(breadth, breadth[1:])])

    def section_cut(j, whole=False):
        i, k = int(first[j]), int(end[j])
        weight = [d]*(k-i)
        weight[0] = min(breadth[j+1], (i+1)*d)-breadth[j]
        if k-i > 1:
            weight[-1] = breadth[j+1]-(k-1)*d
        if whole:
            return slice(i, k), weight, h
        return slice(i, k), np.array([v/h for v in weight])
    return first, end, partial_mask, section_cut


def _nearly_full(weight, i, j, y, x):
    """Near 1 the missing part is measured. Equality counts as partial."""
    si, dy, h = y(i, whole=True)
    rips_j, dx, w = x(j, whole=True)
    cell_area = w*h
    missing = cell_area-sum(dx)*sum(dy)
    part_no = weight[si, rips_j]
    for r, c in zip(*np.nonzero(part_no < 1.)):
        # The mask is 0 or 1. The reference comparison may have fractions too.
        loss = 1-Fraction(str(part_no[r, c])) if part_no[r, c] else 1
        missing += dy[r]*dx[c]*loss
    return 1. if missing < cell_area*COVERAGE_TOL else float((cell_area-missing)/cell_area)


def _edge_coverage(weight, source, target, ratio, starts=(0, 0), info=None, avg=None):
    """Check the real area near zero and near one too."""
    ny, nx = weight.shape
    my, mx = ratio.shape
    i0, j0 = starts
    # Besides the full coverage tolerance, cover a few floating-point steps of the projected
    # coordinates. This only selects cells to re-measure, it is no lower coverage limit.
    corners = (source.c, source.f, target.c, target.f, *(source @ (j0+nx, i0+ny)), *(target @ (mx, my)))
    error = max(map(math.ulp, corners))
    boundary = max(1.-FULL_COVERAGE, 8*error/min(target.a, -target.e))
    critical = (ratio < FULL_COVERAGE) & (ratio <= boundary)
    left_side, right_side, partial_x, x = _exact_intersection(source.c, source.a, j0, nx, target.c, target.a, mx)
    above, below_down, partial_y, y = _exact_intersection(-source.f, -source.e, i0, ny, -target.f, -target.e, my)
    incomplete_rows = np.r_[0, np.cumsum(weight.min(axis=1) < 1.)]
    is_masked_cell = incomplete_rows[below_down] > incomplete_rows[above]
    examine = above < below_down
    if not partial_x.any():
        # Contiguous full rows need no cell-by-cell check.
        certain = ~(is_masked_cell | partial_y | critical.any(axis=1))
        ratio[certain] = 1.
        examine &= ~certain
    ratio[critical] = 0.
    if avg is not None:
        avg[critical] = np.nan
    for i in np.flatnonzero(examine):
        # The height of full cells is not recomputed. The missing part is measured only where
        # the exact rectangle also crosses the source edge or a masked cell.
        upper = (ratio[i] >= FULL_COVERAGE-boundary) & (left_side < right_side) & ~critical[i]
        if upper.any():
            damaged = partial_x | partial_y[i]
            if is_masked_cell[i] and not partial_y[i]:
                missing = (weight[above[i]:below_down[i]] < 1.).any(axis=0)
                n_items = np.r_[0, np.cumsum(missing)]
                damaged |= n_items[right_side] > n_items[left_side]
            ratio[i, upper] = 1.
            for j in np.flatnonzero(upper & damaged):
                ratio[i, j] = _nearly_full(weight, i, j, y, x)
        column_names = np.flatnonzero(critical[i] & (left_side < right_side))
        if not len(column_names):
            continue
        si, dy = y(i)
        # Completely empty patches are skipped with one sum per row.
        piece = np.r_[0, np.cumsum((weight[si] > 0).any(axis=0))]
        exists_flag = piece[right_side[column_names]] > piece[left_side[column_names]]
        for j in column_names[exists_flag]:
            rips_j, dx = x(j)
            cell_area = dy @ weight[si, rips_j] @ dx
            ratio[i, j] = cell_area
            if avg is not None and cell_area > 0.:
                avg[i, j] = (dy @ np.nan_to_num(info[si, rips_j]) @ dx) / cell_area


def source_spikes(z, axes, boundary):
    """Experiment: a peak or pit must clear all eight neighbours by more than 0.5 m and
    twice their elevation range. This screens for gross steps, not survey accuracy.
    Only complete 3 × 3 windows inside the land count. None means none could be checked."""
    (x0, dx), (y0, dy) = axes
    ring = np.ones((3, 3), bool)
    ring[1, 1] = False
    checked = count = 0
    largest, location = 0., None
    # Bound the temporary arrays even for a fine source. Adjacent tiles share the two
    # rows/columns needed to check each centre once, including along tile seams.
    size = 512
    for i in range(0, z.shape[0]-2, size):
        for j in range(0, z.shape[1]-2, size):
            block = z[i:i+size+2, j:j+size+2]
            local_axes = ((x0+j*dx, dx), (y0+i*dy, dy))
            valid = k.middle_mask(boundary, block.shape, local_axes) & np.isfinite(block)
            complete = minimum_filter(valid, size=3, mode="constant", cval=0)
            checked += int(complete.sum())
            if not complete.any():
                continue
            values = np.where(valid, block, 0.)
            low = minimum_filter(values, footprint=ring)
            high = maximum_filter(values, footprint=ring)
            gap = np.maximum(values-high, low-values)
            flagged = complete & (gap > np.maximum(0.5, 2*(high-low)))
            count += int(flagged.sum())
            if flagged.any():
                r, c = np.unravel_index(np.where(flagged, gap, 0.).argmax(), gap.shape)
                if gap[r, c] > largest:
                    largest = float(gap[r, c])
                    location = [float(x0+(j+int(c))*dx), float(y0+(i+int(r))*dy)]
    if not checked:
        return None
    return dict(checked_count=checked, count=count, max_gap_m=largest, max_gap_xy=location)


def working_grid_repeats(raw, inside, ratio):
    """Experimental sign of copied blocks. In each direction require at least 100 pairs,
    80% exact repeats and at least three lines with three or more changes across at least
    three elevations. A rounded survey can also repeat. Interpolation can erase the pattern.
    None means too few pairs."""
    def direction(z, mask, coverage):
        pairs = changes = lines = 0
        for row, land, share in zip(z, mask, coverage):
            valid = land & (share == 1.) & np.isfinite(row)
            adjacent = valid[1:] & valid[:-1]
            transitions = adjacent & (row[1:] != row[:-1])
            changed = int(np.count_nonzero(transitions))
            pairs += int(adjacent.sum())
            changes += changed
            if changed >= 3:
                # A line can cross a single winding terrace edge many times. Look for
                # a third elevation beyond the two on either side of the first change.
                first = transitions.argmax()
                lines += int(np.any(valid & (row != row[first]) & (row != row[first+1])))
        return dict(pairs_count=pairs, equal_share=1-changes/pairs if pairs else None,
                    lines_with_three_changes_and_three_levels=lines)

    horizontal = direction(raw, inside, ratio)
    vertical = direction(raw.T, inside.T, ratio.T)
    both = (horizontal, vertical)
    repeated = None
    if all(d["pairs_count"] >= 100 for d in both):
        repeated = all(d["equal_share"] >= 0.8 and d["lines_with_three_changes_and_three_levels"] >= 3
                       for d in both)
    return dict(horizontal=horizontal, vertical=vertical, possible_upsampling=repeated)


def source_mean(ds, tr, shape_hw, crs, *, with_coverage=False, check_spikes_in=None):
    """Average valid elevations, optionally returning coverage. With a boundary for the
    spike check, return the average, coverage and source diagnostics from the same read."""
    from rasterio.windows import Window
    # North-up grids in the same CRS. Only the needed part is read.
    i, j = ds.index(*(tr @ (0, 0)))
    v, u = ds.index(*(tr @ (shape_hw[1], shape_hw[0])))
    i, j = max(0, i-1), max(0, j-1)
    v, u = min(ds.height, v+2), min(ds.width, u+2)
    if i >= v or j >= u:
        empty_value = np.full(shape_hw, np.nan)
        if check_spikes_in is not None:
            return empty_value, np.zeros(shape_hw), None
        return (empty_value, np.zeros(shape_hw)) if with_coverage else empty_value
    win = Window(j, i, u-j, v-i)
    info = k.valid_values(ds, win)
    if check_spikes_in is not None:
        spikes = source_spikes(info, k.grid_axes(ds.transform, win=win), check_spikes_in)
    source = dict(src_transform=ds.window_transform(win), src_crs=ds.crs)
    avg = resample(info, tr, shape_hw, crs, src_nodata=np.nan, **source)
    # If the target grid reaches far beyond the source, the averaging can drop the outermost
    # strip. Re-measure the elevation and the validity mask there.
    _edge_remeasure(info, source["src_transform"], avg, tr, ds.bounds)
    # The average of the 0/1 mask gives the valid share of the part cut by the source.
    # The part of a cell outside the source edge is missing too.
    ratio = share(np.isfinite(info).astype(float), ds.bounds, tr, shape_hw, crs,
                      original=ds.transform, starts=(i, j), info=info, avg=avg, **source)
    if check_spikes_in is not None:
        return avg, ratio, spikes
    return (avg, ratio) if with_coverage else avg


def share(weight, boundaries, tr, shape_hw, crs, *, original=None, starts=(0, 0),
              info=None, avg=None, **source):
    """Share of valid area per target cell. For tiny coverage it corrects the average too."""
    ratio = resample(weight, tr, shape_hw, crs, **source)
    dx, dy = _edge_remeasure(weight, source["src_transform"], ratio, tr, boundaries)
    ratio[np.isnan(ratio)] = 0.
    ratio *= dx
    ratio *= dy[:, None]
    if avg is not None:
        ratio[~np.isfinite(avg)] = 0.
    _edge_coverage(weight, original or source["src_transform"], tr, ratio, starts, info, avg)
    ratio[ratio > FULL_COVERAGE] = 1.
    return ratio


def covering(ratio, inside, cell):
    b = ratio[inside]
    if not b.size or not np.isfinite(b).all() or b.min() < 0 or b.max() > 1:
        raise ValueError("The area coverage is not valid.")
    part_no = b[(b > 0) & (b < 1)]
    return dict(area_m2=float(b.size*cell**2), valid_fraction=float(b.mean()),
                missing_m2=float((1-b).sum()*cell**2), empty_count=int((b == 0).sum()),
                partial_count=int(part_no.size), partial_min=float(part_no.min()) if part_no.size else None)


def coverage_grid(ratio, sigma_cells):
    """Source, smoothing window, then the full 8-neighbourhood. No mirroring at the edge."""
    if (ratio.ndim != 2 or not np.isfinite(ratio).all() or ratio.min() < 0 or ratio.max() > 1
            or not math.isfinite(sigma_cells) or sigma_cells < 0):
        raise ValueError("The source coverage or the smoothing standard deviation is not valid.")
    # The default Gaussian window is four standard deviations on each side, in whole cells.
    r = int(4*sigma_cells + .5)
    complete = ratio == 1.
    smooth_mask = (minimum_filter(complete, size=2*r+1, mode="constant", cval=0)
            if 2*r < min(ratio.shape) else np.zeros_like(complete))
    surroundings = minimum_filter(smooth_mask, size=3, mode="constant", cval=0)
    return (ratio > 0).astype(np.uint8) + complete + smooth_mask + surroundings


def requested_outer(inside, cell, buffer_m_val, examined, first_outside):
    """Number of outer cell centres in the whole requested strip, beyond the working grid too."""
    if first_outside > buffer_m_val:
        return examined
    # Only the inner bounding box is extended. No helper grid of unlimited size.
    i = np.flatnonzero(inside.any(axis=1))
    j = np.flatnonzero(inside.any(axis=0))
    place = inside[i[0]:i[-1]+1, j[0]:j[-1]+1]
    if not math.isfinite(buffer_m_val/cell):
        return None
    r = math.ceil(buffer_m_val/cell)
    if (place.shape[0]+2*r)*(place.shape[1]+2*r) > max(4_000_000, inside.size):
        return None
    separation = distance_transform_edt(~np.pad(place, r))
    return int((separation*cell <= buffer_m_val).sum()-place.sum())


def buffer_coverage(ratio, inside, cell, buffer_m_val, sigma, *, grid=False):
    """Requested and sampled strip. The distance from a cell centre is no catchment boundary."""
    if (ratio.shape != inside.shape or inside.dtype != bool or not inside.any()
            or not math.isfinite(cell) or cell <= 0 or not math.isfinite(buffer_m_val) or buffer_m_val < 0):
        raise ValueError("The buffer needs valid source coverage and a boundary on the same grid.")
    code = coverage_grid(ratio, sigma/cell)
    separation = distance_transform_edt(~inside)*cell
    out_of = ~inside & (separation <= buffer_m_val)
    incomplete = ~inside & (ratio < 1)
    empty_value = ~inside & (ratio == 0)
    i = np.flatnonzero(inside.any(axis=1))
    j = np.flatnonzero(inside.any(axis=0))
    outer = int(min(i[0]+1, j[0]+1, inside.shape[0]-i[-1], inside.shape[1]-j[-1]))
    n_items = int(out_of.sum())
    exists_flag = covering(ratio, out_of, cell) if n_items else None
    requested = requested_outer(inside, cell, buffer_m_val, n_items, outer*cell)
    outside = requested-n_items if requested is not None else None
    complete = None
    if requested:
        missing = (exists_flag["missing_m2"] if exists_flag else 0.) + outside*cell**2
        complete = dict(area_m2=requested*cell**2, missing_m2=missing,
                      valid_fraction=float(ratio[out_of].sum()/requested))
    # The weighted share is extra information only. The full window flags the smallest gap.
    ratio_s = gaussian_filter(ratio.astype(float, copy=False), sigma/cell,
                              mode="constant", cval=0.) if sigma else ratio
    valid = inside & (ratio > 0)
    info = dict(requested_m=buffer_m_val, examined_outer_count=n_items, outer_coverage=exists_flag,
                requested_outer_count=requested, off_grid_count=outside, requested_outer_coverage=complete,
                coverage_codes_inside=np.bincount(code[inside], minlength=5).tolist(),
                first_incomplete_middle_m=float(separation[incomplete].min()) if incomplete.any() else None,
                first_empty_middle_m=float(separation[empty_value].min()) if empty_value.any() else None,
                first_off_grid_middle_m=outer*cell,
                smoothing_valid_count=int(valid.sum()),
                smoothing_incomplete_count=int(np.count_nonzero(valid & (code < 3))),
                smoothing_min_source=float(ratio_s[valid].min()) if valid.any() else None)
    return (info, code) if grid else info


def normalized_gauss(z, sigma_cells):
    """G(z·m) / G(m), where every known cell has the same weight. A gap stays empty."""
    m = np.isfinite(z)
    if sigma_cells <= 0:
        return z.copy()
    number = gaussian_filter(np.where(m, z, 0.0), sigma_cells)
    weight = gaussian_filter(m.astype(float), sigma_cells)
    return np.divide(number, weight, out=np.full(z.shape, np.nan), where=m & (weight > 0))


# --- Reference comparison --------------------------------------------------------------

def _fit(x, y, d, quadratic):
    column_names = [np.ones_like(x), x, y] + ([x * x, x * y, y * y] if quadratic else [])
    A = np.column_stack(column_names)
    together, _, rank, _ = np.linalg.lstsq(A, d, rcond=None)
    if rank != A.shape[1]:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the positions of the shared cells do not determine "
                                     "the difference from the reference uniquely.")
    return together, d - A @ together


def compare_reference(cfg, ref_path, z_work, tr_work, crs, boundary, ratio):
    """Plane and quadratic fit of the difference of working DEM and reference on a 10 m grid.

    Output: dict (the `reference` part of the report). Missing file, wrong CRS, or it does not
    cover the boundary: exit code 1."""
    import rasterio
    if not ref_path.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --reference: file does not exist: {ref_path}")
    hx0, hy0, hx1, hy1 = boundary.bounds
    x0 = math.floor(hx0 / REF_GRID_M) * REF_GRID_M
    y1 = math.ceil(hy1 / REF_GRID_M) * REF_GRID_M
    nx = math.ceil((hx1 - x0) / REF_GRID_M)
    ny = math.ceil((y1 - hy0) / REF_GRID_M)
    tr = Affine(REF_GRID_M, 0.0, x0, 0.0, -REF_GRID_M, y1)
    dem10 = resample(z_work, tr, (ny, nx), crs, src_transform=tr_work, src_crs=crs,
                     src_nodata=np.nan)
    with rasterio.open(ref_path) as ds:
        _check_source(cfg, ds, "--reference")
        ref10, ref_ratio = source_mean(ds, tr, (ny, nx), crs, with_coverage=True)
    breadth = rasterio.transform.array_bounds(*z_work.shape, tr_work)
    dem_ratio = share(ratio, breadth, tr, (ny, nx), crs, src_transform=tr_work, src_crs=crs)
    grid = k.Surface(dem10, tr, crs)
    X, Y = grid.grid_xy()
    is_inside = k.rasterize_it(boundary, grid)
    good = is_inside & np.isfinite(dem10) & np.isfinite(ref10) & (dem_ratio == 1) & (ref_ratio == 1)
    if good.sum() < REF_MIN_CELLS:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --reference: only {int(good.sum())} shared, fully "
                                     f"covered {REF_GRID_M:g} m cells inside the boundary. "
                                     "Too little shared data.")
    # Centred coordinates (m from the mean, for numerical stability).
    x = X[good] - X[good].mean()
    y = Y[good] - Y[good].mean()
    d = dem10[good] - ref10[good]
    # Plane fit, outlier cells excluded, fit again.
    _, r = _fit(x, y, d, False)
    sz = float(np.std(r))
    keep_mask = np.abs(r) <= max(REF_OUTLIER_STD * sz, REF_OUTLIER_MIN_M)
    x, y, d = x[keep_mask], y[keep_mask], d[keep_mask]
    flat, r_flat = _fit(x, y, d, False)
    second_set, r_secondary = _fit(x, y, d, True)
    trough_term = second_set[3] * x * x + second_set[4] * x * y + second_set[5] * y * y
    tilt = 100.0 * math.hypot(flat[1], flat[2])
    # Direction in which the DEM − reference difference grows (degrees clockwise from north).
    direction = math.degrees(math.atan2(flat[1], flat[2])) % 360.0 if tilt > 0 else float("nan")
    boundary_tilt = k.value(cfg, "dem.reference_max_tilt_pct")
    return {
        "file_path": str(ref_path),
        "grid_m": REF_GRID_M,
        "cells_count": int(good.sum()),
        "incomplete_count": int((is_inside & ~good).sum()),
        "work_incomplete_count": int((is_inside & (dem_ratio < 1)).sum()),
        "reference_incomplete_count": int((is_inside & (ref_ratio < 1)).sum()),
        "excluded_count": int((~keep_mask).sum()),
        "mean_diff_m": float(np.mean(d)),
        "flat_tilt_pct": tilt,
        "flat_direction_deg": direction,
        "flat_residual_std_m": float(np.std(r_flat)),
        "quadratic_residual_std_m": float(np.std(r_secondary)),
        "trough_m": float(trough_term.max() - trough_term.min()),
        "tilt_ok": bool(tilt <= boundary_tilt),
    }


def _log(cfg, topic):
    """Example decision log path to write in: <decision_log_dir>/YYYY-MM-DD-<topic>.md."""
    return f"{k.value(cfg, 'project.decision_log_dir')}/YYYY-MM-DD-{topic}.md"


# --- Boundary reprojection -------------------------------------------------------------------

def _boundary_operation(source_crs, target_crs, union_geom, flags):
    """One loggable operation for the whole boundary, chosen for the location of the field."""
    from pyproj import CRS, Transformer
    from pyproj.aoi import AreaOfInterest
    from pyproj.exceptions import ProjError
    from pyproj.transformer import TransformerGroup

    area_val = CRS.from_user_input(target_crs).area_of_use
    place = None
    try:
        wgs = Transformer.from_crs(source_crs, 4326, always_xy=True, allow_ballpark=False)
        ny, d, east_lon, e = wgs.transform_bounds(*union_geom.bounds, errcheck=True)
        if -180 <= ny < east_lon <= 180 and -90 <= d < e <= 90:
            place = AreaOfInterest(ny, d, east_lon, e)
    except ProjError:
        # An exact conversion between the two local CRSs can still exist.
        pass
    inside = None
    if area_val and place:
        length = (area_val.west <= ny and east_lon <= area_val.east if area_val.west <= area_val.east
                 else area_val.west <= ny or east_lon <= area_val.east)
        inside = length and area_val.south <= d and e <= area_val.north
        if not inside:
            flags.append("The boundary reaches outside the recommended area of use of the target CRS. "
                            "Check the axis order and the choice of CRS.")
    else:
        flags.append("The recommended area of use of the target CRS cannot be checked.")

    # The first available operation, as ranked by PROJ, is used for every vertex.
    group = TransformerGroup(source_crs, target_crs, always_xy=True, allow_ballpark=False,
                               area_of_interest=place if inside is not False else None)
    if not group.transformers:
        k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: no usable reprojection without an "
                                     "approximate datum transformation. Check the CRS data and "
                                     "the PROJ grid files.")
    operation = group.transformers[0]
    if not group.best_available:
        flags.append("The operation PROJ recommends first is not available. Check the grid files "
                        "and the accuracy of the chosen operation.")
    if operation.accuracy < 0:
        flags.append("The accuracy of the reprojection is unknown. Check it on known points.")
    return operation, {"operation": operation.description, "definition": operation.definition,
                     "accuracy_m": operation.accuracy if operation.accuracy >= 0 else None,
                     "best_reachable": group.best_available, "within_validity_area": inside}


def _prepare_boundary(cfg, source):
    """The boundary merged in the source CRS, and the report. Writes no file yet."""
    import pyogrio
    import shapely
    from pyproj.exceptions import ProjError

    f, _, layer_name = str(source).partition("|")
    f = Path(f)
    if not f.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --boundary-source: file does not exist: {f}")
    try:
        df = pyogrio.read_dataframe(f, layer=k.spatial_layer_name(f, layer_name, "--boundary-source"))
    except (pyogrio.errors.DataSourceError, pyogrio.errors.DataLayerError, ProjError) as error:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --boundary-source: the layer cannot be read: {error}")
    if df.crs is None:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --boundary-source: the file {f} has no CRS "
                                     "information; set the CRS in the source (QGIS: Set layer "
                                     "CRS), or reproject it yourself.")
    if any(g is None or g.is_empty or g.geom_type not in ("Polygon", "MultiPolygon")
           or not g.is_valid or not np.isfinite(g.area) or g.area <= 0 for g in df.geometry):
        k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: every record needs a valid polygon.")
    polygon_list = [shapely.force_2d(g) for g in df.geometry]
    if not polygon_list:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --boundary-source: there is no polygon in {f}.")
    target_crs = k.value(cfg, "project.crs")
    flags = []
    # Different vertices of a shared edge, projected separately, could leave a narrow hole.
    original = shapely.union_all(polygon_list)
    try:
        operation, log = _boundary_operation(df.crs, target_crs, original, flags)

        def project_onto(xy):
            return np.column_stack(operation.transform(*xy.T, errcheck=True))

        # The individual projections are only for the area sum; the boundary uses the union.
        projected = shapely.transform([original, *polygon_list], project_onto)
    except ProjError as error:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --boundary-source: the reprojection failed: {error}")
    if not (shapely.is_valid(projected) & np.isfinite(shapely.area(projected))
            & (shapely.area(projected) > 0)).all():
        k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: the reprojected polygon is not valid.")
    union_geom = projected[0]
    rounded = shapely.transform(union_geom, lambda c: np.round(c, 3))
    if rounded.is_empty or not rounded.is_valid or rounded.area <= 0:
        k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: the boundary rounded to millimetres "
                                     "is not valid. Check the narrow necks and the small parts.")
    parts_list = shapely.get_parts(rounded)
    source_parts = len(shapely.get_parts(polygon_list))
    if source_parts > 1:
        flags.append(f"The boundary holds all parcels of the layer ({len(polygon_list)} "
                        f"records, {source_parts} polygons). Check the selection.")
    # Overlap is checked in the source CRS, so that edge curvature gives no false flag.
    if not math.isclose(math.fsum(g.area for g in polygon_list), original.area, rel_tol=1e-10):
        flags.append("The source parcels overlap each other. The common part counts once.")
    target, target_layer = _boundary_target(cfg, f)
    return rounded, {
        "source": str(source), "source_crs": str(df.crs), "target": f"{target}|{target_layer}",
        "target_crs": target_crs, "source_polygon_count": len(polygon_list), "source_parts_count": source_parts,
        "source_area_sum_m2": math.fsum(shapely.area(projected[1:])),
        "parts_count": len(parts_list), "holes_count": sum(len(g.interiors) for g in parts_list),
        "area_m2": float(rounded.area), "reprojection": log, "warning": flags,
        "saved": False,
    }


def _boundary_target(cfg, f):
    """Only a new layer may be written, apart from the source file."""
    import pyogrio

    target, _, target_layer = str(k.value(cfg, "project.boundary")).partition("|")
    target = Path(target)
    if target.suffix.lower() != ".gpkg":
        k.exit_with(k.CODE_BAD_INPUT, f"Error: --boundary-source: project.boundary ({target}) is not a "
                                     "GPKG; change it, for example to \"data/boundary.gpkg|boundary\".")
    if target.exists():
        if target.samefile(f):
            k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: the target must not be the source file.")
        if (target_layer or "boundary").casefold() in {r.casefold() for r, _ in pyogrio.list_layers(target)}:
            k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: the target layer already exists. Set a "
                                         "new project.boundary layer or leave out --boundary-source.")
        if not target_layer:
            k.exit_with(k.CODE_BAD_INPUT, "Error: --boundary-source: the file exists, so name the target "
                                         "layer in the value of project.boundary (file|layer).")
    return target, target_layer or "boundary"


def _write_boundary(cfg, boundary, info):
    target, layer_name = _boundary_target(cfg, Path(info["source"].partition("|")[0]))
    k.write_gpkg(target, layer_name, [{"id": "H1", "source": info["source"],
                            "area_m2": info["area_m2"]}], [boundary], info["target_crs"])
    info["saved"] = True


def reproject_boundary(cfg, source):
    """Vector conversion on its own with a loaded configuration, without the DEM check."""
    boundary, info = _prepare_boundary(cfg, source)
    _write_boundary(cfg, boundary, info)
    return info


# --- Main program ------------------------------------------------------------------------

def main(argv=None):
    import rasterio
    from shapely.geometry import box

    ap = k.base_cli("Step 01: working DEM, slope, and a check that the DEM is fit to plan on. "
                           "DEM and reference elevations must be in metres. If the band has no "
                           "unit, check this in the description of the source.")
    ap.add_argument("--reference", default=None,
                    help="independent reference DEM (GeoTIFF, in the project CRS)")
    ap.add_argument("--boundary-source", default=None,
                    help="boundary source in another CRS (GeoJSON, KML, GPKG; \"file|layer\" "
                         "works too): the union of the polygons in project.crs is written to a "
                         "new layer at project.boundary if the step succeeds")
    a = ap.parse_args(argv)
    try:
        sys.stdout.reconfigure(line_buffering=True)   # the error message ends up at the end of the output
    except (AttributeError, ValueError):
        pass
    cfg = k.load_config(a.config)
    if k._epsg(k.value(cfg, "project.crs"))[0] == 3857:
        print("Warning: Web Mercator can distort distances and areas strongly. "
              "Choose a CRS suited to the site.", file=sys.stderr)
    path_of = k.file_paths(cfg, sources=(a.config, a.reference, a.boundary_source))
    crs = k.value(cfg, "project.crs")
    cell = float(k.value(cfg, "dem.work_grid_m"))
    max_cell = float(k.value(cfg, "dem.max_cell_size_m"))
    sigma = float(k.value(cfg, "dem.smoothing_sigma_m"))
    buffer_m_val = float(k.value(cfg, "dem.buffer_m"))
    min_cover = float(k.value(cfg, "dem.min_coverage_share"))
    for title, v in (("dem.work_grid_m", cell), ("dem.max_cell_size_m", max_cell),
                   ("dem.smoothing_sigma_m", sigma), ("dem.buffer_m", buffer_m_val),
                   ("dem.min_coverage_share", min_cover)):
        if not math.isfinite(v) or v < 0 or (v == 0 and title in ("dem.work_grid_m",
                                                                  "dem.max_cell_size_m")):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: the value of {title} is not valid: {v}")

    # (1) CRS and cell size.
    if not path_of.source_dem.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: project.dem: file does not exist: {path_of.source_dem}")
    boundary_prep = None
    if a.boundary_source:
        boundary, boundary_prep = _prepare_boundary(cfg, a.boundary_source)
        for flag in boundary_prep["warning"]:
            print(f"Warning: {flag}", file=sys.stderr)
        if not a.quiet:
            print(f"Boundary: {boundary_prep['source']} ({boundary_prep['source_crs']}, "
                  f"{boundary_prep['source_parts_count']} polygon(s)) → {boundary_prep['target']} "
                  f"({boundary_prep['target_crs']}), {k.number(boundary_prep['area_m2'] / 10000.0, 2)} ha, "
                  f"{boundary_prep['parts_count']} part(s), {boundary_prep['holes_count']} inner hole(s)")
    else:
        boundary = k.read_boundary(cfg)
    with rasterio.open(path_of.source_dem) as ds:
        source_cell_xy = _check_source(cfg, ds, "project.dem")
        source_cell = max(source_cell_xy)
        if source_cell > max_cell + 1e-9:
            k.exit_with(k.CODE_BAD_INPUT,
                    f"Error: project.dem: the cell size is {k.number(source_cell, 3)} m, above "
                    f"dem.max_cell_size_m = {k.number(max_cell, 3)} m.")
        # The two bounding boxes can overlap even when the DEM falls into a hole.
        if boundary.intersection(box(*ds.bounds)).area <= 0:
            k.exit_with(k.CODE_BAD_INPUT, "Error: the boundary is outside the DEM extent. "
                                         "Check the CRS and the coordinate order.")
        # (2) Window and averaging resampling to the working grid.
        tr, shape_hw = work_grid(tuple(ds.bounds), source_cell_xy, boundary.bounds, buffer_m_val, cell)
        raw, ratio, spikes = source_mean(ds, tr, shape_hw, crs, check_spikes_in=boundary)
        source_type = ds.dtypes[0]

    inside = k.rasterize_it(boundary, k.Surface(raw, tr, crs))
    if not inside.any():
        k.exit_with(k.CODE_BAD_INPUT, "Error: project.boundary: no working grid cell lies inside the "
                                     "boundary.")
    repeats = working_grid_repeats(raw, inside, ratio)

    # (3) Normalised Gaussian smoothing, (4) slope.
    smoothed = normalized_gauss(raw, sigma / cell)
    surface = k.Surface(smoothed, tr, crs)
    slope = 100.0 * surface.slope

    # (5) Coverage, (6) noise estimate, elevation and slope statistics inside the boundary.
    valid = inside & np.isfinite(smoothed)
    coverage_share = float(valid.sum() / inside.sum())
    noise = float(np.std((raw - smoothed)[valid])) if valid.any() else float("nan")
    slope_in = slope[inside & np.isfinite(slope)]
    zb = smoothed[valid]
    statistics = {
        "z_min_m": float(zb.min()) if zb.size else float("nan"),
        "z_max_m": float(zb.max()) if zb.size else float("nan"),
        "slope_mean_pct": float(slope_in.mean()) if slope_in.size else float("nan"),
        "slope_p90_pct": float(np.percentile(slope_in, 90)) if slope_in.size else float("nan"),
    }

    # (7) Reference.
    ref = None
    if a.reference:
        ref = compare_reference(cfg, Path(a.reference), raw, tr, crs, boundary, ratio)

    # (8) Missing configuration values, decision.
    all_absent = k.missing_values(cfg)
    absent = [h for h in all_absent if h.partition(".")[0] not in OPTIONAL_SECTIONS]
    absent_opt = [h for h in all_absent if h not in absent]
    decision = k.decision(cfg, DECISION)
    accepted = decision is not None and decision is not False

    source_coverage = covering(ratio, inside, cell)
    cover_ok = min(coverage_share, source_coverage["valid_fraction"]) >= min_cover
    ref_reason = ref is None or ref["tilt_ok"]
    todos = []
    if absent:
        first = absent[0]
        todos.append("Missing configuration values (ask the project owner for them): "
                       + ", ".join(absent) + ". They go into the parameter tables, not into the "
                       "[decisions] table. Form, in the "
                       f"[{first.partition('.')[0]}] table:\n"
                       f"  {first.partition('.')[2]} = {{ value = <number>, basis = "
                       f"\"Project decision\", rule = \"{k.source(cfg, first)[1]}\", decision = "
                       f"\"{_log(cfg, 'machines-row_spacing')}\" }}")
    if not accepted:
        todos.append(
            "The acceptance of the DEM (decisions.dem_accepted) is missing. Options: accept it as "
            "good enough for a concept; have the DEM corrected; ask for a new survey with ground "
            "control points. Measured: "
            f"cell {k.number(source_cell, 3)} m, noise {k.number(noise * 100, 1)} cm"
            + (f", tilt against the reference {k.percent(ref['flat_tilt_pct'], 3)}, trough "
               f"{k.number(ref['trough_m'], 3)} m" if ref else "") + ". Write it into the [decisions] "
            "table (true, or a text saying how it was accepted):\n"
            f"  dem_accepted = {{ value = true, decision = \"{_log(cfg, 'dem-acceptance')}\" }}")
    if not ref_reason and not accepted:
        todos.append(
            f"The tilt measured from the reference is {k.percent(ref['flat_tilt_pct'], 3)} > "
            f"dem.reference_max_tilt_pct = "
            f"{k.percent(k.value(cfg, 'dem.reference_max_tilt_pct'), 3)} (H-24, H-41).")
    failed = []
    if not cover_ok:
        failed.append(f"Incomplete coverage inside the boundary. Working cells: {k.number(coverage_share, 6)}, "
                      f"source area: {k.number(source_coverage['valid_fraction'], 6)}, "
                      f"dem.min_coverage_share = {k.number(min_cover, 6)} (T-56).")
    warning = []
    if spikes and spikes["count"]:
        x, y = spikes["max_gap_xy"]
        features = "isolated peak or pit" if spikes["count"] == 1 else "isolated peaks or pits"
        warning.append(
            f"The source DEM has {spikes['count']} {features} before averaging. "
            f"The largest step is about {spikes['max_gap_m']:.2f} m from the closest of eight neighbouring elevations. "
            f"Check the ground at x = {x:.2f}, y = {y:.2f} ({crs}) against the source survey.")
    if repeats["possible_upsampling"]:
        warning.append(
            "Elevations repeat in blocks in both directions on the working grid before smoothing. "
            "A coarser grid may have been copied to smaller cells. Check the native survey grid "
            "before relying on fine detail.")
    # The older field measures bounding boxes only. Gaps inside the grid are measured separately.
    strip_zone, coverage = buffer_coverage(ratio, inside, cell, buffer_m_val, sigma, grid=True)
    if strip_zone["requested_outer_count"] is None:
        warning.append("The whole requested outer strip is too large for the helper grid. Its "
                              "coverage is unknown; only the existing working grid was measured.")
    elif strip_zone["off_grid_count"]:
        warning.append(f"{strip_zone['off_grid_count']} of the {strip_zone['requested_outer_count']} "
                              "cells of the requested outer strip are outside the working grid.")
    hx0, hy0, hx1, hy1 = boundary.bounds
    real_buffer = min(hx0 - tr.c, tr.c + tr.a * shape_hw[1] - hx1,
                        hy0 - (tr.f + tr.e * shape_hw[0]), tr.f - hy1)
    if real_buffer < buffer_m_val - cell or strip_zone["first_off_grid_middle_m"] <= buffer_m_val:
        warning.append(
            f"On at least one side the edge of the working grid is only {k.number(real_buffer, 1)} m away (dem.buffer_m = "
            f"{k.number(buffer_m_val, 0)} m). Runoff from outside is only partly visible (T-7). "
            "Check the upper edge after heavy rain.")
    if strip_zone["first_incomplete_middle_m"] is not None and strip_zone["first_incomplete_middle_m"] <= buffer_m_val:
        warning.append(
            f"In the outer strip the first gap is {k.number(strip_zone['first_incomplete_middle_m'], 2)} m "
            "from the nearest cell inside the land, measured between centres. Check where water enters the land.")
    n_items = strip_zone["coverage_codes_inside"]
    if sum(n_items[:4]):
        warning.append(
            f"Inside the land, {n_items[0]} cells have no elevation and {n_items[1]} have partial coverage. "
            f"Another {n_items[2]} have full coverage but an incomplete smoothing window. "
            f"Cells without the full neighbourhood checked for slope (0–3): {sum(n_items[:4])}. "
            "This total includes the preceding counts. "
            "Look at the coverage.tif layer. Check the gradient of nearby rows in the field.")
    if not ref_reason and accepted:
        warning.append(
            f"The tilt measured from the reference is {k.percent(ref['flat_tilt_pct'], 3)}, above the "
            "limit before rounding. Continuing because decisions.dem_accepted is set. Check levels on site.")
    code = (k.CODE_DECISION_NEEDED if todos else
           k.CODE_CONDITION_FAILED if failed else k.CODE_DONE)

    # The diagnostic rasters are written for codes 2 and 3 too.
    surface.write_grid(path_of.work_dem)
    surface.write_grid(path_of.slope_raster, slope)
    surface.write_grid(path_of.coverage_raster, coverage)
    if boundary_prep:
        if code == k.CODE_DONE:
            _write_boundary(cfg, boundary, boundary_prep)
        else:
            warning.append("The target layer of the boundary was not written yet. Give "
                                  "--boundary-source again when you repeat the step.")

    report = {
        "step": STEP,
        "code": code,
        "dem": {"source": str(path_of.source_dem), "source_cell_size_m": source_cell,
                "source_cell_xy_m": list(source_cell_xy),
                "source_dtype": source_type, "work_cell_size_m": cell,
                "grid_row_col": list(shape_hw),
                "extent": [tr.c, tr.f + tr.e * shape_hw[0], tr.c + tr.a * shape_hw[1], tr.f],
                "real_buffer_m": real_buffer,
                "boundary_cells_count": int(inside.sum()), "valid_cells_count": int(valid.sum())},
        "coverage_share": coverage_share,
        "source_coverage": source_coverage,
        "buffer_coverage_share": strip_zone,
        "noise_std_m": noise,
        "source_spikes": spikes,
        "working_grid_repeats": repeats,
        "statistics": statistics,
        "reference": ref,
        "boundary_preparation": boundary_prep,
        "missing_keys": absent,
        "missing_optional": absent_opt,
        "decision_dem_accepted": decision,
        "conditions": {"crs_label": True, "cell_size": True, "coverage_share": cover_ok,
                       "reference": ref_reason, "configuration": not absent,
                       "decision": accepted},
        "todos": todos,
        "failed": failed,
        "warning": warning,
        "output_files": [str(path_of.work_dem), str(path_of.slope_raster), str(path_of.coverage_raster)],
        "config": k.config_digest(cfg, CONFIG_KEYS),
    }
    report_path = k.write_report(cfg, STEP, report)

    input_files = [str(path_of.source_dem)]
    if boundary_prep:
        input_files.append(boundary_prep["source"])
    if not boundary_prep or boundary_prep["saved"]:
        input_files.append(str(k.value(cfg, "project.boundary")))
    if a.reference:
        input_files.append(str(a.reference))
    open = " ".join(todos) if todos else None
    summary = {"grid_sha256": k.grid_fingerprint(path_of), "nodata_values_checked": True,
                 "rasters": [str(path_of.source_dem)] + ([str(a.reference)] if a.reference else []),
                 "coverage_share": round(coverage_share, 4), "noise_std_m": round(noise, 4),
                 "slope_mean_pct": round(statistics["slope_mean_pct"], 4),
                 "reference_tilt_pct":
                     None if ref is None else round(ref["flat_tilt_pct"], 4)}
    k.update_status(cfg, STEP, code, input_files, CONFIG_KEYS, [DECISION],
                      [*report["output_files"], str(report_path)], summary, open)

    # Summary for the user.
    if not a.quiet:
        print(f"Source DEM: {path_of.source_dem} (cell {k.number(source_cell, 3)} m, "
              f"{source_type})")
        print(f"Working DEM: {path_of.work_dem} (cell {k.number(cell, 2)} m, {shape_hw[0]} × {shape_hw[1]} "
              f"cells, smoothing σ = {k.number(sigma, 1)} m, buffer {k.number(buffer_m_val, 0)} m)")
        print(f"Coverage: {path_of.coverage_raster} (0–4). Inner cell count per code: {strip_zone['coverage_codes_inside']}.")
        print(f"Slope: {path_of.slope_raster}; mean inside the boundary "
              f"{k.percent(statistics['slope_mean_pct'])}, p90 "
              f"{k.percent(statistics['slope_p90_pct'])}")
        print(f"Elevation inside the boundary: {k.number(statistics['z_min_m'])}–"
              f"{k.number(statistics['z_max_m'])} m")
        print(f"Valid working cells: {k.number(coverage_share, 6)}, "
              f"source coverage: {k.number(source_coverage['valid_fraction'], 6)} "
              f"(limit {k.number(min_cover, 4)}, T-56).")
        print(f"Missing source area: {k.number(source_coverage['missing_m2'], 3)} m², "
              f"partly covered cells: {source_coverage['partial_count']}.")
        print(f"Noise estimate (std. dev. of unsmoothed − smoothed): {k.number(noise * 100, 1)} cm")
        if ref:
            print(f"Reference ({ref['file_path']}, {k.number(REF_GRID_M, 0)} m grid, "
                  f"{ref['cells_count']} full cells, {ref['incomplete_count']} incomplete, "
                  f"{ref['excluded_count']} outliers excluded): tilt "
                  f"{k.percent(ref['flat_tilt_pct'], 3)} (direction "
                  f"{k.number(ref['flat_direction_deg'], 0)}°, limit "
                  f"{k.percent(k.value(cfg, 'dem.reference_max_tilt_pct'), 2)}), "
                  f"residual std. dev. {k.number(ref['flat_residual_std_m'], 3)} m, trough "
                  f"{k.number(ref['trough_m'], 3)} m")
        for key_of, e in report["config"].items():
            if key_of.startswith("dem."):
                print(f"  {key_of} = {e['value']} ({e['basis']}; {e['rule']})")
        print(f"Report: {report_path}")
    if absent_opt and not a.quiet:
        print("Still missing for the optional step 08: " + ", ".join(absent_opt) + ".")
    sys.stdout.flush()
    if warning or failed or todos:
        print("=" * 72)
    for row_line in warning:
        print(f"Warning: {row_line}")
    for row_line in failed:
        print(f"Not met: {row_line}")
    for row_line in todos:
        print(f"Decision needed: {row_line}")
    print({k.CODE_DONE: "Step 01 done (0).",
           k.CODE_CONDITION_FAILED: "Step 01: a measurable condition was not met (2).",
           k.CODE_DECISION_NEEDED: "Step 01 stopped (decision needed) (3)."}[code])
    return code


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
