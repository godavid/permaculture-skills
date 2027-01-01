"""Experimental contour plow passes in the gaps left between tree rows and inter-row passes."""
import math

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from affine import Affine

import draw_bundles as kt
import common as k
import draw_passes as m

TARGET_M = 20.0


def _candidates(dem, cell_area, p, log):
    """Smooth on the DEM around the patch, trim at the patch edge. No straight extension, and no
    straightening: a fill pass has no neighbour to run parallel to, so it follows the contour."""
    p.extension = p.straightness = 0.
    for patch in kt.polygon_parts(cell_area):
        if patch.length < p.min_row:
            continue
        x0, y0, x1, y1 = patch.bounds
        # The Gaussian smoothing needs neighbours beyond both ends of the patch.
        ra = math.ceil(4 * p.sigma / dem.cell) + 1
        i, j = dem.pixel(x0, y1)
        a, b = dem.pixel(x1, y0)
        i, j = max(0, math.floor(i) - ra), max(0, math.floor(j) - ra)
        z = dem.z[i:max(0, math.ceil(a) + ra), j:max(0, math.ceil(b) + ra)]
        if min(z.shape) < 2:
            log["without_contour_m2"] += patch.area
            continue
        f = k.Surface(z, dem.transform @ Affine.translation(j, i), dem.crs)
        local = z[k.rasterize_it(patch, f, all_touched=True) & np.isfinite(z)]
        if not local.size or np.ptp(local) == 0:
            log["without_contour_m2"] += patch.area
            continue
        # On a gentle slope, search at least as densely as the sampling step.
        n = math.ceil(max(np.ptp(local) / p.contour_interval, math.hypot(x1-x0, y1-y0) / p.step))
        for level in np.linspace(local.min(), local.max(), n + 2)[1:-1]:
            for v in k.contours(f, level):
                if v.length < p.min_row or not v.intersects(patch):
                    continue
                guide = kt.smooth_guide(v, p)
                yield from k.pieces(guide.intersection(patch))


def _measure(g, dem, p, skip, continuous=False):
    """After trimming, measure curves and original elevation from the piece's own start point."""
    if g.length < p.min_row:
        m.skip_it(skip, "short", g.length)
        return
    if not g.is_valid or not g.is_simple or g.is_closed:
        m.skip_it(skip, "faulty_or_closed", g.length)
        return
    for part_no in m.cut_curve(g, p.r_machine, p.min_row, m.STEPS, skip, continuous=continuous):
        pattern = k.sampling_step(dem, part_no, p.step)
        _, gradient = k.window_gradient(pattern, p.win)
        if not np.isfinite(pattern["z"]).all() or not gradient.size:
            m.skip_it(skip, "incomplete_elevation_or_window", part_no.length)
            continue
        p90 = float(np.percentile(np.abs(gradient), 90)) * 100
        if not p.flag_only and (p90 > p.T_metrics or max(abs(gradient)) * 100 > p.Tm_metrics):
            m.skip_it(skip, "gradient", part_no.length)
            continue
        yield part_no, p90


def fill_gaps(rows, passes, workable, forbidden, dem, cfg, pass_spacing, *, gap_m=10., continuous=False):
    """Append the fill passes after the existing ones. The caller re-measures valleys on the full plan.

    Gain in machine cells farther than 20 m decides first, then length and lower p90 gradient.
    Skipped lengths refer to overlapping candidates. offset_m is zero here because there is no
    parent row. pass_spacing_m is the spacing of the inter-row trial; gap_m is the minimum
    distance for the fill passes.
    """
    m.metric_projection(rows.crs)
    if rows.crs != passes.crs or rows.crs != dem.crs:
        raise ValueError("The tree rows, the passes and the DEM use different CRS.")
    p = kt.parameters(cfg)
    if not all(math.isfinite(x) and x > 0 for x in (
            pass_spacing, gap_m, p.step, p.sigma, p.contour_interval, p.min_row, p.machine_width, p.r_machine, p.win)):
        raise ValueError("The gap and the design dimensions must be positive, finite numbers.")
    if gap_m < max(pass_spacing, p.machine_width / 2):
        raise ValueError("The gap must not be smaller than the pass spacing or half the machine width.")
    for df in (rows, passes):
        if (not df.id.is_unique or df.id.isna().any() or not df.is_valid.all()
                or df.is_empty.any() or not (df.geom_type == "LineString").all()):
            raise ValueError("Filling needs valid lines with unique IDs.")
    if not workable.is_valid or not forbidden.is_valid:
        raise ValueError("The workable or the forbidden area is invalid.")
    p.min_row = max(m.MIN_REMAINDER_M, p.min_row)
    base = [*rows.geometry, *passes.geometry]
    free_area = workable.difference(forbidden)
    rim = free_area.boundary
    # The middle of a buffer chord must also keep the required distance.
    ra = (gap_m + 1e-6) / math.cos(math.pi / 128)
    half_machine = p.machine_width / 2
    inside = free_area.buffer(-(half_machine + 1e-6) / math.cos(math.pi / 128), quad_segs=32)
    cell_area = inside.difference(shapely.union_all(shapely.buffer(base, ra, quad_segs=32)))
    skip = {}
    log = dict(gap_m=float(gap_m), free_m2=cell_area.area, without_contour_m2=0.,
                 skip=skip, added_count=0, added_length_m=0.)
    candidates = []
    for v in _candidates(dem, cell_area, p, log):
        for g in m.cut_rim(v, rim, half_machine, skip):
            candidates.extend(_measure(g, dem, p, skip, continuous))
    if not candidates:
        return passes.copy(), log

    # Ranking looks at the workable area including the forbidden headlands.
    # The chord of a round end-cap buffer could wrongly mark nearby points as far.
    i, j, separation = k.line_dist(dem, workable, base)
    i, j = i[separation > TARGET_M], j[separation > TARGET_M]
    points = shapely.STRtree(shapely.points(*(dem.transform @ (j + .5, i + .5))))
    is_missing = np.ones(len(i), dtype=bool)

    def score(g, p90):
        return g, p90, points.query(g, predicate="dwithin", distance=TARGET_M)

    def sequence(mark):
        g, p90, idx = mark
        return np.count_nonzero(is_missing[idx]), round(g.length, 3), -p90

    row_line = [score(*j) for j in candidates]
    ids_taken = set(passes.id) | set(rows.id)
    seq_no = 0
    new = []
    while row_line:
        g, _, idx = row_line.pop(max(range(len(row_line)), key=lambda i: sequence(row_line[i])))
        if not is_missing[idx].any():
            # None of the other candidates reaches a new far cell either.
            m.skip_it(skip, "no_gain", g.length)
            for v, _, _ in row_line:
                m.skip_it(skip, "no_gain", v.length)
            break
        # Check on the real lines too, because a polygon buffer can simplify.
        if not free_area.covers(g) or g.distance(rim) < half_machine:
            m.skip_it(skip, "outside_workable_strip", g.length)
            continue
        if base and shapely.distance(base, g).min() < gap_m:
            m.skip_it(skip, "too_close", g.length)
            continue
        seq_no += 1
        while f"h{seq_no:04d}" in ids_taken:
            seq_no += 1
        new.append(dict(id=f"h{seq_no:04d}", row_a="gap", row_b="gap", offset_m=0.,
                       pass_spacing_m=pass_spacing, length_m=g.length, geometry=g))
        base.append(g)
        is_missing[idx] = False
        # The free end of a colliding candidate can still be a separate, re-measured pass.
        strip_zone = g.buffer(ra, quad_segs=32)
        onward = []
        for mark in row_line:
            v = mark[0]
            if not v.intersects(strip_zone):
                onward.append(mark)
                continue
            stays = v.difference(strip_zone)
            m.skip_it(skip, "occupied", v.length - stays.length)
            for piece in k.pieces(stays):
                onward.extend(score(*j) for j in _measure(piece, dem, p, skip, continuous))
        row_line = onward
    if not new:
        return passes.copy(), log
    log.update(added_count=len(new), added_length_m=sum(x["length_m"] for x in new))
    return pd.concat([passes, gpd.GeoDataFrame(new, crs=passes.crs)], ignore_index=True), log
