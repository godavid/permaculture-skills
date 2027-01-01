"""Diagnose two-sided falls along finished rows. They do not establish water storage or ponding."""
import math

import geopandas as gpd
import numpy as np
from scipy.optimize import brentq
from scipy.signal import find_peaks
from shapely.geometry import Point

import common as k
from check_ridge_flow import cross_section


def _stations(s, a, b, half, finite, xy, surface):
    """Prefer the centre of a flat bottom. If it fails, try the strongest two-sided rise."""
    mid = (s[a] + s[b]) / 2
    yield mid
    if a == b or s[b] - s[a] >= 2 * half:
        return
    lo, hi = max(s[a], half), min(s[b], s[-1] - half)
    if hi < lo:
        return
    # Each end of the window moves monotonically in height between successive
    # extrema or grid crossings. The smaller height can peak at a cut or where
    # the two heights agree, even if that station is between samples.
    cuts = np.unique(np.clip(np.r_[s - half, s + half], lo, hi))

    def heights(t):
        return surface.z_xy(*xy(t).T)

    def difference(t):
        left, right = heights([t - half, t + half])
        return left - right

    delta = heights(cuts - half) - heights(cuts + half)
    extra = []
    for i in np.flatnonzero(delta[:-1] * delta[1:] < 0):
        first, last = s.searchsorted([cuts[i] - half, cuts[i + 1] + half])
        if finite[first:last].all():
            extra.append(brentq(difference, cuts[i], cuts[i + 1]))
    at = np.r_[cuts, extra]
    lower = np.minimum(heights(at - half), heights(at + half))
    x, y = xy(at).T
    for i in np.lexsort((y, x, abs(at - mid).round(9), -lower.round(9))):
        if np.isfinite(lower[i]):
            yield at[i]


def row_lows(rows, surface, window_m, step_m, min_pct):
    """Return one point per trough with a measurable rise over each half of the window.

    Chainage runs from the first vertex. Left and right refer to earlier and later stations.
    The minimum rise also separates distinct troughs from small ripples in one bottom.
    """
    if not all(math.isfinite(x) and x > 0 for x in (window_m, step_m, min_pct)):
        raise ValueError("The window, sample step and minimum gradient must be positive and finite.")
    cfg = {"project": {"crs": rows.crs}}
    k.check_project_crs(cfg)
    error = k.crs_error(cfg, surface.crs, "Working DEM")
    if error:
        raise ValueError(error)

    half = window_m / 2
    rise = half * min_pct / 100
    records = []
    for row_id, line in zip(rows.id, rows.geometry):
        if line.length < window_m - 1e-9:
            continue
        # Split at vertices and grid crossings too. An interior sample in each interpolation
        # square detects missing data even when the requested step would jump over it.
        cuts = np.linspace(0, line.length, math.ceil(line.length / step_m) + 1)
        edges, xy = cross_section(surface, line, np.r_[cuts, half, line.length - half])
        s = np.empty(2 * len(edges) - 1)
        s[::2], s[1::2] = edges, (edges[:-1] + edges[1:]) / 2
        z = surface.z_xy(*xy(s).T)
        # On each straight piece the bilinear surface is a quadratic. Its derivative
        # in the fraction along the piece is linear. Include both troughs and crests:
        # an interior crest can separate two otherwise indistinguishable lows.
        left, middle, right = z[:-2:2], z[1::2], z[2::2]
        d0, d1 = 4 * middle - 3 * left - right, 3 * right + left - 4 * middle
        turn = (d0 * d1 < 0) & np.isfinite(d0) & np.isfinite(d1)
        if turn.any():
            fraction = d0[turn] / (d0[turn] - d1[turn])
            extremum = edges[:-1][turn] + fraction * np.diff(edges)[turn]
            s = np.unique(np.r_[s, extremum])
            z = surface.z_xy(*xy(s).T)
        finite = np.isfinite(z)
        # Ignore roundoff on level ground. Use the midpoint of the true plateau, even
        # when the samples on its two sides are unevenly spaced.
        _, peaks = find_peaks(np.where(finite, -z.round(9), -np.inf), plateau_size=1)
        previous = None
        for a, b in zip(peaks["left_edges"], peaks["right_edges"]):
            for at in _stations(s, a, b, half, finite, xy, surface):
                if at < half - 1e-9 or at > s[-1] - half + 1e-9:
                    continue
                lo, hi = s.searchsorted([at - half, at + half])
                if not finite[lo:hi].all():
                    continue
                points = xy([at - half, at, at + half])
                left, bottom, right = surface.z_xy(*points.T)
                if not np.isfinite([left, bottom, right]).all():
                    continue
                smaller = min(left, right) - bottom
                if smaller > 0 and smaller >= rise - 1e-9:
                    break
            else:
                continue
            # Count a second low only across a measurable crest. Keep the deeper point,
            # breaking ties by location so reversing the line gives the same choice.
            key = (round(bottom, 9), *points[1])
            if previous is not None:
                end, prior = previous
                if z[end:a+1].max() - max(prior[0], key[0]) < rise - 1e-9:
                    if prior <= key:
                        continue
                    records.pop()
            records.append((row_id, at, bottom, left - bottom, right - bottom, Point(points[1])))
            previous = b, key

    fields = ["row_id", "chainage_m", "z_m", "left_rise_m", "right_rise_m", "geometry"]
    result = gpd.GeoDataFrame(records, columns=fields, geometry="geometry", crs=rows.crs)
    return result.astype({"row_id": rows.id.dtype, **dict.fromkeys(fields[1:-1], float)})
