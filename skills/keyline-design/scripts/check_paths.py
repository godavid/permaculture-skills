"""Separate check that a smooth machine path exists close to the stored polyline."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import shapely

import common as k
from draw_variant import precheck


def value(a):
    return np.hypot(a[:, 0], a[:, 1])


def point_item(g):
    if g is None or g.geom_type != "LineString" or g.is_empty or not g.is_valid:
        raise ValueError("A valid, non-empty line is required.")
    # Neighbouring vertices rounded to millimetres when stored can coincide.
    p = shapely.get_coordinates(shapely.remove_repeated_points(g))
    d = value(np.diff(p, axis=0))
    if g.is_closed or not g.is_simple or not d.size or not np.isfinite(d).all() or not d.all():
        raise ValueError("An open, simple line is required.")
    s = np.r_[0., np.cumsum(d)]
    return p, s


def angle(p, s):
    v = np.diff(p, axis=0)
    a, b = v[:-1], v[1:]
    sz = np.degrees(np.arctan2(a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0], (a*b).sum(axis=1)))
    finish_end = np.minimum(s[1:-1], s[-1]-s[1:-1]) < 2.
    # The station is arc length on the stored line. 20° is a reporting limit; on its own it
    # is not a machine limit and does not rate the smoothed curve.
    kink = [dict(cross_section_m=float(s[i+1]), deg=float(sz[i]), end=bool(finish_end[i]),
                  before_m=float(s[i+1]-s[i]), after_m=float(s[i+2]-s[i+1]))
             for i in np.flatnonzero(abs(sz) > 20.)]
    return dict(kink_deg=float(abs(sz).max(initial=0)), end_kink_deg=float(abs(sz[finish_end]).max(initial=0)),
                large_breaks=kink)


def pattern(p, s, separation):
    """Evenly spaced knots, continued straight at both ends."""
    repeats = max(2, round(s[-1]/separation))
    u = np.linspace(0., s[-1], repeats+1)
    x = np.column_stack([np.interp(u, s, t) for t in p.T])
    back = np.column_stack([np.interp(s, u, t) for t in x.T])
    # The deviation between the original and the sample chords is piecewise linear. The norm
    # peaks at an old or a new vertex. At a new vertex the deviation is zero.
    return x, float(value(p-back).max())


def limits(x):
    """Uniform cubic B-spline. The returned bounds hold for whole arcs."""
    v = np.diff(x, axis=0)
    length = value(v)
    if not length.all():
        return None
    # The second derivative is the second difference at the knots and linear between them.
    a = np.vstack(([0., 0.], np.diff(v, axis=0), [0., 0.]))
    fast = value(a)
    upper = np.maximum(fast[:-1], fast[1:])
    # The three Bernstein vectors of the derivative are v−a0/2, v and v+a1/2.
    # The minimum of their projections on the chord is a lower bound of the speed.
    rain = np.maximum.reduce([(v*a[:-1]).sum(axis=1), -(v*a[1:]).sum(axis=1), np.zeros(len(v))])
    lower = length-rain/(2*length)
    if (lower <= 0).any():
        return None
    # |k| <= |a|/|v|². The second bound is for the derivative of curvature by arc length.
    curvature = upper/lower**2
    change_delta = value(np.diff(a, axis=0))/lower**3 + 3*curvature**2
    # The two inner control points of a Bezier segment are the third points of the chord.
    q = x+a/6
    bezier = np.stack([q[:-1], x[:-1]+v/3, x[1:]-v/3, q[1:]], axis=1)
    return bezier, curvature, float(change_delta.max()), float(fast.max()/6)


def tight_deviation(p, s, x):
    """Difference between the spline and the stored line on common stations.

    After merging both sets of knots, each part subtracts a straight line from one cubic arc.
    The largest norm of the four Bezier control vectors of the difference is an upper bound
    over the whole part.
    """
    u = np.linspace(0., s[-1], len(x))
    place = np.union1d(s, u)
    i = np.searchsorted(u, place[:-1], side="right")-1
    dt = u[i+1]-u[i]
    t0 = ((place[:-1]-u[i])/dt)[:, None]
    t1 = ((place[1:]-u[i])/dt)[:, None]
    g = np.column_stack([np.interp(place, s, a) for a in p.T])
    v = np.diff(x, axis=0)
    a = np.vstack(([0., 0.], np.diff(v, axis=0), [0., 0.]))

    def end(t, point_item):
        e = x[i]-point_item + t*v[i] + ((1-t)**3*a[i] + t**3*a[i+1])/6
        derivative = v[i] + (t**2*a[i+1] - (1-t)**2*a[i])/2
        return e, ((t1-t0)*derivative-np.diff(g, axis=0))/3

    e0, d0 = end(t0, g[:-1])
    e1, d1 = end(t1, g[1:])
    return float(max(value(y).max() for y in (e0, e0+d0, e1-d1, e1)))


def inside(bezier, place, half):
    # The arc lies in the convex hull of its control points. The hull is only built
    # for segments near the edge.
    loop_ring = shapely.LineString(np.vstack([bezier[:, 0], bezier[-1, 3]]))
    if not loop_ring.is_simple or not place.covers(loop_ring):
        return False
    separation = loop_ring.distance(place.boundary)
    if separation < half-1e-7:
        return False
    v = (bezier[:, -1]-bezier[:, 0])/3
    deviation = max(value(bezier[:, 0]+v-bezier[:, 1]).max(),
                  value(bezier[:, 3]-v-bezier[:, 2]).max())
    if separation-deviation >= half-1e-7:
        return True
    hull = shapely.convex_hull(shapely.multipoints(bezier))
    return bool(shapely.covers(place, hull).all() and
                shapely.distance(hull, place.boundary).min() >= half-1e-7)


def tree_row_distance(g, bezier, deviation, tree_rows, half):
    """Lower bound of the distance from the smoothed pass to the stored tree planting lines."""
    separation = g.distance(tree_rows.geometries[tree_rows.nearest(g)])-deviation
    if separation >= half-1e-7:
        return separation
    # The hulls contain the arc, so their measured distance cannot be larger than the
    # real one. The tree positions stay fixed during the check.
    hull = shapely.convex_hull(shapely.multipoints(bezier))
    return float(shapely.distance(hull, tree_rows.geometries[tree_rows.nearest(hull)]).min())


def follow(g, radius, tolerance, place=None, half=0., dists=(1., 1.5, 2., 2.25, 2.5, 3., .5), *, tree_rows=None):
    """Constructive test. If no suitable approximation exists, another path may still exist."""
    if not (math.isfinite(radius) and radius > 0 and math.isfinite(tolerance) and tolerance > 0
            and math.isfinite(half) and half >= 0):
        raise ValueError("Needs a positive radius and allowed deviation, and a non-negative machine half-width.")
    p, s = point_item(g)
    base = angle(p, s)
    trial = []
    for separation in dists:
        x, error = pattern(p, s, separation)
        outputs = limits(x)
        if outputs is None:
            continue
        b, curvature, rate, dev_angle = outputs
        i = int(curvature.argmax())
        # The smallest verified radius is a lower estimate. Infinite on a straight line.
        r = float(1/curvature[i]) if curvature[i] else None
        reason = []
        if curvature[i] > 1/radius:
            reason.append("radius")
        deviation = min(error+dev_angle, tight_deviation(p, s, x))
        if deviation > tolerance:
            reason.append("deviation")
        if not reason and place is not None and not inside(b, place, half):
            reason.append("machine_edge")
        tree_row_dist = None
        if not reason and tree_rows is not None:
            tree_row_dist = tree_row_distance(g, b, deviation, tree_rows, half)
            if tree_row_dist < half-1e-7:
                reason.append("tree_row")
        step = float(s[-1]/len(b))
        m = dict(**base, verified=not reason, reasons=reason, step_m=step, radius_lower_m=r,
                 deviation_upper_m=deviation, curvature_change_upper_m2=rate, tree_row_distance_lower_m=tree_row_dist,
                 cross_section_from_m=i*step, cross_section_to_m=(i+1)*step)
        if not reason:
            return m
        trial.append(m)
    if not trial:
        return dict(**base, verified=False, reasons=["turn_back"])
    return min(trial, key=lambda m: (len(m["reasons"]), m["deviation_upper_m"] > tolerance,
                                     -(m["radius_lower_m"] or math.inf)))


def finalized(file_path):
    path_of = str(file_path).partition("|")[0]
    if any(Path(path_of+end).exists() for end in ("-wal", "-journal")):
        raise ValueError(f"GeoPackage is not closed: {file_path}")


def verification(config, folder, tolerance):
    cfg = k.load_config(config)
    path_of = k.file_paths(cfg)
    for source in [path_of.landform, path_of.boundary, *(f for f, _ in path_of.excluded_layers)]:
        finalized(source)
    workable, outer, _ = precheck(cfg, False)
    report_it = folder/"summary.json"
    datasheet = report_it.read_bytes()
    j = json.loads(datasheet)
    if j["sha256"]["landform.gpkg"] != k.file_hash(path_of.landform):
        raise ValueError("The source of the workable area has changed.")
    if j["sha256"]["config"] != k.file_hash(config):
        raise ValueError("The plan parameters differ.")
    radius, breadth = k.value(cfg, "equipment.min_turning_radius_m"), k.value(cfg, "equipment.max_width_m")
    if (not all(math.isfinite(a) and a > 0 for a in (radius, breadth))
            or round(radius, 4) != j["min_turning_radius_m"] or round(breadth, 4) != j["machine_width_m"]):
        raise ValueError("The equipment data differ or are incomplete.")
    metrics = dict(metrics_sha256=hashlib.sha256(datasheet).hexdigest(), tolerance_m=tolerance,
                 previous_geometry_ok=j["geometry_ok"], pattern=folder.name)
    info = {}
    layers = [("pattern.gpkg", "rows", j["row_count"])]
    if j["passes"] is not None:
        layers.append(("passes.gpkg", "passes", j["passes"]["n_items"]))
    elif "passes.gpkg" in j["file_sha256"]:
        raise ValueError("The report and the file list disagree on whether passes exist.")
    for file_path, layer_name, piece in layers:
        finalized(folder/file_path)
        if hashlib.sha256((folder/file_path).read_bytes()).hexdigest() != j["file_sha256"].get(file_path):
            raise ValueError(f"The lines have changed: {file_path}")
        df = k.read_layer(cfg, folder/file_path, layer_name)
        if df.empty or len(df) != piece or df.id.isna().any() or not df.id.astype(str).is_unique:
            raise ValueError(f"Different count or invalid IDs: {layer_name}")
        info[layer_name] = df
    place = workable if outer is None else workable.difference(outer)
    tree_rows = None
    for title, gdf in info.items():
        if title == "passes":
            turn_area = k.read_layer(cfg, folder/"pattern.gpkg", "headlands")
            place = place.difference(shapely.union_all(k.geoms_list(turn_area)))
            tree_rows = shapely.STRtree(info["rows"].geometry.array)
        shapely.prepare(place)
        outcome = {str(s.id): follow(s.geometry, radius, tolerance, place, breadth/2, tree_rows=tree_rows)
                    for s in gdf.itertuples()}
        metrics[title] = dict(n_items=len(outcome), unverified_count=sum(not x["verified"] for x in outcome.values()),
                          metrics=outcome)
    if "passes" not in info:
        metrics["passes"] = dict(n_items=0, unverified_count=0, metrics={})
    for file_path, _, _ in layers:
        finalized(folder/file_path)
    metrics["work_segments_verified"] = all(metrics[x]["unverified_count"] == 0 for x in info)
    # A complete traversal cannot be decided without the turns.
    metrics["followable"] = None
    metrics["connections_verified"] = None
    metrics["connections"] = "This test does not check the turns at row ends or the links between passes."
    return metrics


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--tolerance", required=True, type=float, help="Allowed deviation from the line in metres.")
    ap.add_argument("--target", required=True, type=Path)
    ap.add_argument("patterns", type=Path, nargs="+")
    a = ap.parse_args()
    if a.target.exists() or len(set(m.name for m in a.patterns)) != len(a.patterns):
        ap.error("Give a new target folder and unique pattern names.")
    a.target.mkdir(parents=True)
    for folder in a.patterns:
        m = verification(a.config, folder, a.tolerance)
        (a.target/(folder.name+".json")).write_text(json.dumps(m, indent=2, allow_nan=False, ensure_ascii=False)+"\n",
                                                encoding="utf-8")
        print(f"{folder.name} – unverified tree rows: {m['rows']['unverified_count']}, "
              f"passes: {m['passes']['unverified_count']}. The connections need a separate check.", flush=True)
