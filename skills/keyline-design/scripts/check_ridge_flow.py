"""Local valley–ridge direction and short gradients. Experimental field diagnostics."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from rasterio import features
from scipy.spatial import cKDTree
import shapely

import analyse_landform as d
import common as k


def grid(dem, xy):
    """Cell index for a projected x, y point. −1 outside the grid."""
    row_line, col_i = dem.pixel(xy[..., 0], xy[..., 1])
    i, j = np.floor(row_line+.5+1e-9).astype(int), np.floor(col_i+.5+1e-9).astype(int)
    h, w = dem.z.shape
    return np.where((i >= 0) & (j >= 0) & (i < h) & (j < w), i*w+j, -1)


def read_file(array_data, index, empty_value=-1):
    return np.where(index >= 0, array_data.ravel()[index], empty_value)


def label_cells(dem, flow_net, valleys):
    """The first mapped valley segment reached; −1 where nothing is labelled down to the outlet."""
    down = flow_net["down"]
    label = np.full(down.size, -1, dtype=np.int32)
    for j, g in enumerate(valleys):
        xy = shapely.get_coordinates(g)
        idx = grid(dem, xy)
        if len(idx) < 2 or (idx < 0).any() or not np.all(down[idx[:-1]] == idx[1:]):
            raise ValueError("A valley segment does not follow the D8-LTD network of the DEM. Rebuild step 02.")
        if (label[idx[:-1]] >= 0).any():
            raise ValueError("Two valley segments share an edge.")
        # The shared last cell is the first cell of the next segment downstream.
        label[idx[:-1]] = j
        if down[idx[-1]] < 0:
            label[idx[-1]] = j
    for front in reversed(flow_net["levels"]):
        src = front[(label[front] < 0) & (down[front] >= 0)]
        label[src] = label[down[src]]
    return label.reshape(dem.z.shape)


def probes(dem, smooth_mask, label, ridges, strip_zone, dead):
    """Look for the boundary of the two hillsides within two cells of the given ridge."""
    c = dem.cell
    xy, tangent, title = [], [], []
    for ident, g in sorted(ridges.items()):
        s = np.linspace(0., g.length, max(1, math.ceil(g.length/c))+1)

        def point_item(t):
            return shapely.get_coordinates(shapely.line_interpolate_point(g, np.clip(t, 0., g.length)))

        # Ridge vertices step along the D8 grid. The direction comes from a longer secant.
        delta = max(strip_zone/2, 3*c)
        xy.append(point_item(s))
        tangent.append(point_item(s+delta)-point_item(s-delta))
        title.extend([ident]*len(s))
    if not xy:
        return None
    xy, t = np.vstack(xy), np.vstack(tangent)
    length = np.linalg.norm(t, axis=1)
    t = t/np.maximum(length[:, None], 1e-12)
    normal = np.stack((-t[:, 1], t[:, 0]), axis=-1)
    u = np.arange(-4, 5)*c/2
    cross_section = xy[:, None, :]+normal[:, None, :]*u[None, :, None]
    part = read_file(label, grid(dem, cross_section))
    switch_points = (part[:, 1:] != part[:, :-1]) & (part[:, 1:] >= 0) & (part[:, :-1] >= 0)
    shift = (u[1:]+u[:-1])/2
    idx = np.where(switch_points, abs(shift), np.inf).argmin(axis=1)
    middle = xy+normal*shift[idx, None]
    middle[~switch_points.any(axis=1)] = xy[~switch_points.any(axis=1)]
    separation = strip_zone*np.array([-1., -.5, .5, 1.])
    sides = middle[:, None, :]+normal[:, None, :]*separation[None, :, None]
    together = read_file(label, grid(dem, sides))
    right_side, left_side = together[:, 0], together[:, -1]
    matches = ((right_side >= 0) & (left_side >= 0) & (right_side != left_side) & np.all(part >= 0, axis=1) &
                (right_side == together[:, 1]) & (left_side == together[:, 2]) &
                (right_side == part[:, 0]) & (left_side == part[:, -1]))

    def trial(f):
        z = f.z_xy(*middle.T)
        side = f.z_xy(sides[:, :, 0], sides[:, :, 1])
        # Local high ground on both sides, on both surfaces.
        prominence = np.min((z[:, None]-side)/abs(separation), axis=1)
        a, b = f.z_xy(*(middle+t*strip_zone).T), f.z_xy(*(middle-t*strip_zone).T)
        saddle = (np.minimum(a, b)-z)/strip_zone > dead
        return prominence, saddle, np.isfinite(a+b+prominence)

    e1, saddle1, known1 = trial(dem)
    e2, saddle2, known2 = trial(smooth_mask)
    reason = np.select([length < 2*c, ~(known1 & known2), saddle1 | saddle2, ~matches,
                    switch_points.sum(axis=1) != 1, np.minimum(e1, e2) <= dead],
                   ["short_ridge", "incomplete_dem", "saddle", "no_two_valleys",
                    "ambiguous_watershed", "no_two_sided_high_ground"], default="verified")
    # With the same direction condition, give separate reasons for missing data, the same
    # receiver, a change of side and a watershed far from the mapped ridge.
    reason = np.where(reason == "no_two_valleys",
                  np.select([np.any(together < 0, axis=1), right_side == left_side,
                             (right_side != together[:, 1]) | (left_side != together[:, 2]),
                             np.any(part < 0, axis=1)],
                            ["incomplete_side_support", "same_receiver", "changing_receiver",
                             "incomplete_ridge_spacing"], default="distant_watershed"), reason)
    return SimpleNamespace(xy=xy, middle=middle, normal=normal, title=np.array(title),
                           right_side=right_side, left_side=left_side, reason=reason, rise=np.minimum(e1, e2))


def sides(dem, area_val, label, valleys, g, strip_zone):
    """A ridge can give a hillside only to its own two valleys. Everything else stays uncertain."""
    c = dem.cell
    index = np.flatnonzero(area_val)
    xy = np.column_stack([a.ravel()[index] for a in dem.grid_xy()])
    v = label.ravel()[index]
    n = len(index)
    reason = np.where(v < 0, "no_receiver", "no_ridge").astype("U40")
    dist_valley, dist_ridge, perpendicular = np.full((3, n), np.nan)
    ridge = np.full(n, -1, dtype=int)
    direction = np.zeros(n, dtype=int)
    if g is not None:
        r0, j0 = cKDTree(g.xy).query(xy)
        reason[v >= 0] = g.reason[j0[v >= 0]]
        reason[reason == "verified"] = "other_hillside"
    for i, line in enumerate(valleys):
        idx = np.flatnonzero(v == i)
        if not idx.size:
            continue
        p = xy[idx]
        s = shapely.line_locate_point(line, shapely.points(p))
        q = shapely.get_coordinates(shapely.line_interpolate_point(line, s))
        dist_valley[idx] = np.linalg.norm(q-p, axis=1)
        if g is None:
            continue
        candidate = np.flatnonzero((g.reason == "verified") & ((g.left_side == i) | (g.right_side == i)))
        if not candidate.size:
            continue
        separation, nearby = cKDTree(g.middle[candidate]).query(p)
        h = candidate[nearby]
        side = np.where(g.left_side[h] == i, 1, -1)
        N = g.normal[h]*side[:, None]
        projection_t = ((p-g.middle[h])*N).sum(axis=1)
        is_wide = ((q-g.middle[h])*N).sum(axis=1)
        # A nearby but incomplete ridge cannot hand its role to a farther verified ridge.
        local = ((separation <= r0[idx]+2*c) & (g.title[h] == g.title[j0[idx]]) &
                 ~np.isin(g.reason[j0[idx]], ["saddle", "incomplete_dem", "no_two_sided_high_ground"]))
        suitable = np.select([is_wide < 2*strip_zone+2*c, (projection_t < .5*separation-c) | (projection_t > is_wide+c),
                               ((s < c/2) | (s > line.length-c/2)) & (dist_valley[idx] > 2*c)],
                              ["short_perpendicular", "oblique_or_far_side", "valley_end"], default="verified")
        e = idx[local]
        reason[e], ridge[e], direction[e] = suitable[local], h[local], side[local]
        dist_ridge[e], perpendicular[e] = separation[local], is_wide[local]
    # The first valley reached proves closeness to the valley even without ridge support.
    nearby = (dist_valley <= strip_zone) & (reason != "short_perpendicular") & (reason != "valley_end")
    zone = np.select([nearby, (reason == "verified") & (dist_ridge <= strip_zone), reason == "verified"],
                     ["near_valley", "ridge_shoulder", "hillside"], default="uncertain")
    return SimpleNamespace(index=index, xy=xy, v=v, ridge=ridge, direction=direction, reason=reason, zone=zone,
                           dist_valley=dist_valley, dist_ridge=dist_ridge, perpendicular=perpendicular)


def maps(dem, area_val, label, main_lines, g, strip_zone):
    """Shared cell labels for the zone map and for measuring the lines."""
    names_list = list(main_lines)
    lines = list(main_lines.values())
    o = sides(dem, area_val, label, lines, g, strip_zone)
    main = np.array(names_list+[""])
    pairs = []
    code = np.full(o.v.shape, -1, dtype=int)
    normal = np.zeros((len(code), 2))
    if g is not None:
        for j in np.flatnonzero(g.reason == "verified"):
            for side, v, sz in [(1, g.left_side[j], g.right_side[j]), (-1, g.right_side[j], g.left_side[j])]:
                pairs.append((str(g.title[j]), int(v), int(sz), side))
        pairs = sorted(set(pairs))
        seq_no = {p: i for i, p in enumerate(pairs)}
        for side, a, b in [(1, g.left_side, g.right_side), (-1, g.right_side, g.left_side)]:
            which_one = np.array([seq_no.get((title, i, j, side), -1)
                                for title, i, j in zip(g.title, a, b)], dtype=int)
            from_here = o.direction == side
            code[from_here] = which_one[o.ridge[from_here]]
            normal[from_here] = side*g.normal[o.ridge[from_here]]
    par = [dict(side_id=f"{title}/{main[v]}/{main[w]}/{'L' if s == 1 else 'R'}", ridge_id=title,
                valley_id=str(main[v]), neighbor_id=str(main[w]), side="left_side" if s == 1 else "right_side")
           for title, v, w, s in pairs]
    reasons, reason_i = np.unique(o.reason, return_inverse=True)
    zones, zone_i = np.unique(o.zone, return_inverse=True)
    # Build one label grid from the classes by detailed hillside and reason.
    class_list, addr = np.unique(np.stack((zone_i, o.v, code, reason_i), axis=1), axis=0, return_inverse=True)
    records_list = []
    for z, i, h, reason in class_list:
        x = par[h] if h >= 0 else dict(side_id="", ridge_id="", valley_id=str(main[i]),
                                      neighbor_id="", side="")
        records_list.append(dict(**x, zone=str(zones[z]), reason=str(reasons[reason])))
    place = np.full(area_val.size, -1, dtype=int)
    place[o.index] = np.arange(len(o.index))
    return SimpleNamespace(dem=dem, o=o, g=g, par=par, area_val=area_val, label=label, addr=addr, place=place,
                           records_list=records_list, code=code, normal=normal, names_list=names_list,
                           lines=np.array(lines, dtype=object), strip_zone=strip_zone)


def write_area(target, t, points):
    """Mutually exclusive polygons on the DEM cells. The area is the polygon's, not the input boundary's."""
    path_of = target/"zones.gpkg"
    class_id = np.full(t.area_val.size, -1, dtype="int32")
    class_id[t.o.index] = t.addr
    class_id = class_id.reshape(t.area_val.shape)
    schema = ("Polygon", {"id": "str", "side_id": "str", "ridge_id": "str", "valley_id": "str",
                        "neighbor_id": "str", "side": "str", "zone": "str", "reason": "str",
                        "area_m2": "float"})
    layers = {title: ([], []) for title in ("ridge_shoulder", "near_valley", "hillside", "uncertain")}
    for info, value in features.shapes(class_id, mask=t.area_val, transform=t.dem.transform, connectivity=4):
        row_line = t.records_list[int(value)]
        record, geom = layers[row_line["zone"]]
        # Split raster patches that touch at corners into simple polygons.
        shape_hw = shapely.geometry.shape(info)
        if not shape_hw.is_valid:
            shape_hw = shapely.make_valid(shape_hw)
        for p in shapely.get_parts(shapely.get_parts(shape_hw)):
            if p.geom_type == "Polygon" and p.area > 0:
                record.append(dict(id=f"{row_line['zone']}-{len(geom)+1}", **row_line, area_m2=p.area))
                geom.append(p)
    total_sum = {}
    for title, (record, geom) in layers.items():
        k.write_gpkg(path_of, title, record, geom, t.dem.crs, schema=schema)
        total_sum[title] = float(sum(p.area for p in geom))
    if not math.isclose(sum(total_sum.values()), float(t.area_val.sum())*t.dem.cell**2, abs_tol=1e-5):
        raise ValueError("The area of the zones does not match the area of the DEM mask.")
    record, geom = [], []
    g = t.g
    if g is not None:
        main = t.names_list+[""]
        for j, xy in enumerate(g.middle):
            record.append(dict(id=f"P{j+1}", ridge_id=str(g.title[j]), left_id=main[g.left_side[j]],
                               right_id=main[g.right_side[j]], reason=str(g.reason[j]),
                               side_min_pct=float(g.rise[j]*100),
                               shift_m=math.dist(g.xy[j], xy)))
            geom.append(shapely.Point(xy))
    k.write_gpkg(path_of, "ridge_trial", record, geom, t.dem.crs,
              schema=("Point", {"id": "str", "ridge_id": "str", "left_id": "str", "right_id": "str",
                              "reason": "str", "side_min_pct": "float", "shift_m": "float"}))
    k.write_gpkg(path_of, "keypoints", [dict(id=x.id, valley_id=x.valley_id, z_m=x.z_m,
                                     in_exclusion=x.in_exclusion) for x in points],
              [x.geometry for x in points], t.dem.crs,
              schema=("Point", {"id": "str", "valley_id": "str", "z_m": "float", "in_exclusion": "bool"}))
    return total_sum


def cross_section(dem, line, extra_plus):
    """Split the line at every vertex, cell boundary and interpolation square boundary."""
    xy = shapely.get_coordinates(line)
    xy = xy[np.r_[True, np.any(np.diff(xy, axis=0) != 0, axis=1)]]
    if len(xy) < 2 or not np.isfinite(xy).all():
        raise ValueError("A finite line with positive length is required.")
    s = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    pass_spacing = [s, np.asarray(extra_plus)]
    for positions in dem.pixel(*xy.T):
        positions = 2*positions
        left_side = np.floor(np.minimum(positions[1:], positions[:-1])).astype(int)+1
        right_side = np.ceil(np.maximum(positions[1:], positions[:-1])).astype(int)
        n = np.maximum(0, right_side-left_side)
        i = np.repeat(np.arange(len(n)), n)
        at = np.arange(i.size)+np.repeat(left_side-np.cumsum(n)+n, n)
        t = (at-positions[i])/(positions[i+1]-positions[i])
        pass_spacing.append(s[i]+np.diff(s)[i]*t)
    point_item = np.sort(np.clip(np.concatenate(pass_spacing), 0., s[-1]))
    point_item = point_item[np.r_[True, np.diff(point_item) > 1e-7]]
    if len(point_item) < 2:
        raise ValueError("The segment is shorter than the calculation tolerance.")
    point_item[-1] = s[-1]

    def place(t):
        return np.column_stack([np.interp(t, s, a) for a in xy.T])

    return point_item, place


def boundaries(point_item, switch_points):
    """Shared window boundaries of the elementary segments that belong to one group."""
    starts = np.r_[0, 1+np.flatnonzero(switch_points), len(point_item)-1]
    return (np.repeat(point_item[starts[:-1]], np.diff(starts)),
            np.repeat(point_item[starts[1:]], np.diff(starts)))


def numbers_list(cfg):
    return SimpleNamespace(dead=float(k.value(cfg, "metrics.deadband_percent")),
                           direction=float(k.value(cfg, "metrics.direction_min_dist_change_m"))/
                           float(k.value(cfg, "metrics.window_m")),
                           axis_line=float(k.value(cfg, "metrics.axis_distance_m")),
                           p90=float(k.value(cfg, "metrics.p90_max_pct")),
                           maximum=float(k.value(cfg, "metrics.max_max_pct")))


def measure_it(t, line, p):
    """One class for every length. The two windows do not count the same segment twice."""
    # The midpoint of a shared line piece does not count as an intersection starting at the valley.
    at = []
    for j, stream in enumerate(t.lines):
        for q in shapely.get_parts(line.intersection(stream)):
            if q.geom_type == "Point" and not q.is_empty:
                at.append((line.project(q), j))
    s, xy = cross_section(t.dem, line, [a for a, _ in at])
    l = np.diff(s)
    sc = (s[:-1]+s[1:])/2
    target = read_file(t.place, grid(t.dem, xy(sc)))
    inside = target >= 0
    reason = np.where(inside, t.o.reason[target], "outside_boundary").astype("U44")
    verified = reason == "verified"
    par = np.where(verified, t.code[target], -1)
    v = np.where(inside, t.o.v[target], -1)
    intercept = np.full(len(s), -1, dtype=int)
    short = np.zeros(len(l), dtype=bool)
    short_count = 0
    for a, j in at:
        h = int(np.argmin(abs(s-a)))
        intercept[h] = j if intercept[h] in (-1, j) else -2
        for finish_end in (0., s[-1]):
            if 1e-7 < abs(finish_end-a) < p.axis_line:
                short_count += 1
                short |= (sc > min(a, finish_end)) & (sc < max(a, finish_end))
    valley_boundary = intercept[1:-1] != -1
    kink = valley_boundary | (par[1:] != par[:-1])
    # A gradient warning also counts where the ridge position is uncertain.
    # A jump in the hillside label must not shorten the warning window.
    v_left, v_right = boundaries(s, valley_boundary)
    left_side, right_side = boundaries(s, kink)
    below = right_side-left_side < 2*t.dem.cell-1e-7
    reason[verified & below] = "short_side"
    reachable = verified & ~below
    mark, direction, gradients = [], [], []
    local_large = np.zeros_like(reachable)
    z = t.dem.z_xy(*xy(s).T)
    zm = t.dem.z_xy(*xy(sc).T)
    unmeasured = ~(np.isfinite(z[:-1]) & np.isfinite(z[1:]) & np.isfinite(zm))
    for win in (t.strip_zone/2, t.strip_zone):
        a = np.maximum(left_side, np.minimum(sc-win/2, right_side-win))
        b = np.minimum(right_side, a+win)
        A, B = xy(a), xy(b)
        dz = t.dem.z_xy(*B.T)-t.dem.z_xy(*A.T)
        gradient = 100*dz/(b-a)
        finite = np.isfinite(gradient)
        unmeasured |= ~finite
        local_large |= reachable & finite & (abs(gradient) > p.p90)
        # Compare against the same receiver and the same ridge normal.
        dv = np.zeros_like(l)
        tv = t.lines[v[reachable]]
        dv[reachable] = (shapely.distance(shapely.points(B[reachable]), tv)-
                         shapely.distance(shapely.points(A[reachable]), tv))
        dg = ((B-A)*t.normal[target]).sum(axis=1)
        min_dist = p.direction*(b-a)
        approximate = np.zeros_like(reachable)
        if reachable.any():
            peak = t.g.middle[t.o.ridge[target[reachable]]]
            dr = (np.linalg.norm(B[reachable]-peak, axis=1)-
                  np.linalg.norm(A[reachable]-peak, axis=1))
            approximate[reachable] = dr*dv[reachable] < 0
        good = (reachable & approximate & finite & (abs(gradient) > p.dead) & (abs(dv) >= min_dist)
              & (abs(dg) >= min_dist) & (dv*dg < 0))
        mark.append(np.where(good, np.where(gradient*dv < 0, 1, -1), 0))
        direction.append(np.sign(dv))
        a = np.maximum(v_left, np.minimum(sc-win/2, v_right-win))
        b = np.minimum(v_right, a+win)
        gradients.append(abs(100*(t.dem.z_xy(*xy(b).T)-t.dem.z_xy(*xy(a).T))/(b-a)))
        unmeasured |= ~np.isfinite(gradients[-1])
    one = (mark[0] == mark[1]) & (direction[0] == direction[1])
    class_id = np.where(one & ~unmeasured, mark[0], 0)
    reason[reachable & ~one] = "differing_windows"
    reason[reachable & one & (class_id == 0)] = "ambiguous_direction"
    reason[unmeasured] = "incomplete_gradient"
    half_of = np.where(class_id != 0, direction[0], 0).astype(int)
    # One known steep window can warn. A direction needs both windows.
    steep = np.fmax(*gradients)
    large = steep > p.p90
    excess = steep > p.maximum
    # The continuation on the far side can dilute a large gradient on a short hillside.
    # The earlier warning stays. Either test can exclude from the bonus.
    excluded = (class_id == 1) & (large | local_large)
    new_exclusion = excluded & ~large

    # On one elementary segment the bilinear DEM along a straight line is quadratic.
    # The derivative is linear, so the two end signs also rule out an inner maximum.
    front_end = 4*zm-3*z[:-1]-z[1:]
    finish_end = 3*z[1:]+z[:-1]-4*zm
    flows_out = (class_id == 1) & (np.maximum(front_end*half_of, finish_end*half_of) <= 1e-9)
    switch_points = kink | (half_of[1:] != half_of[:-1]) | (flows_out[1:] != flows_out[:-1])
    first = np.r_[0, 1+np.flatnonzero(switch_points), len(l)]
    continuous = np.zeros(len(l), dtype=bool)
    reached = 0
    for i, j in zip(first, first[1:]):
        if flows_out[i] and intercept[i if half_of[i] > 0 else j] == v[i]:
            continuous[i:j] = True
            reached += int(np.any(t.o.zone[target[i:j]] == "ridge_shoulder"))

    def length(mask_arr):
        return float(l[mask_arr].sum())

    output = dict(length_m=float(s[-1]), outward_m=length(class_id == 1), back_m=length(class_id == -1),
              uncertain_m=length(class_id == 0), continuous_from_valley_m=length(continuous),
              valley_to_shoulder_count=reached, continuous_dem_m=length(flows_out),
              p90_above_threshold_m=length(large), max_above_threshold_m=length(excess),
              half_window_above_p90_m=length(gradients[0] > p.p90), full_window_above_p90_m=length(gradients[1] > p.p90),
              short_perpendicular_m=length(reason == "short_perpendicular"),
              no_ridge_verification_m=length(~verified), no_receiver_m=length(v < 0),
              outward_above_p90_m=length(excluded), outward_new_exclusion_m=length(new_exclusion),
              direction_bonus_changed_count=int(new_exclusion.any()),
              short_end_count=short_count, short_end_m=length(short),
              short_back_m=length(short & (class_id == -1)),
              short_uncertain_m=length(short & (class_id == 0)),
              unmeasured_gradient_m=length(unmeasured))
    if not math.isclose(output["outward_m"]+output["back_m"]+output["uncertain_m"], line.length, abs_tol=1e-6):
        raise ValueError("The length split is incomplete.")
    switch_points |= ((reason[1:] != reason[:-1]) | (class_id[1:] != class_id[:-1]) | (v[1:] != v[:-1])
               | (large[1:] != large[:-1]) | (excess[1:] != excess[:-1])
               | (local_large[1:] != local_large[:-1]))
    first = np.r_[0, 1+np.flatnonzero(switch_points), len(l)]
    segments = []
    for i, j in zip(first, first[1:]):
        segments.append(dict(from_m=float(s[i]), to_m=float(s[j]),
                              side_id=t.par[par[i]]["side_id"] if par[i] >= 0 else "",
                              valley_id=t.names_list[v[i]] if v[i] >= 0 else "",
                              status={1: "outward", 0: "uncertain", -1: "back"}[class_id[i]],
                              reason=str(reason[i]), outward_direction=int(half_of[i]),
                              monotonic_outward=bool(flows_out[i]), continuous_from_valley=bool(continuous[i]),
                              above_p90=bool(large[i]), above_max=bool(excess[i]),
                              direction_window_above_p90=bool(local_large[i]),
                              outward_above_p90=bool(excluded[i])))
    return output, segments


def digital_fingerprint(path_of):
    with Path(path_of).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_in(cfg, strip_zone):
    path_of = k.file_paths(cfg)
    dem = k.read_raster(cfg, path_of.work_dem)
    vdist = k.read_raster(cfg, path_of.valley_distance_raster)
    acc = k.read_raster(cfg, path_of.flow_raster)
    if not dem.crs.is_projected or not math.isclose(dem.crs.linear_units_factor[1], 1.):
        raise ValueError("A projected CRS in metres is required.")
    if any(dem.z.shape != a.z.shape or dem.transform != a.transform for a in (vdist, acc)):
        raise ValueError("The DEM, flow and valley distance grids differ.")
    if not math.isfinite(strip_zone) or strip_zone < 4*dem.cell:
        raise ValueError("The strip width must be at least four DEM cells.")
    area_val = k.rasterize_it(k.read_boundary(cfg), dem)
    if not area_val.any():
        raise ValueError("The area contains no valid cell centre.")
    valley_lines_df = k.read_layer(cfg, path_of.landform, "valley_lines")
    ridge_feat = k.read_layer(cfg, path_of.landform, "ridge_lines")
    catchments_list = k.read_layer(cfg, path_of.landform, "catchments")
    main = d.read_main_lines(cfg, path_of.landform, valley_lines_df)
    selected = set(k.decision(cfg, "keypoints") or [])
    points = []
    if selected:
        kp = k.read_layer(cfg, path_of.keypoint, "keypoint_candidates")
        banned = k.read_excluded_layers(cfg)
        points = [SimpleNamespace(id=x.id, valley_id=x.valley_id, geometry=x.geometry, z_m=x.z_m,
                                  in_exclusion=bool(banned is not None and banned.covers(x.geometry)))
                  for x in kp.itertuples() if x.id in selected]
        if {x.id for x in points} != selected:
            raise ValueError("Some of the selected keypoints are missing.")
    sigma = float(k.value(cfg, "landform.smoothing_sigma_m"))
    zs = d.normalized_gauss(dem.z, sigma/dem.cell)
    smooth_mask = k.Surface(zs, dem.transform, dem.crs)
    flow_net = d.drainage_net(zs, dem.cell)
    if not np.array_equal(flow_net["acc"].astype("float32"), acc.z, equal_nan=True):
        raise ValueError("The stored and recomputed D8-LTD flow accumulation differ. Check step 02.")
    title = [str(x) for x in valley_lines_df.id]
    main_of = {s: i for i, f in enumerate(main) for s in f["segments"]}
    if (set(title) != set(main_of) or len(title) != len(set(title)) or len(ridge_feat.id) != len(set(ridge_feat.id))
            or sum(len(f["segments"]) for f in main) != len(title)):
        raise ValueError("A valley or ridge ID is missing or duplicated.")
    segment = label_cells(dem, flow_net, list(valley_lines_df.geometry))
    n_items = error = 0
    for x in catchments_list.itertuples():
        part_no = k.rasterize_it(x.geometry, dem) & area_val
        dev_angle = part_no & (segment != title.index(str(x.valley_id)))
        n_items += int(part_no.sum())
        error += int(dev_angle.sum())
        segment[dev_angle] = -1
    label = np.array([main_of[x] for x in title]+[-1])[segment]
    ridge = {str(x.id): x.geometry for x in ridge_feat.itertuples()}
    main_line = {x["id"]: x["geom"] for x in main}
    if (len(main_line) != len(main) or len({x.valley_id for x in points}) != len(points) or
            any(x.valley_id not in main_line for x in points)):
        raise ValueError("The valley reference of a main line or selected keypoint is ambiguous.")
    g = probes(dem, smooth_mask, label, ridge, strip_zone, numbers_list(cfg).dead/100)
    t = maps(dem, area_val, label, main_line, g, strip_zone)
    key_of = {x.valley_id: x.id for x in points}
    for x in t.par:
        x["keypoint_id"] = key_of.get(x["valley_id"])
    data_items = dict(cell_m=dem.cell, crs=dem.crs.to_string(), strip_m=strip_zone,
                  smoothing_sigma_m=sigma, metrics_window_m=[strip_zone/2, strip_zone], d8_matches=True,
                  cell_count=int(area_val.sum()), catchment_cell_count=n_items, catchment_deviation_count=error,
                  d8_receiver_cell_count=int(np.count_nonzero(area_val & (label >= 0))),
                  ridge_trial_count={} if g is None else Counter(g.reason.tolist()),
                  rating_cell_count=Counter(t.o.reason.tolist()), sides=t.par, keypoints=key_of,
                  keypoint_in_exclusion=[x.id for x in points if x.in_exclusion],
                  segment_main_line={x: t.names_list[i] for x, i in main_of.items()})
    input_files = [path_of.work_dem, path_of.valley_distance_raster, path_of.flow_raster, path_of.landform]
    if points:
        input_files.append(path_of.keypoint)
    data_items["input_sha256"] = {f.name: digital_fingerprint(f) for f in input_files}
    data_items["input_sha256"]["boundary_mask"] = hashlib.sha256(area_val.tobytes()).hexdigest()
    old = dict(valley_dist=vdist, valley_lines=k.geoms_list(valley_lines_df), ridge_lines=k.geoms_list(ridge_feat))
    return t, data_items, points, old


def previous(t, line, old, cfg):
    """The original step 07 window and valley crossing flag. Geometry is not rated."""
    m = k.row_metrics(t.dem, line, old, cfg)
    mark = k.water_flag_segments(m, line.length, cfg)
    direction = Counter(x["direction"] for x in m["segments"])
    return dict(old_correct_count=direction["correct"], old_bad_count=direction["bad"],
                old_neutral_count=direction["neutral"], old_valley_crossing_count=m["valley_crossing_count"],
                old_bad_cross_count=m["valley_crossing_bad_count"],
                **{f"old_{o}_m": sum(b-a for a, b, reason in mark if reason == o) for o in k.WATER_FLAG_REASONS})


def drawing_trial(content, pattern_sha256):
    """Could a change in the direction bonus have affected the bundle choice of draw_variant?"""
    try:
        info = json.loads(content)
    except ValueError:
        return "unknown"
    if (not isinstance(info, dict) or type(info.get("version")) is not int or info["version"] not in (1, 2)
            or not isinstance(info.get("file_sha256"), dict)
            or info["file_sha256"].get("pattern.gpkg") != pattern_sha256):
        return "unknown"
    if "direction_choice" in info:
        return "verify_ranking"
    if info.get("metrics_only") is True:
        return "metrics_only"
    if info.get("metrics_only") is False:
        return "without_direction_weight"
    return "unknown"


def variant(t, folder, cfg, old):
    p = numbers_list(cfg)
    info = dict(pattern=folder.name, input_sha256={})
    for file_path, layer_name in (("pattern.gpkg", "rows"), ("passes.gpkg", "passes")):
        path_of = folder/file_path
        if layer_name == "passes" and not path_of.exists():
            continue
        df = k.read_layer(cfg, path_of, layer_name)
        if df.id.isna().any() or len(set(df.id.astype(str))) != len(df):
            raise ValueError(f"IDs are not unique on layer {layer_name}.")
        info["input_sha256"][file_path] = digital_fingerprint(path_of)
        items_list, total = {}, Counter()
        for row in df.sort_values("id").itertuples():
            line = row.geometry
            if line is None or line.is_empty or line.geom_type != "LineString" or not line.is_simple:
                raise ValueError(f"The line {row.id} on layer {layer_name} is empty or not simple.")
            number, breakdown = measure_it(t, line, p)
            number.update(previous(t, line, old, cfg))
            total.update(number)
            items_list[str(row.id)] = dict(**number, segments=breakdown)
        info[layer_name] = dict(n_items=len(items_list), total=dict(total), metrics=items_list)
    summary = folder/"summary.json"
    info["drawing_trial"] = "unknown"
    if summary.is_file():
        content = summary.read_bytes()
        info["summary_sha256"] = hashlib.sha256(content).hexdigest()
        info["drawing_trial"] = drawing_trial(content, info["input_sha256"]["pattern.gpkg"])
    return info


def save(path_of, info):
    with path_of.open("x", encoding="utf-8") as f:
        json.dump(info, f, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
        f.write("\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--target", type=Path, required=True, help="New result folder.")
    ap.add_argument("--strip-zone", type=float, default=10., help="Width of the examined strip in metres.")
    ap.add_argument("patterns", nargs="*", type=Path)
    a = ap.parse_args(argv)
    names_list = [m.name for m in a.patterns]
    if a.target.exists() or len(names_list) != len(set(names_list)) or "terrain" in names_list:
        ap.error("Give a new target folder and unique pattern names. The name terrain is reserved.")
    try:
        cfg = k.load_config(a.config)
        t, info, points, old = read_in(cfg, a.strip_zone)
        a.target.mkdir(parents=True)
        info["input_sha256"]["config"] = digital_fingerprint(a.config)
        info["zone_m2"] = write_area(a.target, t, points)
        info["metrics"] = vars(numbers_list(cfg))
        save(a.target/"terrain.json", info)
        print("Zone areas (m²)", info["zone_m2"], flush=True)
        for m in a.patterns:
            d = variant(t, m, cfg, old)
            save(a.target/(m.name+".json"), d)
            print(f"{m.name} – {d['rows']['n_items']} tree rows and {d.get('passes', {}).get('n_items', 0)} passes.", flush=True)
            print(" ", {"unknown": "The drawing method is not verified, check the source.",
                        "verify_ranking": "Check the order of the bundles chosen with the direction weight.",
                        "metrics_only": "Measurement of a stored plan. No need to redraw.",
                        "without_direction_weight": "Made without a direction bonus. Re-measuring is enough."}[d["drawing_trial"]])
            for layer_name in ("rows", "passes"):
                if layer_name in d:
                    o = d[layer_name]["total"]
                    print(f"  {layer_name} – rewardable length fell on {o.get('direction_bonus_changed_count', 0)} "
                          f"lines, by {o.get('outward_new_exclusion_m', 0.):.4f} m in total.", flush=True)
    except (OSError, ValueError, KeyError) as e:
        ap.error(str(e))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
