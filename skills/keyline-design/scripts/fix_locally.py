"""Fix the machine edge and tight curves while keeping the bundles in place."""
import math

import numpy as np
from scipy.ndimage import gaussian_filter1d
import shapely
from shapely.ops import substring

import common as k
import draw_passes as m


def smooth(g, radius, *, continuous=False):
    """Smooth the faulty measuring triples locally. Both end points and distant vertices stay fixed."""
    errors = m.tight_curves(g, radius, continuous=continuous)
    if not errors:
        return g
    # Real vertices stay in place outside the faulty range. The smoothing filter gets an
    # evenly spaced helper grid. Odd reflection does not pull the end point inward.
    xy = shapely.get_coordinates(g)
    peak = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    peak[-1] = g.length
    s, p = k.resample_again(g, .25)
    ds = s[1]
    place = np.unique(np.r_[peak, s])
    d = np.minimum.reduce([np.maximum(0., np.maximum(a-place, place-b)) for a, b in errors])
    # The smoothing fades out over one machine radius on each side of the fault, without a kink.
    w = (1 + np.cos(np.pi * np.minimum(d / radius, 1.))) / 2
    within_set = (w > 0.) | np.isin(place, peak)
    place, w = place[within_set], w[within_set]
    w[[0, -1]] = 0.
    base = np.column_stack([np.interp(place, peak, u) for u in xy.T])
    for std_dev in (.75, 1., 1.25, 1.5, 1.75, 2., 2.5, 3., 3.5, 4.):
        n = math.ceil(4 * std_dev / ds)
        q = np.pad(p, ((n, n), (0, 0)), mode="reflect", reflect_type="odd")
        new = gaussian_filter1d(q, std_dev / ds, axis=0)[n:-n]
        point_item = np.column_stack([np.interp(place, s, u) for u in new.T])
        line = shapely.LineString(base + w[:, None] * (point_item-base))
        if line.is_simple and not m.tight_curves(line, radius, continuous=continuous):
            return line
    # On a round bend the filter can pull the shoulders in as much as the apex.
    # For one short fault try flattening just the apex towards the local chord.
    if continuous and len(errors) == 1:
        a, b = errors[0]
        mid = (a + b) / 2
        if b - a <= 2 * radius and radius <= mid <= g.length - radius:
            left, centre, right = shapely.get_coordinates(g.interpolate([mid - radius, mid, mid + radius]))
            chord = shapely.LineString([left, right])
            foot = chord.interpolate(chord.project(shapely.Point(centre)))
            shift = np.array(foot.coords[0]) - centre
            depth = np.linalg.norm(shift)
            ramp = (1 + np.cos(np.pi * np.minimum(abs(place - mid) / radius, 1.))) / 2
            keep = (ramp > 0.) | np.isin(place, peak)
            for fraction in (.01, .02, .03, .04, .05):
                distance = fraction * radius
                if distance > min(.5, depth):
                    break
                line = shapely.LineString((base + ramp[:, None] * (distance / depth) * shift)[keep])
                if all(v.is_simple and not m.tight_curves(v, radius, continuous=True) for v in (line, k._round_geom(line))):
                    return line
    # If no trial works, the fault stays visible in the mandatory curve test of the whole plan.
    return g


def push_aside(g, workable, P):
    """Fix a slight edge violation within the row spacing tolerance, with fixed end points."""
    rim, half = workable.boundary, P.machine_width/2
    missing = half - g.distance(rim)
    if not 0 < missing < P.tolerance:
        return g
    s, xy = k.resample_again(g, .25)
    point_item = shapely.points(xy)
    bad = shapely.dwithin(point_item, rim, half+.01)
    if not bad.any() or bad[0] or bad[-1]:
        return g
    # At a sharp boundary kink the normal can jump, so shift the patch in one common direction.
    breadth = shapely.shortest_line(rim, point_item[bad])
    incoming = xy[bad] - shapely.get_coordinates(shapely.get_point(breadth, 0))
    direction = incoming.mean(axis=0)
    if np.linalg.norm(direction) < 1e-6:
        return g
    direction /= np.linalg.norm(direction)
    a, b = s[bad][[0, -1]]
    peak = shapely.get_coordinates(g)
    place = np.r_[0., np.cumsum(np.linalg.norm(np.diff(peak, axis=0), axis=1))]
    d = np.maximum(np.maximum(a-place, place-b), 0.)
    # The shift has zero slope at the ends and at the edge of the tight part.
    run_up = min(P.r_machine, a, g.length-b)
    w = .5*(1+np.cos(np.pi * np.minimum(d/run_up, 1.)))
    w[[0, -1]] = 0.
    for core in (min(missing+.05, P.tolerance), P.tolerance):
        new = shapely.LineString(peak + (core*w[:, None])*direction)
        if (new.is_simple and new.length >= P.min_row and workable.covers(new)
                and new.distance(rim) >= half+.002 and not m.tight_curves(new, P.r_machine, continuous=True)):
            return new
    return g


def repair(rows, workable, P, ends, rip_cut_fn, log):
    """Map the stations of the pieces of varying length back to the original line."""
    rim = workable.boundary
    new, cut_out = [], []
    log.update(offsets=[], new_ends=[])
    turn_area = P.turn_area if log.get("new_turn_area") else 0.
    for row_line in rows:
        g = row_line["geom"]
        if not isinstance(g, shapely.LineString) or g.is_empty or not g.is_valid or g.is_closed or not g.is_simple:
            raise ValueError(f"Local repair needs a simple, open line: {row_line['id']}")
        covered = workable.covers(g)
        side = push_aside(g, workable, P) if covered and log.get("offset") else g
        pieces = [(0., g.length)] if side is not g else []
        if side is not g:
            log["offsets"].append({"original_id": row_line["id"], "hausdorff_m": side.hausdorff_distance(g)})
        else:
            # A gap between samples can cross the boundary. Rim distance alone also
            # admits exterior pieces, so clip first and keep all stations on g.
            inside = g if covered else g.intersection(workable)
            for part_no in m.cut_rim(inside, rim, P.machine_width/2, None):
                a, b = sorted(g.project(shapely.Point(c)) for c in (part_no.coords[0], part_no.coords[-1]))
                a = a+turn_area if a > 1e-8 else 0.
                b = b-turn_area if b < g.length-1e-8 else g.length
                if b-a >= P.min_row:
                    if not covered:
                        kept = substring(g, a, b)
                        if not workable.covers(kept) or kept.distance(rim) < P.machine_width/2:
                            continue
                    pieces.append((a, b))
        pieces.sort()
        x = sorted({0., g.length, *(h for ab in pieces for h in ab)})
        pairs = [(x.index(a), x.index(b)) for a, b in pieces]
        previous = 0.
        for (a, b), end in zip(pieces, ends(row_line, pairs, x)):
            if a > previous:
                cut_out.append((row_line, "workable_edge", substring(g, previous, a)))
            previous = b
            old = g if a == 0 and b == g.length else substring(g, a, b)
            smooth_mask = side if side is not g else smooth(old, P.r_machine, continuous=log.get("continuous", False))
            if smooth_mask is not old and (smooth_mask.length < P.min_row or not workable.covers(smooth_mask)
                                     or smooth_mask.distance(rim) < P.machine_width/2):
                smooth_mask = old
            s = {**row_line, "geom": smooth_mask}
            # Step 05 re-measures the cut line ends for the new headlands.
            # An earlier conflict that no longer exists must not rule out the new row.
            if log.get("new_turn_area"):
                s.pop("turn_area_conflict", None)
            if "l1_end" in row_line:
                s["l1_end"] = end
            for i, place in enumerate((a, b)):
                if place not in (0., g.length):
                    log["new_ends"].append({"original_id": row_line["id"], "s_m": place,
                                             "x": g.interpolate(place).x, "y": g.interpolate(place).y})
                    if turn_area:
                        end[i] = shapely.get_coordinates(substring(g, place, place+(1 if i else -1)*turn_area))
                if not covered and end is not None and end[i] is not None and len(end[i]) >= 2:
                    # The postprocessor can retry a turn even at an unchanged end.
                    # Protect the same length of path it would use for the headland.
                    outward = shapely.LineString(end[i])
                    if outward.length < P.turn_area - 1e-9:
                        continue
                    turn = substring(outward, 0., P.turn_area)
                    if not workable.covers(turn) or turn.distance(rim) < P.machine_width/2:
                        end[i] = None
                        s["turn_area_conflict"] = True
            if P.fs:
                curve = rip_cut_fn(row_line["rip"], a, b, P)
                if smooth_mask is not old:
                    curve = [(smooth_mask.project(old.interpolate(u)), smooth_mask.project(old.interpolate(v)))
                          for u, v in curve]
                    curve = [(u, v) for u, v in curve if v - u >= P.min_row - 1e-9]
                s["rip"] = curve
            new.append(s)
            if smooth_mask is not old and side is g:
                log["smoothing"].append({"original_id": row_line["id"], "from_m": a, "to_m": b,
                                         "hausdorff_m": smooth_mask.hausdorff_distance(old)})
        if previous < g.length:
            cut_out.append((row_line, "workable_edge", substring(g, previous, g.length)))
    log["trimming"] = [{"original_id": s["id"], "length_m": g.length} for s, _, g in cut_out]
    return new, cut_out
