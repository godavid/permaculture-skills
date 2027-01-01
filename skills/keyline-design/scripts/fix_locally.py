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


def _can_follow(part, P):
    """Check continuous curvature before and after rounding to the output grid."""
    return all(line.is_valid and not line.is_closed and line.is_simple
               and not m.tight_curves(line, P.r_machine, continuous=True)
               for line in (part, k._round_geom(part)))


def trim_end_bend(g, P):
    """Remove one irreparable end bend only if a row and its full approach fit."""
    if P.turn_area <= 0 or g.length < P.min_row + P.turn_area:
        return None
    faults = m.tight_curves(g, P.r_machine, continuous=True)
    if len(faults) != 1:
        return None
    u, v = faults[0]
    if u < P.min_row and g.length - v >= P.min_row + P.turn_area:
        a, b = v + P.turn_area, g.length
        turn = substring(g, a, v)
        with_turn = substring(g, v, b)
    elif g.length - v < P.min_row and u >= P.min_row + P.turn_area:
        a, b = 0., u - P.turn_area
        turn = substring(g, b, u)
        with_turn = substring(g, a, u)
    else:
        return None
    kept = substring(g, a, b)
    if kept.length < P.min_row or turn.length < P.turn_area - 1e-9:
        return None
    if not all(_can_follow(part, P) for part in (kept, turn, with_turn)):
        return None
    return a, b, kept


def _place_turn(g, i, approach, a, b, free, half, P, blocked, gradient=None):
    """Measure inwards from one end. Beyond the row, follow the old approach."""
    path = shapely.LineString([*(g if i else g.reverse()).coords, *approach[1:]])
    room = max(0., b - a - P.min_row)
    reason = "headland"
    first_clear = None
    for shift in np.linspace(0., room, math.ceil(2 * room / P.step) + 1):
        station = g.length - shift
        turn = substring(path, station, station + P.turn_area)
        footprint = turn.buffer(half, cap_style="flat")
        if not free.covers(footprint) or blocked(turn):
            continue
        remain = substring(g, a, b - shift) if i else substring(g, a + shift, b)
        own = remain.buffer(P.row_spacing / 2, cap_style="flat")
        if footprint.intersection(own).area > 1e-7:
            continue
        # Include every measuring triple across this join. The far end may still need
        # its own cut. Check the entire path again once both stations are known.
        entry = substring(path, max(0., station - 2 * max(m.STEPS)), station + P.turn_area)
        if _can_follow(turn, P) and _can_follow(entry, P):
            if gradient is not None and (fault := gradient(remain)):
                if first_clear is None:
                    first_clear = float(shift), fault
                reason = fault
                continue
            return float(shift), turn, first_clear
    return reason


def fit_approaches(rows, workable, P, log, half_width, cut_rip, checks, gradient=None):
    """Reserve full approaches. A dropped piece must not block a surviving one."""
    tree = shapely.STRtree([s["geom"] for s in rows])
    blocked, reserve = checks
    cuts = []
    log["new_ends"] = []
    pending = {j for j, row in enumerate(rows) if row.get("new_turns")}
    removed = set()

    def try_piece(j, ignored, commit, *, reverse=False):
        """None on success, otherwise the reason. Probes and failed trials change nothing."""
        row = rows[j]
        g = row["geom"]
        near = tree.query(g, predicate="dwithin", distance=P.turn_area + P.row_spacing)
        strips = [rows[i]["geom"].buffer(P.row_spacing / 2, cap_style="flat")
                  for i in near if i != j and i not in ignored]
        free = workable.difference(shapely.union_all(strips)) if strips else workable
        shapely.prepare(free)
        half = half_width(P, row.get("infill_row"))
        a, b = 0., g.length
        turns = {}
        ends = row["new_turns"]
        check_grade = gradient is not None and not P.fs
        for i in (reversed(ends) if reverse else ends):
            record = ends[i]
            other = turns[1-i][1] if 1-i in turns else None
            # Moving either end changes the gradient windows. Measure only once
            # both ends are known, and never apply the rip limit to a tree row.
            last = len(turns) + 1 == len(ends)
            result = _place_turn(g, i, record["approach"], a, b, free, half, P,
                                 lambda turn: blocked(j, turn, ignored, other),
                                 gradient if check_grade and last else None)
            if isinstance(result, str):
                return result
            shift, turn, _ = turns[i] = result
            if i:
                b -= shift
            else:
                a += shift
        part = substring(g, a, b)
        if part.length < P.min_row:
            return "headland"
        coords = list(part.coords)
        if 0 in turns:
            coords = turns[0][1].coords[:0:-1] + coords
        if 1 in turns:
            coords += turns[1][1].coords[1:]
        if not _can_follow(shapely.LineString(coords), P) or not _can_follow(part, P):
            return "tight_curve"
        if not commit:
            return None

        row["geom"] = part
        if P.fs:
            row["rip"] = cut_rip(row["rip"], a, b, P)
        source = row.pop("before_cut")
        for i, (shift, turn, first_clear) in turns.items():
            # The first clear station splits the approach cut from the extra
            # distance needed to leave an acceptable gradient.
            clearance, fault = first_clear or (shift, None)
            split = g.length - clearance if i else clearance
            if clearance:
                cuts.append((row, "headland", substring(g, split, g.length) if i else substring(g, 0., split)))
            if fault:
                cuts.append((row, fault, substring(g, b, split) if i else substring(g, split, a)))
            row["l1_end"][i] = shapely.get_coordinates(turn)
            x, y = turn.coords[0]
            record = row["new_turns"][i]
            record.update(x=x, y=y, approach=list(turn.coords), inward_m=shift,
                          s_m=source.project(shapely.Point(x, y)))
            reserve(turn.buffer(half, cap_style="flat"), turn)
            log["new_ends"].append(record)
        return None

    def fit(j, ignored, commit):
        reason = try_piece(j, ignored, commit)
        if reason in ("gradient_p90", "gradient_max") and len(rows[j]["new_turns"]) == 2:
            # Let the opposite end move past the bad windows instead.
            if not try_piece(j, ignored, commit, reverse=True):
                return None
        return reason

    def drop(j, reason):
        pending.remove(j)
        removed.add(j)
        cuts.append((rows[j], reason, rows[j]["geom"]))

    while pending:
        # Release pieces that cannot fit even without their undecided neighbours.
        # A committed piece only shrinks, so the original spatial index remains a superset.
        steep = {}
        if len(pending) > 1:
            ignore = removed | pending
            for j in sorted(pending):
                reason = fit(j, ignore, commit=False)
                if reason in ("gradient_p90", "gradient_max") and len(rows[j]["new_turns"]) == 2:
                    # A neighbour can force the first end past a steep stretch.
                    # Try the actual constraints before discarding this piece.
                    steep[j] = reason
                elif reason:
                    drop(j, reason)
        if not pending:
            break
        count = len(pending)
        for j in sorted(pending):
            reason = fit(j, removed, commit=True)
            if not reason:
                pending.remove(j)
        if len(pending) == count:
            # A piece that failed even on its own must not take the only
            # approach of a viable neighbour. Otherwise prefer design order.
            if steep:
                j = max(steep)
                drop(j, steep[j])
            else:
                drop(max(pending), reason)
    log["trimming"].extend({"original_id": s["id"], "length_m": g.length, "reason": reason}
                            for s, reason, g in cuts)
    return [row for i, row in enumerate(rows) if i not in removed], cuts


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
            if (log.get("trim_end_bends") and smooth_mask is old
                    and turn_area and log.get("continuous") and end is not None):
                shortened = trim_end_bend(old, P)
                if shortened is not None:
                    # Stations on an edge-clipped piece start at a, not at the original row head.
                    # Only the cut end moves. Keep the opposite station (and its approach) exact.
                    left, right, old = shortened
                    if left:
                        cut_out.append((row_line, "tight_curve", substring(g, a, a + left)))
                        a += left
                    else:
                        cut_out.append((row_line, "tight_curve", substring(g, a + right, b)))
                        b = a + right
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
                    point = g.interpolate(place)
                    record = {"original_id": row_line["id"], "s_m": place, "x": point.x, "y": point.y}
                    log["new_ends"].append(record)
                    s.setdefault("new_turns", {})[i] = record
                    if turn_area:
                        end[i] = shapely.get_coordinates(substring(g, place, place+(1 if i else -1)*turn_area))
                        record.update(approach=end[i].tolist(), infill_row=bool(s.get("infill_row")))
                        s["before_cut"] = g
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
