"""Deviation of the straight lines between stakes from the planned line. A separate horizontal check."""
import argparse
from collections import defaultdict
import csv
from functools import partial
from hashlib import sha256
import heapq
import json
import math
from pathlib import Path
import sys

import numpy as np
import shapely
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial import cKDTree

import stake_clearance
import stake_out as kit
import common as k
from check_paths import finalized, point_item
from check_crossings import Chord, MARGIN_M, shared_search, movement_check


# 1 nm for computation edge cases, a millionth of the stored precision.
NOISE_M = 1e-9


def places(g, separation):
    return shapely.get_coordinates(shapely.line_interpolate_point(g, separation))


def segment(g, p, s, left_side, right_side, round_off=True, *, chord=None):
    """The plan point farthest from the chord over the whole spacing, and its deviation."""
    # Distance to a finite segment is convex. On each straight piece it takes its maximum
    # at one of the two end points.
    i, j = np.searchsorted(s, [left_side, right_side])
    a, b = places(g, [left_side, right_side])
    curve = np.vstack((a, p[i:j], b))
    step = np.r_[left_side, s[i:j], right_side]
    raw = np.asarray([a, b])
    xy = np.round(raw, 3) if round_off else raw
    if chord is not None:
        xy = chord
    if np.array_equal(xy[0], xy[1]):
        raise ValueError("Two stakes of a chord fall on the same place. Use a larger stake spacing.")
    separation = shapely.distance(shapely.points(curve), shapely.LineString(xy))
    maximum = float(separation.max())
    pos = int(np.argmax(separation >= maximum-NOISE_M))
    return maximum, float(step[pos])


def uniform(t, extra_plus):
    """The longest division between the original stakes gets the next dividing point."""
    # At equal nominal length the first stake number decides. Keep the computation noise from
    # subtracting two chainages out of the ranking only.
    row_line = [(-round(float(x), 9), i, 1) for i, x in enumerate(np.diff(t))]
    heapq.heapify(row_line)
    for _ in range(extra_plus):
        _, i, n_items = heapq.heappop(row_line)
        heapq.heappush(row_line, (-round((t[i+1]-t[i])/(n_items+1), 9), i, n_items+1))
    return sorted([t[-1], *(v for _, i, n_items in row_line
                            for v in np.linspace(t[i], t[i+1], n_items, endpoint=False))])


def cross_sections(g, t, tolerance):
    """Both densifications split the spacings of the original stakes with the end points unchanged."""
    p, s = point_item(g)
    # Do not count the end point as an inner vertex if the two lengths differ in the last digit.
    s[-1] = g.length
    if (len(t) < 2 or t[0] != 0 or abs(t[-1]-s[-1]) > 1e-7 or not np.all(np.diff(t) > 0)
            or not np.isfinite(t).all() or not .001 <= tolerance < math.inf):
        raise ValueError("Needs increasing chainages covering the whole line and a tolerance of at least 1 mm.")
    t = [*map(float, t[:-1]), float(g.length)]
    original = []
    further = []
    for i, (a, b) in enumerate(zip(t, t[1:]), 1):
        d, pos = segment(g, p, s, a, b)
        original.append(dict(first=i, last=i+1, onset_m=a, end_m=b, cross_section_m=pos,
                            raw_m=segment(g, p, s, a, b, False)[0], deviation_m=d))
        if d <= tolerance+NOISE_M:
            continue
        if not a < pos < b:
            raise ValueError("The requested error cannot be reached with the precision of the coordinates.")
        further.append(pos)
        pending = [(a, pos), (pos, b)]
        while pending:
            left_side, right_side = pending.pop()
            error, middle = segment(g, p, s, left_side, right_side)
            if error > tolerance+NOISE_M:
                if not left_side < middle < right_side:
                    raise ValueError("The requested error cannot be reached with the precision of the coordinates.")
                further.append(middle)
                pending.extend(((left_side, middle), (middle, right_side)))
    return p, s, original, {"original": t, "kink": sorted(t+further),
                            "uniform": uniform(t, len(further))}


def total_sum(g, p, s, t, tolerance, fixed=None):
    xy = (np.array([fixed[u] for u in t]) if fixed is not None else np.round(places(g, t), 3))
    error = [segment(g, p, s, left_side, right_side, chord=xy[i:i+2])[0]
            for i, (left_side, right_side) in enumerate(zip(t, t[1:]))]
    mm = shapely.LineString(np.rint(1000*xy))
    return shapely.LineString(xy), dict(point_count=len(t), spacing_count=len(error), large_count=sum(v > tolerance+NOISE_M for v in error),
                   largest_m=max(error), minimal_spacing_m=float(np.min(np.diff(t))),
                   shortest_m=float(np.min(np.linalg.norm(np.diff(xy, axis=0), axis=1))),
                   self_intersecting=not mm.is_simple, closed=mm.is_closed)


def section_cut(a, b):
    """With whole-millimetre input, touching must not depend on the projection offset."""
    x, y = shapely.get_coordinates(a), shapely.get_coordinates(b)
    u, v = np.rint(1000*x), np.rint(1000*y)
    if np.array_equal(x, u/1000) and np.array_equal(y, v/1000):
        g = shapely.LineString(u).intersection(shapely.LineString(v))
        return shapely.transform(g, lambda p: p/1000)
    return a.intersection(b)


def section_cuts(lines):
    """Every intersecting pair. A stable order follows the order of the input lines."""
    names_list = list(lines)
    drawing = list(lines.values())
    tree_index = shapely.STRtree(drawing)
    pairs = {}
    for i, g in enumerate(drawing):
        for j in sorted(tree_index.query(g)):
            if j > i:
                part_no = section_cut(g, drawing[j])
                if not part_no.is_empty:
                    pairs[names_list[i], names_list[j]] = part_no
    return pairs


def relations(pairs):
    return [dict(first=a, second=b, type_name=g.geom_type,
                 part_count=int(shapely.get_num_geometries(g)), shared_length_m=g.length)
            for (a, b), g in pairs.items()]


def displacements(plan, trial, tolerance):
    """An intersection point can be paired with at most one other point."""
    items_list = []
    for a, b in sorted(plan.keys() | trial.keys()):
        x, y = plan.get((a, b)), trial.get((a, b))
        spacing = any(g is not None and g.length > 0 for g in (x, y))
        info = dict(first=a, second=b, overlap=spacing, pair_count=None,
                    from_plan_m=None, from_attempt_m=None)
        if not spacing:
            info["pair_count"] = 0
            if x is not None and y is not None:
                p, q = shapely.get_coordinates(x), shapely.get_coordinates(y)
                u, v = cKDTree(p), cKDTree(q)
                info["from_plan_m"] = float(v.query(p)[0].max())
                info["from_attempt_m"] = float(u.query(q)[0].max())
                edges = u.sparse_distance_matrix(v, tolerance+NOISE_M, output_type="coo_matrix")
                edges.data.fill(1.)  # Zero distance between identical places is an allowed edge too.
                par = maximum_bipartite_matching(edges.tocsr(), perm_type="column")
                info["pair_count"] = int(np.count_nonzero(par >= 0))
        items_list.append(info)
    return items_list


SEARCH = ("minimum", "separation", "intercept")


def route(edges):
    """Fewest segments first. At equal count the smallest maximum deviation."""
    best_one = [(0, 0.)]
    for row_line in edges[1:]:
        best_one.append(min(((best_one[i][0]+1, max(best_one[i][1], d))
                            for i, d in row_line if best_one[i]), default=None))
    if not best_one[-1]:
        return None
    # The last edge can hide the difference between partial results. Going backwards,
    # pick the first predecessor within the best error bound of the whole spacing.
    j = len(edges)-1
    chain = [j]
    maximum = best_one[-1][1]
    while j:
        j = min(i for i, d in edges[j] if best_one[i] and best_one[i][0]+1 == best_one[j][0]
                and max(best_one[i][1], d) <= maximum+NOISE_M)
        chain.append(j)
    return chain[::-1]


def as_many(curve, chord, the_rest):
    """Relations of a single replacement chord with the other, untouched lines."""
    for g in the_rest:
        a, b = section_cut(curve, g), section_cut(chord, g)
        if a.length or b.length:
            return False
        if shapely.get_num_coordinates(a) != shapely.get_num_coordinates(b):
            return False
    return True


LOCATIONS = ("peak", "midway", "breadth")


def place_candidates(s, a, b, lower, mode):
    """Densification always keeps the vertices. The two issued places are mandatory."""
    u = np.r_[a, s[(a < s) & (s < b)], b]
    if mode == "peak":
        return u
    more = [u, (u[:-1]+u[1:])/2]
    if mode == "breadth" and b-a > lower+.001:
        more.append([a+(lower+.001), b-(lower+.001)])
    return np.unique(np.concatenate(more))


def candidate_places(g, p, s, a, b, lower, mode):
    u = place_candidates(s, a, b, lower, mode)
    mark = (a < s) & (s < b)
    curve = places(g, u)
    base = np.r_[a, s[mark], b]
    m = np.searchsorted(u, base)
    curve[m[1:-1]] = p[mark]
    xy = np.round(curve, 3)
    if mode != "peak":
        # The midpoint of two whole-millimetre coordinates is often exactly half a mm.
        # Start from integers here and round ties to even.
        halves = np.searchsorted(u, (base[:-1]+base[1:])/2)
        mm = np.rint(1000*curve[m])
        whole = (mm/1000 == curve[m])
        exact = (whole[:-1] & whole[1:] & (halves != m[:-1])[:, None] & (halves != m[1:])[:, None])
        xy[halves] = np.where(exact, np.rint((mm[:-1]+mm[1:])/2)/1000, xy[halves])
    return u, curve, xy, m


def fewest(g, p, s, a, b, tolerance, lower, the_rest, *, title=None, loop_ring=None, mode="peak", stash=None):
    """Forward connections of the two issued points and the candidates in between."""
    u, curve, xy, base = candidate_places(g, p, s, a, b, lower, mode)
    if stash is not None:
        stash.update(zip(u, xy, strict=True))
    edges = {mode: [[] for _ in u] for mode in SEARCH}
    for j in range(1, len(u)):
        for i in range(j):
            if np.array_equal(xy[i], xy[j]):
                continue
            d, _ = segment(g, p, s, u[i], u[j], chord=xy[[i, j]])
            if d > tolerance+NOISE_M:
                continue
            edges["minimum"][j].append((i, d))
            if loop_ring is not None:
                loop_ring.append(Chord(title, float(u[i]), float(u[j]), shapely.LineString(xy[[i, j]]), d))
            if np.linalg.norm(xy[i]-xy[j])+NOISE_M < lower:
                continue
            edges["separation"][j].append((i, d))
            if the_rest:
                real_pts = np.r_[i, base[(i < base) & (base < j)], j]
            if not the_rest or as_many(shapely.LineString(curve[real_pts]), shapely.LineString(xy[[i, j]]), the_rest):
                edges["intercept"][j].append((i, d))
    outcome = {}
    for mode, paths in edges.items():
        chain = route(paths)
        outcome[mode] = u[chain].tolist() if chain else None
    return outcome


def search(title, g, p, s, t, tolerance, lower, the_rest, manifest, loop_ring, place, stash):
    rows = {mode: [0.] for mode in SEARCH}
    for i, (a, b) in enumerate(zip(t, t[1:]), 1):
        best_one = fewest(g, p, s, a, b, tolerance, lower, the_rest, title=title, loop_ring=loop_ring, mode=place, stash=stash)
        for mode, allocation in best_one.items():
            if allocation is None:
                manifest[mode].append(dict(line=title, first=i, last=i+1))
            else:
                rows[mode].extend(allocation[1:])
    return rows


def fill_row_gaps(lines, first, check, tolerance, lower):
    """Split spans where two rows come too close, then try removing redundant inserts."""
    trial = first.copy()
    stations = {}
    extra = defaultdict(set)
    vertices = {}
    minimum = max(kit.MERGE_DIST_M, lower or 0.)

    def recheck():
        return check({name: value[0] for name, value in trial.items()}).get("conflicts")

    def shape(name, t):
        return total_sum(lines[name][0], *vertices[name], t, tolerance)

    # Each inserted station is a distinct existing vertex. Stop when no
    # offending span admits another split or a drawing cannot be checked.
    pending = recheck()
    if not pending or any(pair["planned_m"] < pair["limit_m"] - 1e-6 for pair in pending):
        return None
    issued = {name: set(t) for name, (_, t) in lines.items()}

    def long_enough(name, positions):
        new = [a not in issued[name] or b not in issued[name] for a, b in zip(positions, positions[1:])]
        xy = np.round(places(lines[name][0], positions), 3)
        return np.all(np.linalg.norm(np.diff(xy, axis=0), axis=1)[new] + NOISE_M >= minimum)

    while pending:
        spans = {(pair[side], i - 1) for pair in pending for side in ("a", "b")
                 for i in pair[side + "_spans"]}
        insert = defaultdict(set)
        for name, i in sorted(spans):
            g, fixed = lines[name]
            if name not in stations:
                stations[name] = list(fixed)
                vertices[name] = point_item(g)
            a, b = stations[name][i:i+2]
            deviation, x = segment(g, *vertices[name], a, b)
            if deviation <= .001 or not a < x < b:
                continue
            if long_enough(name, [a, x, b]):
                insert[name].add(x)
        if not insert:
            return None
        for name, adding in insert.items():
            extra[name].update(adding)
            stations[name] = sorted([*stations[name], *adding])
            trial[name] = shape(name, stations[name])
        pending = recheck()
    if pending is None:
        return None

    for name in sorted(extra):
        for x in sorted(extra[name], reverse=True):
            shorter = [s for s in stations[name] if s != x]
            if not long_enough(name, shorter):
                continue
            before = trial[name]
            trial[name] = shape(name, shorter)
            if recheck() == []:
                stations[name] = shorter
                extra[name].remove(x)
            else:
                trial[name] = before
    added = {name: sorted(positions) for name, positions in extra.items() if positions}
    return trial, added


def measure_it(lines, tolerance, lower=None, elapsed=None, place="peak", radius=None, *,
               row_check=None, allowance_check=None):
    segments, variants_list = {}, {}
    if radius is not None and (elapsed is None or not 0 < radius < tolerance):
        raise ValueError("The position uncertainty test needs --together and a positive radius below the tolerance.")
    if place not in LOCATIONS or (place != "peak" and lower is None):
        raise ValueError("Adding more candidate places needs --minimum-spacing and a known candidate set.")
    if elapsed is not None and (lower is None or not 0 < elapsed < math.inf):
        raise ValueError("The joint search needs --minimum-spacing and a finite, positive time limit.")
    stash = defaultdict(dict)
    loop_ring = [] if elapsed is not None else None
    if lower is not None:
        if not 0 < lower < math.inf:
            raise ValueError("The minimum distance must be finite and positive.")
        left_out = {mode: [] for mode in SEARCH}
        tree_index = shapely.STRtree([g for g, _ in lines.values()])
        names_list = list(lines)
    for title, (g, separation) in lines.items():
        p, s, segments[title], modes = cross_sections(g, separation, tolerance)
        if lower is not None:
            # Every chord lies within the line's bounding box, and can stick out only
            # because of the rounding of the stake coordinates.
            x, y, xx, yy = g.bounds
            other = [tree_index.geometries[i] for i in tree_index.query(shapely.box(x-.001, y-.001, xx+.001, yy+.001))
                     if names_list[i] != title]
            part_no = search(title, g, p, s, modes["original"], tolerance, lower, other, left_out, loop_ring, place, stash[title])
            modes.update({mode: row_line for mode, row_line in part_no.items() if not left_out[mode]})
        for mode, allocation in modes.items():
            fixed = stash[title] if mode in SEARCH else None
            variants_list.setdefault(mode, {})[title] = total_sum(g, p, s, allocation, tolerance, fixed)
    original = section_cuts({title: v[0] for title, v in lines.items()})
    data_items = {}
    if lower is not None:
        for mode in SEARCH:
            if left_out[mode]:
                variants_list.pop(mode, None)
                data_items[mode] = dict(faulty_spacings=left_out[mode])
    together = {}
    if elapsed is not None:
        length = {n: g.length for n, (g, _) in lines.items()}
        modification = [("together", "minimum", 0.), ("together_dist", "separation", lower)]
        if radius is not None:
            modification = [("with_movement", "separation", lower)]
        for title, base, minimum in modification:
            if left_out[base]:
                data_items[title] = dict(faulty_spacings=left_out[base])
                continue
            if radius:
                separation = tolerance-MARGIN_M
                edges = [e for e in loop_ring if e.error_m+radius <= separation
                        and e.segment.length >= minimum+2*(radius+MARGIN_M)]
            else:
                separation = tolerance+NOISE_M
                edges = [e for e in loop_ring if e.segment.length+NOISE_M >= minimum]
            paths, notes_map = shared_search(edges, length, original, separation, elapsed, radius or 0.)
            if paths is None:
                if "no_candidate" in notes_map:
                    notes_map["no_candidate"] = [
                        dict(first=a, second=b, first_cross_section_m=lines[a][0].project(shapely.Point(xy)),
                             second_cross_section_m=lines[b][0].project(shapely.Point(xy)))
                        for a, b, xy in sorted(notes_map["no_candidate"])]
                data_items[title] = dict(search=notes_map)
                continue
            together[title] = (paths, notes_map, minimum)
            variants_list[title] = {}
            for n, (g, _) in lines.items():
                if not {r["onset_m"] for r in segments[n]} <= set(paths[n]) or paths[n][-1] != length[n]:
                    raise ArithmeticError("The search left out an original stake.")
                variants_list[title][n] = total_sum(g, *point_item(g), paths[n], tolerance, stash[n])
    if row_check:
        split = fill_row_gaps(lines, variants_list["original"], allowance_check or row_check, tolerance, lower)
        if split:
            variants_list["row_gaps"], added = split
    for mode, row_line in variants_list.items():
        m = {n: v[1] for n, v in row_line.items()}
        geom_info = {n: v[0] for n, v in row_line.items()}
        matching = defaultdict(list)
        for title, g in geom_info.items():
            for i, xy in enumerate(g.coords, 1):
                matching[xy].append([title, i])
        pairs = section_cuts(geom_info)
        data_items[mode] = {key_of: sum(v[key_of] for v in m.values()) for key_of in ("point_count", "spacing_count", "large_count")}
        data_items[mode].update(
            largest_m=max(v["largest_m"] for v in m.values()),
            minimal_spacing_m=min(v["minimal_spacing_m"] for v in m.values()),
            shortest_m=min(v["shortest_m"] for v in m.values()),
            repeated_places=[x for x in matching.values() if len(x) > 1],
            self_intersection=[n for n, v in m.items() if v["self_intersecting"] or v["closed"]],
            relations=relations(pairs),
            encounters=displacements(original, pairs, tolerance), lines=m)
        if row_check:
            data_items[mode]["row_clearance"] = row_check(geom_info)
        if allowance_check:
            data_items[mode]["row_allowance"] = allowance_check(geom_info)
        if mode == "row_gaps":
            target = "row_allowance" if allowance_check else "row_clearance"
            if data_items[mode][target].get("conflicts") != []:
                raise ArithmeticError("The measured gaps differ from the trial.")
            data_items[mode]["added_chainages_m"] = added
        if mode in together:
            paths, notes_map, minimum = together[mode]
            a = data_items[mode]
            if (a["spacing_count"] != notes_map["lower_segment_count"] or a["repeated_places"] or a["self_intersection"]
                    or a["large_count"] or a["shortest_m"]+NOISE_M < minimum):
                raise ArithmeticError("The re-measured layout differs from the search conditions.")
            for r in a["encounters"]:
                par = r["first"], r["second"]
                if (r["overlap"] or not r["pair_count"] or r["pair_count"] != shapely.get_num_coordinates(original[par])
                        or r["pair_count"] != shapely.get_num_coordinates(pairs[par])):
                    raise ArithmeticError("Not all meeting places can be paired again.")
            a.update(search=notes_map, cross_sections_m=paths)
            if radius:
                a["movement"] = movement_check(geom_info, original, tolerance, lower, radius, a["largest_m"])
    return dict(tolerance_m=tolerance, computation_tol_m=NOISE_M, plan_intersections=relations(original),
                minimum_spacing_m=lower, candidates=place, radius_m=radius, spacings=segments, trials=data_items)


def read_csv_file(path_of):
    with path_of.open(newline="", encoding="utf-8-sig") as f:
        reader_obj = csv.DictReader(f, strict=True)
        if reader_obj.fieldnames != kit.STAKE_HEADER:
            raise ValueError("The issued stake table is needed to compare the locations. Check the CSV header.")
        places = {}
        for r in reader_obj:
            ident = r["line_id"], int(r["seq_no"])
            if None in r or None in r.values() or ident in places:
                raise ValueError("Duplicate stake or invalid CSV row.")
            places[ident] = float(r["x"]), float(r["y"])
    return places


def produce(cfg, path_of, complete):
    """Reproduce the issued points, including when checking a legacy field sheet."""
    lines, ident, _ = _load(cfg, path_of, complete)
    return lines, ident


def _load(cfg, path_of, complete):
    sheet = path_of.report_dir/("09-stakeout.json" if complete else "04-stakeout.json")
    files_list = [path_of.guidelines, path_of.stakeout, path_of.landform, path_of.stakeout_csv, sheet]
    if complete:
        files_list.append(path_of.pattern)

    def fingerprint():
        for f in files_list:
            finalized(f)
        return {f.name: sha256(f.read_bytes()).hexdigest() for f in files_list}

    ident = fingerprint()
    info = json.loads(sheet.read_text(encoding="utf-8"))
    if info["step"] != sheet.stem or info["guidelines_only"] != (not complete):
        raise ValueError("The report does not come from the given release.")
    plan = [(v["line_id"], v["geom"]) for v in kit.start_lines(cfg, None)]
    kinks = {}
    row_line = None
    row_ids = set()
    if complete:
        # For an older release, also measure the deviation of a missing kink stake.
        segmented = {v["line_id"] for v in info["lines"] if v.get("segments")}
        row_line = k.read_layer(cfg, path_of.pattern, "rows")
        keyline_variants_geom = shapely.union_all([g for _, g in plan])
        skipped_items = []
        selected = row_line[row_line["selected"] == 1]
        for _, r in selected[selected["k"] == 0].iterrows():
            g = kit.line_to_stake(r)
            if r["mode"] not in ("straight", "polyline") and kit.coincides(g, keyline_variants_geom):
                skipped_items.append(str(r["id"]))
            else:
                row_ids.add(str(r["id"]))
                plan.append((str(r["id"]), g))
                if r["mode"] in ("straight", "polyline") and str(r["id"]) in segmented:
                    kinks[str(r["id"])] = kit.base_breaks(g)
        if sorted(skipped_items) != sorted(info["skipped_curved_k0"]):
            raise ValueError("The list of skipped rows differs from the plan.")
    names_list = {v["line_id"]: v["stake_count"] for v in info["lines"]}
    if (set(names_list) != set(dict(plan)) or len(plan) != len(names_list) or len(names_list) != len(info["lines"])
            or len(plan) != info["summary"]["line_count"]):
        raise ValueError("A line differs or is repeated in the plan or the stake list.")
    csv_location = read_csv_file(path_of.stakeout_csv)
    points = k.read_layer(cfg, path_of.stakeout, "stake_points")
    gpkg_location = {}
    for r in points.itertuples():
        if not isinstance(r.geometry, shapely.Point) or r.geometry.is_empty or (r.x, r.y) != (r.geometry.x, r.geometry.y):
            raise ValueError("The stored location and coordinate of a stake differ.")
        gpkg_location[r.line_id, r.seq_no] = r.x, r.y
    if (len(gpkg_location) != len(points) or gpkg_location != csv_location
            or len(points) != info["summary"]["stake_count"]):
        raise ValueError("The stake table and the layer differ, or contain a repeated stake.")

    pass_spacing = float(k.value(cfg, "stakeout.stake_spacing_m"))
    if not 0 < pass_spacing < math.inf:
        raise ValueError("The stake spacing must be finite and positive.")
    paths = [k.geoms_list(k.read_layer(cfg, path_of.landform, n, mandatory=False))
            for n in ("valley_lines", "ridge_lines")]
    lines = {}
    for title, g in plan:
        if g.length > len(points)*pass_spacing+1e-6:
            raise ValueError(f"The line cannot be covered with this many stakes ({title}).")
        separation = [s for s, _ in kit.stake_places(g, pass_spacing, *paths, kinks=kinks.get(title))]
        # The GeoPackage and the instrument also round to mm. The exact arc length has to be
        # recreated; it cannot be derived from a rounded point.
        xy = np.round(places(g, separation), 3)
        if len(separation) != names_list[title] or any(tuple(x) != csv_location.pop((title, i), None) for i, x in enumerate(xy, 1)):
            raise ValueError(f"The line, stake spacing or crossing does not reproduce the stake locations ({title}).")
        lines[title] = g, separation
    if csv_location or fingerprint() != ident:
        raise ValueError("Extra stake, or a file changed while it was being read.")
    return lines, ident, (row_line, row_ids)


def verification(config, complete, tolerance, lower=None, elapsed=None, place="peak", radius=None, *,
                 row_allowance=0.):
    if type(row_allowance) not in (int, float) or not 0 <= row_allowance <= sys.float_info.max:
        raise ValueError("--row-allowance must be finite and nonnegative.")
    ident = sha256(config.read_bytes()).hexdigest()
    cfg = k.load_config(config)
    k.check_project_crs(cfg)
    paths = k.file_paths(cfg)
    lines, files_list, (rows, staked) = _load(cfg, paths, complete)
    if complete:
        # Matching the staked lines alone cannot detect a missing neighbour.
        # Include unselected rows and the selection flags in the step 09 comparison.
        issued = k.read_status(cfg)["steps"].get("09-stakeout", {})
        expected = issued.get("input_sha256", {}).get(f"{paths.pattern}|rows")
        digest = sha256()
        k.update_layer_hash(digest, "rows", rows)
        if digest.hexdigest() != expected:
            raise ValueError("The complete row layer cannot be matched to the issued stake sheet.")
        rows = rows[rows["selected"] == 1]
    if sha256(config.read_bytes()).hexdigest() != ident:
        raise ValueError("The configuration has changed.")
    limits = stake_clearance.limits(cfg, rows)
    if row_allowance:
        if limits is None or len(rows) < 2 or not staked:
            raise ValueError("--row-allowance needs step 09 and two selected rows, including a bundle row "
                             "and at least one row with its own stakes.")
        if not math.isfinite(limits[0] + 2.*row_allowance):
            raise ValueError("--row-allowance is too large for the row gap check.")

    def row_check(trial, *, allowance=0.):
        # Never replace a row by the stakes of a nearby guideline. Keep every
        # row without its own stake list at its original geometry.
        try:
            return stake_clearance.check(rows, limits, {i: trial[i] for i in staked}, allowance=allowance)
        except ValueError as error:
            # Some trials are self-intersecting. Keep the other diagnostics.
            return {"unavailable": str(error)}

    assessment = measure_it(lines, tolerance, lower, elapsed, place, radius,
                            row_check=row_check if limits is not None else None,
                            allowance_check=partial(row_check, allowance=row_allowance) if row_allowance else None)
    if row_allowance:
        assessment["row_allowance_m"] = row_allowance
    return dict(config_sha256=ident, files_sha256=files_list, complete=complete, **assessment)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--guidelines", action="store_true", help="After step 04, before the complete stakeout.")
    p.add_argument("--tolerance", type=float, required=True, help="Horizontal deviation to test, in metres.")
    p.add_argument("--minimum-spacing", type=float, help="Separate point count search, also with this lower distance (m).")
    p.add_argument("--candidates", choices=LOCATIONS, default="peak", help="Intermediate places for the search.")
    p.add_argument("--together", type=float, metavar="SECONDS",
                   help="Joint intersection pairing for the two searches. Time limit per solver (s).")
    p.add_argument("--movement", type=float, metavar="M",
                   help="Possible horizontal shift of the points (m). The joint search then runs only with this.")
    p.add_argument("--row-allowance", type=float, default=0., metavar="M",
                   help="Extra gap (m) per row with its own stakes after step 09. Independent of --movement.")
    p.add_argument("--target", type=Path, required=True, help="New JSON file. Not a stakeout sheet.")
    a = p.parse_args(argv)
    try:
        k.file_paths(k.load_config(a.config), sources=(a.target,))
        info = verification(a.config, not a.guidelines, a.tolerance, a.minimum_spacing, a.together, a.candidates,
                            a.movement, row_allowance=a.row_allowance)
        text_value = json.dumps(info, ensure_ascii=False, indent=2, allow_nan=False)
        with a.target.open("x", encoding="utf-8") as f:
            f.write(text_value+"\n")
        for mode, v in info["trials"].items():
            if "point_count" not in v and "search" in v:
                reason = {"no_candidate_found": "not every required place has a candidate",
                      "did_not_finish": "the search did not finish",
                      "no_solution": "no solution with the places tried"}
                print(f"{mode} – {reason[v['search']['status']]}.")
                continue
            if v.get("faulty_spacings"):
                print(f"{mode} – no solution for {len(v['faulty_spacings'])} original spacings.")
                continue
            print(f"{mode} – {v['point_count']} points, {v['large_count']}/{v['spacing_count']} spacings above the limit, "
                  f"largest deviation {v['largest_m']:.4f} m")
            if mode == "row_gaps":
                count = sum(len(x) for x in v["added_chainages_m"].values())
                print(f"  {count} extra points to check row gaps only. No change to the stake sheet.")
            gap = v.get("row_clearance")
            if gap and "unavailable" in gap:
                print(f"  Cannot check gaps between rows: {gap['unavailable']}")
            elif gap:
                print(f"  Straight connections on {gap['staked_rows']} of {gap['rows']} rows. "
                      f"Row pairs below their minimum gap: {len(gap['conflicts'])}.")
            allowed = v.get("row_allowance")
            if allowed and "unavailable" in allowed:
                print(f"  Cannot check row allowance: {allowed['unavailable']}")
            elif allowed:
                print(f"  Row pairs below the limit with a {a.row_allowance} m allowance per staked row: "
                      f"{len(allowed['conflicts'])}.")
    except (ValueError, OSError, KeyError, TypeError, csv.Error, ArithmeticError) as error:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the stake spacing check failed. {error}")


if __name__ == "__main__":
    main()
