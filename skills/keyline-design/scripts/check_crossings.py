"""Joint layout of the stake spacings with an unambiguous pairing of intersections."""
from collections import defaultdict
from dataclasses import dataclass
import math
import time
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
import shapely


@dataclass(frozen=True)
class Chord:
    title: str
    left_side: float
    right_side: float
    segment: shapely.LineString
    error_m: float


# The position uncertainty test narrows the allowed range.
# This is the computation margin; give the radius of the field error separately.
MARGIN_M = 1e-8


def two_directions(x):
    """Unit vector of the direction and length of the segment in mm."""
    d = x[1]-x[0]
    h = math.hypot(*d)
    return d/h, h


def connects(u, v, h, r):
    # The projection of two consecutive forward directions onto the direction of their
    # sum is |u+v|/2. The change caused by a shift is at most 2r.
    return math.hypot(*(u+v))*h > 4*r


def corner_points(a, b, u, v, intercept, r):
    """The four extreme places of the meeting in millimetres, or no proven margin."""
    if intercept.geom_type != "Point" or intercept.is_empty:
        return None
    # If every end point is farther than 2r from the other segment,
    # the meeting cannot slide off the segment or turn into an overlap.
    if any(line.boundary.distance(other) <= 2*r for line, other in ((a, b), (b, a))):
        return None
    d = abs(u[0]*v[1]-u[1]*v[0])
    if d <= 1e-12:
        return None
    # Two infinite strips of width ±r intersect in a parallelogram.
    # Distance is convex, so checking the four corners is enough.
    x, y = (u+v)*(r/d), (u-v)*(r/d)
    return np.array([intercept.x, intercept.y])+np.array([x, y, -x, -y])


def suitable(place, targets, separation):
    return np.flatnonzero(np.all(np.linalg.norm(targets[:, None, :]-place/1000, axis=2) <= separation, axis=1))


def shared_search(edges, length, original, separation, elapsed, radius=0., *, boundary=None):
    """Every original meeting needs exactly one partner. By default the goal is the segment count."""
    if any(g.length for g in original.values()):
        raise ValueError("The original lines share a segment. Point pairing has no meaning there; remove the overlap.")
    row_line, column, value, lower, upper = [], [], [], [], []

    def condition(members, a, b):
        for i, x in members:
            row_line.append(len(lower))
            column.append(i)
            value.append(x)
        lower.append(a)
        upper.append(b)

    # No edge may cross the boundary of an original stake spacing.
    # Edges point strictly forward, so there is no separate cycle.
    balance = defaultdict(list)
    for title, end in length.items():
        balance[title, 0.] = []
        balance[title, end] = []
    for i, e in enumerate(edges):
        balance[e.title, e.left_side].append((i, 1))
        balance[e.title, e.right_side].append((i, -1))
    for (title, u), members in balance.items():
        target = int(u == 0) - int(u == length[title])
        condition(members, target, target)

    # An intersection point may lie on the start vertex or the open inner segment.
    # The closing vertex counts only at the end of the whole line.
    mandatory = {par: [[] for _ in shapely.get_coordinates(g)] for par, g in original.items()}
    places = {par: shapely.get_coordinates(g) for par, g in original.items()}
    next_i = len(edges)
    # The segment ends taken are whole millimetres. So the offset creates no false gap
    # or new intersection when touching is computed.
    mm = [shapely.LineString(np.rint(shapely.get_coordinates(e.segment)*1000)) for e in edges]
    tree_index = shapely.STRtree(mm)
    r = 1000*(radius+MARGIN_M) if radius else 0.
    if r:
        direction = [two_directions(shapely.get_coordinates(segment)) for segment in mm]
    for i, a in enumerate(edges):
        pairs = (tree_index.query(mm[i], predicate="dwithin", distance=2*r) if r
                 else tree_index.query(mm[i], predicate="intersects"))
        for j in sorted(pairs):
            if j <= i:
                continue
            b = edges[j]
            same = a.title == b.title
            if same and max(a.left_side, b.left_side) < min(a.right_side, b.right_side):
                continue  # Neither path may use overlapping chainage spacings.
            together = [(i, 1), (j, 1)]
            if r and same:
                u, h = direction[i]
                v, k = direction[j]
                if ((a.right_side != b.left_side and b.right_side != a.left_side)
                        or not connects(u, v, min(h, k), r)):
                    condition(together, 0, 1)
                continue
            g = mm[i].intersection(mm[j])
            if g.is_empty or g.length:
                condition(together, 0, 1)
                continue
            if same:
                if a.right_side != b.left_side and b.right_side != a.left_side:
                    condition(together, 0, 1)
                continue
            if r:
                place = corner_points(mm[i], mm[j], direction[i][0], direction[j][0], g, r)
            else:
                xy = (g.x, g.y)
                if xy in mm[i].coords and xy in mm[j].coords:
                    condition(together, 0, 1)
                    continue
                if any(e.right_side < length[e.title] and xy == mm[k].coords[-1] for k, e in ((i, a), (j, b))):
                    continue
                place = np.asarray([xy])
            par = (a.title, b.title)
            candidate = []
            if place is not None and par in places:
                for k in suitable(place, places[par], separation):
                    candidate.append((next_i, 1))
                    mandatory[par][k].append((next_i, 1))
                    next_i += 1
            # If these two segments are chosen together, exactly one pairing must be
            # chosen. With no nearby original place the pair is forbidden.
            if candidate:
                for idx in (i, j):
                    condition([*candidate, (idx, -1)], -1, 0)
            condition([*together, *((k, -1) for k, _ in candidate)], 0, 1)
    for items_list in mandatory.values():
        for candidate in items_list:
            condition(candidate, 1, 1)

    # By default every chosen chord costs one unit. In the separate elevation search
    # the number of chords decides after the rounded first length.
    cost = np.ones(len(edges))
    if boundary is not None:
        shorten, second, boundary_m, at_most = boundary
        if (len(shorten) != len(edges) or len(second) != len(edges)
                or any(type(x) is not int or x < 0 for x in [*shorten, at_most])
                or any(type(x) not in (float, int) or not 0 <= x < 2**52/1e6 for x in [*second, boundary_m])):
            raise ValueError("Needs non-negative integer costs and counts, and finite, non-negative lengths.")
        # Outer approximation. The sum of lengths rounded up per segment could exclude the
        # original path even with its own bound. Here a solution on the limit also gets
        # through to the check without rounding.
        guard_vals = [max(0, math.floor(math.nextafter(1e6*x, -math.inf))) for x in second]
        ceiling_val = math.ceil(1e6*math.nextafter(float(boundary_m), math.inf))
        if not at_most:
            return None, dict(status="no_solution")
        # A path passes each chord at most once.
        multiplier = min(len(edges), at_most)+1
        if sum(shorten)*multiplier+len(edges) >= 2**52 or sum(guard_vals) >= 2**52 or ceiling_val >= 2**52:
            raise ValueError("The elevation search is too large for exact addition of the integer weights.")
        cost += np.asarray(shorten, dtype=float)*multiplier
        condition(((i, w) for i, w in enumerate(guard_vals) if w), 0, ceiling_val)
        condition(((i, 1) for i in range(len(edges))), 0, min(len(edges), at_most))
    info = dict(chord_count=len(edges), pair_candidate_count=next_i-len(edges), condition_count=len(lower))
    missing = [(a, b, places[a, b][i].tolist()) for (a, b), place in mandatory.items()
             for i, candidates in enumerate(place) if not candidates]
    if not next_i or missing:
        return None, dict(info, status="no_candidate_found", no_candidate=missing)
    target = np.zeros(next_i)
    target[:len(edges)] = cost
    finish_end = time.monotonic()+elapsed
    while True:
        a = coo_matrix((value, (row_line, column)), shape=(len(lower), next_i)).tocsc()
        info["condition_count"] = len(lower)
        remaining_left = finish_end-time.monotonic()
        if remaining_left <= 0.:
            return None, dict(info, status="did_not_finish")
        option_item = dict(time_limit=remaining_left, mip_rel_gap=0., threads=1)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "Unrecognized options detected: .*threads.*", RuntimeWarning)
            r = milp(target, integrality=1, bounds=Bounds(0., 1.),
                     constraints=LinearConstraint(a, lower, upper), options=option_item)
        if r.status in (1, 2):
            return None, dict(info, status="did_not_finish" if r.status == 1 else "no_solution")
        if r.status != 0 or r.x is None or not np.isfinite(r.x).all():
            raise ArithmeticError(f"The search for intersection pairs failed ({r.status}).")
        x = np.rint(r.x)
        n_items = int(x[:len(edges)].sum())
        total_sum = int(target@x)
        noise = max(1e-5, 8*math.ulp(float(total_sum)))
        if (np.max(abs(x-r.x)) > 1e-5 or np.any((x < 0) | (x > 1)) or np.any(a@x < lower)
                or np.any(a@x > upper) or noise >= .5 or not math.isfinite(r.fun)
                or abs(total_sum-r.fun) > noise or not math.isfinite(r.mip_dual_bound)
                or total_sum != math.ceil(r.mip_dual_bound-noise)):
            raise ArithmeticError("The chosen integer solution and the objective bound cannot be verified.")
        if boundary is None:
            break
        positive = [i for i in np.flatnonzero(x[:len(edges)]) if second[i] > 0]
        second_m = math.fsum(second[i] for i in positive)
        if second_m <= boundary_m:
            break
        # Any extension of the chosen positive lengths is too long as well.
        condition(((i, 1) for i in positive), 0, len(positive)-1)
        info["excluded_by_length_count"] = info.get("excluded_by_length_count", 0)+1
    paths = {n: [] for n in length}
    for i in np.flatnonzero(x[:len(edges)]):
        e = edges[i]
        paths[e.title].append(e.left_side)
    for n, u in paths.items():
        u.append(length[n])
        u.sort()
    if boundary is None:
        return paths, dict(info, status="finalized", lower_segment_count=n_items)
    if total_sum % multiplier != n_items:
        raise ArithmeticError("The total cost gives a different segment count.")
    return paths, dict(info, status="finalized", segment_count=n_items, minimal_cost=total_sum//multiplier,
                      second_length_m=second_m)


def movement_check(lines, original, tolerance, minimum, radius, error):
    """Independently built segment list from the whole lines returned by the solver."""
    from scipy.sparse.csgraph import maximum_bipartite_matching

    if error+radius+MARGIN_M > tolerance:
        raise ArithmeticError("The chord error and the position uncertainty together are too large.")
    r = 1000*(radius+MARGIN_M)
    segments, label = [], []
    for title, g in lines.items():
        p = np.rint(shapely.get_coordinates(g)*1000)
        v = np.diff(p, axis=0)
        h = np.linalg.norm(v, axis=1)
        if h.min() < 1000*minimum+2*r:
            raise ArithmeticError("The points could end up too close to each other.")
        u = v/h[:, None]
        step = np.linalg.norm(u[1:]+u[:-1], axis=1)*np.minimum(h[1:], h[:-1])/2
        if np.any(step <= 2*r):
            raise ArithmeticError("A common direction of the joining segments is not guaranteed.")
        for i in range(len(v)):
            segments.append(shapely.LineString(p[i:i+2]))
            label.append((title, i))
    mark = defaultdict(list)
    tree_index = shapely.STRtree(segments)
    for i, a in enumerate(segments):
        title, s = label[i]
        xmin, ymin, xmax, ymax = a.bounds
        for j in tree_index.query(shapely.box(xmin-2*r, ymin-2*r, xmax+2*r, ymax+2*r)):
            if j <= i:
                continue
            other, t = label[j]
            b = segments[j]
            if (title == other and s+1 == t) or a.distance(b) > 2*r:
                continue
            par = title, other
            if par not in original:
                raise ArithmeticError("A new intersection could appear.")
            u, v = (two_directions(shapely.get_coordinates(g))[0] for g in (a, b))
            corner = corner_points(a, b, u, v, a.intersection(b), r)
            if corner is None:
                raise ArithmeticError("The meeting of a segment pair could change.")
            mark[par].append(corner/1000)
    max_dist, n_items = 0., 0
    for par, g in original.items():
        points = shapely.get_coordinates(g)
        if len(mark[par]) != len(points):
            raise ArithmeticError("The number of meeting places differs after the shift.")
        row_line, column, separation = [], [], []
        for i, corner in enumerate(mark[par]):
            h = np.max(np.linalg.norm(points[:, None, :]-corner, axis=2), axis=1)
            for j in np.flatnonzero(h <= tolerance-MARGIN_M):
                row_line.append(i)
                column.append(j)
                separation.append(h[j])
        n = len(points)
        graf = coo_matrix((separation, (row_line, column)), shape=(n, n)).tocsr()
        pairs = maximum_bipartite_matching(graf, perm_type="column")
        if np.any(pairs < 0):
            raise ArithmeticError("Not every meeting has a certain partner within the given distance.")
        n_items += n
        max_dist = max(max_dist, *(float(graf[i, j]) for i, j in enumerate(pairs)))
    return dict(radius_m=radius, computation_margin_m=MARGIN_M, pair_count=n_items,
                with_movement_error_m=error+radius, with_movement_pair_upper_m=max_dist)
