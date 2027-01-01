"""Inter-row plow passes between neighbouring tree rows of one bundle, in a metric CRS."""
import math
import numbers

import geopandas as gpd
import numpy as np
import shapely
from shapely.ops import substring

import check_curves
from common import pieces, runs, curvature_radii

STEPS = (2, 5, 10)
MIN_REMAINDER_M = 40.0


def metric_projection(crs):
    if crs is None or not crs.is_projected or any(
            t.unit_conversion_factor != 1 for t in crs.axis_info[:2]):
        raise ValueError("The water trial needs a projected CRS in metres.")


def skip_it(log, reason, length):
    if log is not None and length > 0:
        row_line = log.setdefault(reason, {"n_items": 0, "length_m": 0.0})
        row_line["n_items"] += 1
        row_line["length_m"] += length


def cut_rim(line, rim, half_machine, log):
    """A polygon buffer can simplify short edges. Re-trim only the faulty pieces."""
    for g in pieces(line):
        if rim is None or g.distance(rim) >= half_machine:
            yield g
            continue
        # The two end caps of each nearby edge also protect at sharp kinks.
        nearby = []
        for ring in shapely.get_parts(rim):
            if ring.distance(g) > half_machine:
                continue
            xy = shapely.get_coordinates(ring)
            edges = shapely.linestrings(np.stack((xy[:-1], xy[1:]), axis=1))
            nearby.extend(edges[shapely.dwithin(edges, g, half_machine)])
        ra = (half_machine + .002) / math.cos(math.pi / 128)
        forbidden = shapely.union_all(shapely.buffer(nearby, ra, quad_segs=32))
        inside = g.difference(forbidden)
        skip_it(log, "rim_remeasure", max(0., g.length-inside.length))
        for part_no in pieces(inside):
            if part_no.distance(rim) < half_machine - 1e-7:
                skip_it(log, "tight_side_offset", part_no.length)
            else:
                yield part_no


def tight_curves(g, radius, steps=STEPS, *, continuous=False):
    """Union of the arc length ranges covered by faulty measuring triples."""
    trims = []
    for step in steps:
        r = curvature_radii(g, step)
        ds = g.length / (len(r) + 1)
        for a, b in runs(r < radius):
            trims.append((a * ds, min((b + 2) * ds, g.length)))
        if continuous:
            trims.extend(check_curves.segments(g, radius, step))
    return check_curves.unite(trims, g.length)


def cut_curve(g, radius, min_length, steps, log, *, continuous=False):
    """Cut out the whole measuring triples of a tight curve, counting overlaps once."""
    together = tight_curves(g, radius, steps, continuous=continuous)
    if not together:
        yield g
        return
    starts = 0.0
    for a, b in [*together, (g.length, g.length)]:
        skip_it(log, "tight_curve", b - a)
        if a > starts:
            part_no = substring(g, starts, a)
            if part_no.length < max(min_length, MIN_REMAINDER_M):
                skip_it(log, "short_remainder", part_no.length)
            elif tight_curves(part_no, radius, steps, continuous=continuous):
                # The piece has its own sampling start and step.
                skip_it(log, "remeasure_tight_curve", part_no.length)
            else:
                yield part_no
        starts = b


def identification(rows):
    if (not {"id", "block_id", "k"} <= set(rows.columns)
            or rows[["id", "block_id", "k"]].isna().any().any()
            or not rows.id.is_unique or not rows.k.map(
                lambda x: isinstance(x, numbers.Real) and not isinstance(x, bool)
                and math.isfinite(x) and int(x) == x).all()):
        raise ValueError("Needs a unique row ID, a block ID and an integer k number.")


def cut_end_stub(g, radius, max_length, log):
    """Trim a short, inward-turning end created by offsetting, back to an existing vertex."""
    p = shapely.get_coordinates(g)

    def end(q):
        d = np.diff(q, axis=0)
        separation = np.cumsum(np.linalg.norm(d, axis=1))
        n_items = 0
        for i in np.flatnonzero(separation[:-1] <= max_length):
            a, b = d[i], d[i+1]
            angle = math.atan2(abs(a[0]*b[1]-a[1]*b[0]), a@b)
            # Length needed between the vertex and the tangent point of the arc.
            if radius*math.tan(angle/2) > separation[i]:
                n_items = int(i+1)
        return n_items, float(separation[n_items-1]) if n_items else 0.

    left_side, h1 = end(p)
    right_side, h2 = end(p[::-1])
    if not (left_side or right_side):
        return g
    if left_side+right_side >= len(p)-1:
        skip_it(log, "end_stub", g.length)
        return shapely.LineString()
    skip_it(log, "end_stub", h1)
    skip_it(log, "end_stub", h2)
    return shapely.LineString(p[left_side:len(p)-right_side])


def design_it(rows, workable, forbidden, pass_spacing, cfg, steps=(10.0,), *, skip=None, curve_cut=False,
           original_buffer=False, continuous=False, smoothing=False, end_stub=0., row_setback=0.):
    """Start from the tree row with the smaller k; the opposite row limits the shared length.

    The `skip` dict measures the losses of the pass candidates examined in the shared strip.
    By default one tight curve rules out the whole pass. Cutting is a separate experiment.
    """
    metric_projection(rows.crs)
    identification(rows)
    if curve_cut or continuous:
        steps = tuple(dict.fromkeys((*STEPS, *steps)))
    if smoothing and not continuous:
        raise ValueError("Local pass smoothing requires the continuous curve test.")
    if (isinstance(end_stub, bool) or not math.isfinite(end_stub) or end_stub < 0
            or end_stub and (not continuous or original_buffer)):
        raise ValueError("The end stub length must be non-negative and finite, and only applies to new, "
                         "continuously measured passes.")
    spacing = cfg["pattern"]["row_spacing_m"]["value"]
    min_length = cfg["pattern"]["min_row_length_m"]["value"]
    half_machine = cfg["equipment"]["max_width_m"]["value"] / 2
    radius = cfg["equipment"]["min_turning_radius_m"]["value"]
    tolerance = cfg["metrics"]["row_spacing_tol_m"]["value"]
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("The row spacing tolerance must not be negative or infinite.")
    # A zero-width ring would also drop exactly parallel straight lines.
    ring_geom = max(1e-7, tolerance)
    if not math.isfinite(pass_spacing) or not half_machine + tolerance <= pass_spacing < spacing:
        raise ValueError("The trial pass spacing must be at least half the machine width plus the tolerance, "
                         "and less than the row spacing.")
    if isinstance(row_setback, bool) or not math.isfinite(row_setback) or row_setback < 0:
        raise ValueError("The row setback must be finite and non-negative.")
    # Keep the spacing. Reserve the setback at both rows, not around unrelated obstacles.
    clearance = half_machine + row_setback
    spare = spacing - 2 * clearance + (1e-9 if row_setback else 0.)
    if spare < 0:
        raise ValueError("No pass fits the machine and both row setbacks.")
    n = 1 + math.floor(spare / pass_spacing)
    breadth = (spacing - (n - 1) * pass_spacing) / 2
    rows = rows.sort_values(["block_id", "k", "id"])
    # The middle of an arc chord must also stay at least half the machine width away.
    # Only the earlier control run keeps the old inscribed polygon.
    free_area = workable.difference(forbidden)
    rim = None if original_buffer else free_area.boundary
    if original_buffer:
        cell_area = free_area.buffer(-half_machine)
    else:
        cell_area = free_area.buffer(-(half_machine + 1e-6) / math.cos(math.pi / (4*32)), quad_segs=32)
    output, occupied = [], []
    for a in rows.itertuples():
        other = rows[(rows.block_id == a.block_id) & (rows.k == a.k + 1)]
        for b in other.itertuples():
            if a.geometry.distance(b.geometry) > spacing + tolerance:
                continue
            for i in range(n):
                d = breadth + i * pass_spacing
                # Check both sides of the trimmed, possibly reversed partial lines.
                excess = spacing - d
                strip_zone = b.geometry.buffer(excess + ring_geom, cap_style="flat").difference(
                    b.geometry.buffer(excess - ring_geom))
                for mark in (1, -1):
                    line = a.geometry.offset_curve(mark * d, quad_segs=16).intersection(strip_zone)
                    if skip is not None:
                        for out_of in pieces(line.difference(cell_area)):
                            skip_it(skip, "outside_workable_strip", out_of.length)
                    for g in cut_rim(line.intersection(cell_area), rim, half_machine, skip):
                        if g.length < min_length:
                            skip_it(skip, "short", g.length)
                            continue
                        if not g.is_simple or g.is_closed:
                            skip_it(skip, "self_intersecting_or_closed", g.length)
                            continue
                        if end_stub:
                            g = cut_end_stub(g, radius, end_stub, skip)
                            if g.is_empty or g.length < min_length:
                                skip_it(skip, "short_remainder", g.length)
                                continue
                        if smoothing:
                            import fix_locally
                            new = fix_locally.smooth(g, radius, continuous=True)
                            if (new is not g and new.length >= min_length and cell_area.covers(new)
                                    and new.distance(rim) >= half_machine and strip_zone.covers(new)
                                    and new.hausdorff_distance(g) <= tolerance
                                    and new.distance(a.geometry) >= d-tolerance
                                    and not shapely.dwithin(rows.geometry.array, new, clearance-1e-6).any()
                                    and not (occupied and shapely.dwithin(
                                        occupied, new, pass_spacing-tolerance-1e-6).any())):
                                g = new
                        if curve_cut:
                            parts_list = cut_curve(g, radius, min_length, steps, skip, continuous=continuous)
                        elif tight_curves(g, radius, steps, continuous=continuous):
                            skip_it(skip, "tight_curve", g.length)
                            continue
                        else:
                            parts_list = [g]
                        for part_no in parts_list:
                            if part_no.distance(a.geometry) < d - tolerance:
                                skip_it(skip, "offset_shift_too_small", part_no.length)
                            elif shapely.dwithin(rows.geometry.array, part_no, clearance - 1e-6).any():
                                skip_it(skip, "tree_row_too_close", part_no.length)
                            elif occupied and shapely.dwithin(occupied, part_no, pass_spacing - tolerance - 1e-6).any():
                                skip_it(skip, "other_pass_too_close", part_no.length)
                            else:
                                occupied.append(part_no)
                                output.append(dict(id=f"m{len(output)+1:04d}", row_a=a.id, row_b=b.id,
                                               offset_m=mark * d, pass_spacing_m=pass_spacing,
                                               length_m=part_no.length, geometry=part_no))
    if not output:
        raise ValueError("No usable inter-row pass is left with this pass spacing.")
    df = gpd.GeoDataFrame(output, crs=rows.crs)
    if not original_buffer and (df.distance(free_area.boundary) < half_machine - 1e-7).any():
        raise ValueError("Half the machine width does not fit on a pass at the edge of the area.")
    return df
