"""Minimum distance between selected bundle rows after joining numbered stakes."""

import math

import numpy as np
import shapely

import common as k


def _metres(cfg, key):
    value = k.value(cfg, key)
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{key} must be a finite number.")
    return float(value)


def limits(cfg, rows):
    """Return (search radius, minimum by positional row indices), or None outside bundle mode."""
    if rows is None or rows.empty or not rows["mode"].eq(k.BUNDLE_MODE).any():
        return None
    spacing = _metres(cfg, "pattern.row_spacing_m")
    tolerance = _metres(cfg, "metrics.row_spacing_tol_m")
    if not 0 <= tolerance < spacing:
        raise ValueError("metrics.row_spacing_tol_m must be nonnegative and smaller than pattern.row_spacing_m.")
    full = spacing - tolerance
    foreign = k.value(cfg, "bundle.foreign_spacing_in_bundle_build")
    if not isinstance(foreign, bool):
        raise ValueError("bundle.foreign_spacing_in_bundle_build must be true or false.")
    infill = []
    for flag in rows.get("infill_row", [0] * len(rows)):
        if k.has_no_value(flag):
            flag = 0
        if flag not in (0, 1, "0", "1"):
            raise ValueError("infill_row must be 0, 1 or empty.")
        infill.append(int(flag) == 1)
    complete, _ = k.pair_filters(map(str, rows["block_id"]), infill, foreign)
    wedge = _metres(cfg, "bundle.wedge_min_spacing_m") if foreign or any(infill) else full
    if wedge <= 0:
        raise ValueError("bundle.wedge_min_spacing_m must be positive.")

    def limit(i, j):
        return full if complete(i, j) else wedge

    return max(full, wedge), limit


def _spans(line, other, cutoff):
    """First stake numbers of all shortfalls, including those at either end of a span."""
    if line is None:
        return []
    xy = shapely.get_coordinates(line)
    parts = shapely.linestrings(np.stack((xy[:-1], xy[1:]), axis=1))
    return (np.flatnonzero(shapely.distance(parts, other) < cutoff) + 1).tolist()


def check(rows, limits, chords, *, allowance=0.):
    """Check selected rows, reserving the allowance once per row with explicit k=0 chords."""
    radius, limit = limits
    radius += 2.*allowance
    ids = list(map(str, rows["id"]))
    if rows["id"].isna().any() or any(not s.strip() for s in ids) or len(set(ids)) != len(ids):
        raise ValueError("Selected rows need unique, nonempty ids.")
    planned = list(rows.geometry)
    actual = planned.copy()
    if chords.keys() - set(ids):
        raise ValueError("A staked row is missing from the selected rows.")
    for i, name in enumerate(ids):
        if not k.simple_open_line(planned[i]):
            raise ValueError(f"Row {name} must be a simple open line.")
        if name in chords:
            offset = rows["k"].iloc[i]
            if k.has_no_value(offset) or offset != 0:
                raise ValueError(f"Only k=0 rows can have stakes ({name}).")
            line = chords[name]
            if (not k.simple_open_line(line) or shapely.get_coordinate_dimension(line) != 2
                    or len(set(line.coords)) != len(line.coords)):
                raise ValueError(f"Row {name} needs a simple open 2D line of distinct, finite stakes.")
            actual[i] = line

    tree = shapely.STRtree(actual)
    conflicts = []
    for i, a in enumerate(ids):
        for j in tree.query(actual[i], predicate="dwithin", distance=radius):
            b = ids[j]
            if a >= b:
                continue
            minimum = limit(i, int(j))
            required = minimum + allowance * ((a in chords) + (b in chords))
            cutoff = required - 1e-6  # Same numerical allowance as step 07.
            distance = actual[i].distance(actual[j])
            if distance < cutoff:
                pair = dict(a=a, b=b, limit_m=required, planned_m=planned[i].distance(planned[j]),
                            chords_m=distance, a_spans=_spans(chords.get(a), actual[j], cutoff),
                            b_spans=_spans(chords.get(b), actual[i], cutoff))
                if allowance:
                    pair["minimum_m"] = minimum
                conflicts.append(pair)
    conflicts.sort(key=lambda pair: (pair["a"], pair["b"]))
    return dict(rows=len(rows), staked_rows=len(chords), conflicts=conflicts)


def note(report):
    """Describe the what-if check separately from the validity of the stake sheet."""
    if (not isinstance(report, dict) or "unavailable" in report or not isinstance(report.get("conflicts"), list)
            or type(report.get("staked_rows")) is not int):
        return "Cannot check the gaps between staked rows. Review the drawing and stake positions on site."
    n = len(report["conflicts"])
    if n:
        pairs = "1 row pair" if n == 1 else f"{n} row pairs"
        if any(p.get("on_drawing") for p in report["conflicts"]):
            return (f"{pairs} below the minimum gap. At least one pair is already too close on the drawing. "
                    "Recheck the rows at step 07 before staking.")
        return (f"Joining the stakes directly would leave {pairs} below the minimum gap. "
                "Check the affected spans against the planned curves.")
    if not report["staked_rows"]:
        return "No row has its own stakes. Follow the planned curves."
    return "No short gaps found at the planned stake positions. Check turns and any moved stakes on site."
