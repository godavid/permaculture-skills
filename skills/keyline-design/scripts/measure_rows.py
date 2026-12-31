"""Step 07: measure the selected rows and check them against the rules.

What it does: measures every selected row again on the working DEM and the row geometry: gradient
(p50, p90, max), direction of the water (correct, neutral, bad ratio), valley and ridge crossings,
collection points, curve radius, self-intersection, forbidden area, row spacing. It does not use
the fields of the generating steps (length_m, d_m, the measured values of the blocks): from a row
it takes only the id, the block and the number k, and computes every number from the DEM and the
geometry. It writes pass or fail with the reasons for each row (the keys of `common.REASONS`, plus
`row_spacing`), and sums up by block and for the whole plan.

Input: `K/pattern.gpkg` (`rows` where `selected` = 1; `headlands`), `K/blocks.gpkg` (`blocks`),
`K/guidelines.gpkg` (`start_lines`: marks the ridge series; required), `K/landform.gpkg`
(`valley_lines`, `ridge_lines`, `excluded_areas`), the working DEM and valley distance rasters;
keys: `metrics.*`, `equipment.min_turning_radius_m`, `pattern.row_spacing_m`, `block.target`;
decision: `deviations_accepted`.

Output: `K/metrics.gpkg` (`row_metrics_items`, `row_segments`, `collect_points`, `block_summary`),
`K/report/07-measure.json` (under `plan`: `threshold_sensitivity`, the share of passed row length
at the `metrics.sensitivity_thresholds_pct` limits, and `covering`, the row strips and headland as
a share of the workable area), status update. Exit code: 0 = every row passed or is accepted;
1 = bad input; 2 = there is a failing row that is not accepted; 3 = a project decision
(`equipment.min_turning_radius_m` or `pattern.row_spacing_m`) is missing, so one condition cannot
be measured (the measurement is still done).

Usage (from the project root):
    bash <skill>/scripts/run.sh measure_rows --config <project file> [--quiet]

Rules and assumptions:
- `row_metrics` does not measure the `row_spacing` reason (it needs the neighbouring rows): the key
  is in `common.REASONS` and this script adds it to `reasons`. A spacing fault fails the row
  (`passed` = no reason other than `short row`).
- The forbidden area (headlands ∪ excluded) counts shrunk by 0.01 m, as in step 06: the k = 0 row
  of the neighbouring block runs on the headland boundary, and that is not an intersection.
- The spacing at a point is the distance to the nearest point of the neighbouring row (k − 1 and
  k + 1, separately), but only where that point is a true perpendicular foot: not an end point or
  a sharp tip of the neighbour. Where the neighbour has ended (block edge, different row length),
  or at the tips of rows offset downslope in a valley (two tips are d / sin(half angle) apart),
  there is no spacing; without this those places would give false spacing faults.
- The geometry of `row_segments` is the middle piece of the window (between the midpoints to the
  neighbouring window centres), so that segments do not overlap on the map; gradient and direction
  refer to the whole window.
- Bundle mode (rows from `draw_bundles`, `mode` = `bundle`): the rule of the `row_spacing` reason
  differs (`common.bundle_row_spacing_row`, `bundle_row_spacing_fails`): a spacing tighter than row
  spacing − tolerance is a fault everywhere (at the measuring points, and any point of the row
  closer than that to another row); within a bundle the facing spacing to the neighbouring
  (k ± 1) row is row spacing ± tolerance (a fault if off over more than
  `metrics.row_spacing_error_max_ratio` of the length); a wider gap between bundles is a wedge, not
  a fault. Block plans are not measured this way.
- Infill rows (wedge filling; rows of the `rows` layer with `infill_row` = 1): between an infill row
  and a row of another bundle (or two rows of different bundles, one of them an infill row) the
  minimum spacing is `bundle.wedge_min_spacing_m`; these pairs do not count at the spacing
  measuring points (`common.infill_row_filters`, `row_spacing_points_filtered`), and their smallest
  distance at any point of the row is measured separately. The rule within a bundle applies to
  infill rows too.
- Tree row and rip (`bundle.separate_tree_row_and_rip` = true, in bundle mode): `rows` are the
  tree rows, `pattern.gpkg|rips` the rip pieces (`row_id`). The water rules (p90 and maximum
  gradient, correct ratio, valley and ridge crossing) are measured on the rip pieces, the
  geometric rules (curve radius, self-intersection, forbidden area, spacing) on the tree row. The
  gradient of the tree row is for information. A (tree) row passes if its geometric reasons and
  the water reasons of all its rip pieces are empty; the water reasons go into the `reasons` field
  of the row. New layer: `rip_metrics_items`. The threshold sensitivity then uses the rip pieces.
  A rip that does not run on its tree row: exit code 1.
- Water rule only flags (`bundle.water_rule_flag_only` = true, only with
  `bundle.separate_tree_row_and_rip`, otherwise exit code 1): the water reasons of the rip pieces
  are not reasons, and neither the row nor the rip fails on them (the `reasons` field of
  `rip_metrics_items` is empty, `passed` = 1). The water rules are measured as flags
  (`common.water_flag_segments`): new layer `water_flags` (`toward_valley`, `above_p90`,
  `above_max` stretches of the rip), `plan.tree_row_rip.water_flag` in the report (length and
  stretch count by reason, and how many rip pieces would fail on the water reasons if the rule
  cut), and `rows[].rips[].flags`.
- Foreign spacing in the bundle build (`bundle.foreign_spacing_in_bundle_build` = true): between
  every pair of different bundles the minimum spacing is `bundle.wedge_min_spacing_m` (at any point
  of the row), whatever the infill mark (`common.pair_filters`); within a bundle the rule above.
- `block_summary.correct_ratio` is a length-pooled ratio (correct / (correct + bad) window length
  over all rows of the block); `remainder_ratio` is block − headland − excluded − the row spacing/2
  buffers of the rows, relative to the block area (without the width filter of step 06).
"""
import math

import numpy as np
import pandas as pd
import shapely
from shapely.geometry import Point
from shapely.ops import substring

import common as k

STEP = "07-measure"
CONFIG_KEYS = ["metrics.*", "equipment.min_turning_radius_m", "pattern.row_spacing_m", "block.target",
                  "bundle.wedge_min_spacing_m", "bundle.separate_tree_row_and_rip",
                  "bundle.foreign_spacing_in_bundle_build", "bundle.water_rule_flag_only"]
# The reasons of the water rules: with a separate tree row and rip they are measured on the rip pieces.
WATER_REASONS = ("p90", "max", "correct_ratio", "valley_crossing", "ridge_crossing")
RIP_ON_TREE_ROW_TOL_M = 0.05   # every vertex of a rip is within this of its tree row
DECISION_KEYS = ["deviations_accepted"]
ROW_SPACING_STEP_M = k.ROW_SPACING_STEP_M   # the points of a row every 2 m
REASONS = k.REASONS                 # includes `row_spacing` (not measured by row_metrics, added here)
EPS_BOUNDARY_M = 0.01            # shrink of the forbidden area: touching the boundary is not crossing
BUNDLE_OPTIONS_AVAILABLE = [
    "accept the row: decisions.deviations_accepted, with the row id and a reason",
    "change the configuration (bundle.*, the limits) by a project decision, then run steps 05–06 "
    "(draw_bundles) again",
    "drop the row: its place is a wedge (dense strip or grass, as the steps 05–06 report says)",
]
OPTIONS_AVAILABLE = [
    "accept the row: decisions.deviations_accepted, with the row id and a reason",
    "split the block: go back to step 05, with a hand-made block layer",
    "another method in the block: go back to step 06",
    "drop the row; its place is a remainder patch (step 06)",
]


# --- Input ---------------------------------------------------------------------------------

read_layer = k.read_layer
read_raster = k.read_raster
is_blank = k.has_no_value
geoms_list = k.geoms_list


def accepted_rows(d):
    """The value of `decisions.deviations_accepted` → {row_id: reason}. The only form
    (references/steps.md): a list of tables, one per row, with id and reason:
    [{ row_id = "A-i-1", reason = "…" }, …]. Any other form, an empty reason or a repeated row: exit
    code 1."""
    if d is None:
        return {}
    output = {}
    if isinstance(d, (list, tuple)):
        for e in d:
            if not (isinstance(e, dict) and isinstance(e.get("row_id"), str)
                    and isinstance(e.get("reason"), str) and e["reason"].strip()
                    and e["row_id"] not in output):
                break
            output[e["row_id"]] = e["reason"]
        else:
            return output
    k.exit_with(k.CODE_BAD_INPUT,
            "Error: decisions.deviations_accepted must be a list of tables, one per row, with id and "
            "reason: [{ row_id = \"A-i-1\", reason = \"…\" }]; "
            f"got: {d!r}.")


# --- Measurement ---------------------------------------------------------------------------

def perpendicular_opposite(v, points):
    """Distance of the points from line v, and whether the nearest point is a true perpendicular
    foot (`common.facing_foot`). Returns arrays (d, facing)."""
    d, facing, _ = k.facing_foot(v, points)
    return d, facing


def row_spacing_metrics(row_line, neighbors, step=ROW_SPACING_STEP_M):
    """Smallest and largest spacing (m) at every `step` of the row to the given neighbours (a
    list of piece lists). Only for comparison; step 07 measures with `common.row_spacing_points`,
    which does not depend on blocks. Returns (min, max); NaN if there is no facing point."""
    L = row_line.length
    n = max(int(L // step), 1)
    points = shapely.line_interpolate_point(row_line, np.linspace(0.0, L, n + 1))
    dists = []
    for pieces in neighbors:
        best_one = np.full(n + 1, np.inf)
        for v in pieces:
            d, facing = perpendicular_opposite(v, points)
            best_one = np.where(facing & (d < best_one), d, best_one)
        dists.append(best_one[np.isfinite(best_one)])
    dists = np.concatenate(dists) if dists else np.array([])
    if dists.size == 0:
        return float("nan"), float("nan")
    return float(dists.min()), float(dists.max())


def segment_bounds(s, L, win):
    """Limits of the map segments belonging to the window centres: the midpoints between neighbouring
    centres; with a single window, the window itself. Both ends are clipped to [0; L]."""
    s = np.asarray(s, dtype=np.float64)
    if s.size == 1:
        a, b = np.array([s[0] - win / 2]), np.array([s[0] + win / 2])
    else:
        half = 0.5 * (s[:-1] + s[1:])
        a = np.concatenate([[s[0] - (half[0] - s[0])], half])
        b = np.concatenate([half, [s[-1] + (s[-1] - half[-1])]])
    return np.clip(a, 0.0, L), np.clip(b, 0.0, L)


def reason_counts(reason, m, c):
    """The measured number and limit of a reason for the report (you decide from this)."""
    if reason == "p90":
        return {"measured_pct": m["p90_pct"], "threshold_pct": c["p90_max"]}
    if reason == "max":
        return {"measured_pct": m["max_pct"], "threshold_pct": c["max_max"]}
    if reason == "correct_ratio":
        return {"measured": m["correct_ratio"], "threshold": c["correct_min"]}
    if reason in ("valley_crossing", "ridge_crossing"):
        type_name = "valley" if reason == "valley_crossing" else "ridge"
        return {"bad_count": m[f"{reason}_bad_count"], "n_items": m[f"{reason}_count"],
                "threshold_pct": -c["deadband"],
                "crossings": [x for x in m["crossings"] if x["type_name"] == type_name]}
    if reason == "curve_radius":
        return {"min_R_m": m["min_R_m"], "tight_curve_count": m["tight_curve_count"], "threshold_m": c["R_min"]}
    if reason == "self_intersection":
        return {"simple": m["simple"]}
    if reason == "banned":
        return {"banned_length_m": m["banned_length_m"], "threshold_m": 0.01}
    if reason == "short row":
        return {"length_m": m["length_m"], "window_m": c["win"]}
    if reason == "row_spacing":
        return {"row_spacing_min_m": m["row_spacing_min_m"], "row_spacing_max_m": m["row_spacing_max_m"],
                "row_spacing_p10_m": m["row_spacing"]["p10_m"], "row_spacing_p50_m": m["row_spacing"]["p50_m"],
                "row_spacing_p90_m": m["row_spacing"]["p90_m"],
                "outside_tol_ratio": m["row_spacing"]["bad_ratio"],
                "tight_ratio": m["row_spacing"]["tight_ratio"], "wide_ratio": m["row_spacing"]["wide_ratio"],
                "expected_m": c["row_spacing"], "tolerance_m": c["row_spacing_tol"],
                "max_ratio": c["row_spacing_error_max"],
                "minimal_dist_m": m["row_spacing"].get("minimal_dist_m")}
    return {}


def reason_text(reason, m, c):
    """Short human form of a reason, with numbers."""
    if reason == "p90":
        return f"p90 {k.percent(m['p90_pct'])} > {k.percent(c['p90_max'])}"
    if reason == "max":
        return f"max {k.percent(m['max_pct'])} > {k.percent(c['max_max'])}"
    if reason == "correct_ratio":
        return f"correct ratio {k.number(m['correct_ratio'])} < {k.number(c['correct_min'])}"
    if reason == "valley_crossing":
        return f"bad valley crossings {m['valley_crossing_bad_count']}/{m['valley_crossing_count']}"
    if reason == "ridge_crossing":
        return f"bad ridge crossings {m['ridge_crossing_bad_count']}/{m['ridge_crossing_count']}"
    if reason == "curve_radius":
        return f"min. curve radius {k.number(m['min_R_m'], 1)} m < {k.number(c['R_min'], 1)} m"
    if reason == "self_intersection":
        return "self-intersecting row"
    if reason == "banned":
        return f"{k.number(m['banned_length_m'], 1)} m in the forbidden area"
    if reason == "no_data":
        return "no elevation data"
    if reason == "short row":
        return f"short row ({k.number(m['length_m'], 1)} m < {k.number(c['win'], 0)} m window)"
    if reason == "row_spacing":
        return (f"row spacing {k.number(m['row_spacing_min_m'])}–{k.number(m['row_spacing_max_m'])} m (p50 "
                f"{k.number(m['row_spacing']['p50_m'], 1)} m), outside the tolerance on "
                f"{k.number(100 * m['row_spacing']['bad_ratio'], 0)}% of the length (tight "
                f"{k.number(100 * m['row_spacing']['tight_ratio'], 0)}%, wide "
                f"{k.number(100 * m['row_spacing']['wide_ratio'], 0)}%); expected {k.number(c['row_spacing'])} ± "
                f"{k.number(c['row_spacing_tol'])} m, off on at most "
                f"{k.number(100 * c['row_spacing_error_max'], 0)}% of the length")
    return reason


def fitting_p90_k(code_k, p90):
    """Linear fit p90 ~ |k| (M-15): (slope in percentage points per row, R²); NaN if there are fewer
    than three different k."""
    x = np.abs(np.asarray(code_k, dtype=np.float64))
    y = np.asarray(p90, dtype=np.float64)
    good = np.isfinite(x) & np.isfinite(y)
    x, y = x[good], y[good]
    if np.unique(x).size < 3:
        return float("nan"), float("nan")
    a, b = np.polyfit(x, y, 1)
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - float(np.sum((y - (a * x + b)) ** 2)) / ss_tot if ss_tot > 0 else float("nan")
    return float(a), r2


def ratio(numerator_val, denominator_val):
    return numerator_val / denominator_val if denominator_val > 0 else float("nan")


def plan_unique_length(results, same):
    """Row length without counting the nearly identical pairs twice: the shared length is taken off
    the second row of each pair (at most the row's own length)."""
    L = {s["id"]: m["length_m"] for s, _, m, _ in results}
    deduct = {}
    for x in same:
        deduct[x["row_b"]] = min(L[x["row_b"]], deduct.get(x["row_b"], 0.0) + x["shared_length_m"])
    return float(sum(L.values()) - sum(deduct.values()))


# --- Main program --------------------------------------------------------------------------

def water_flag_sum(results):
    """The flags of the water rules (`bundle.water_rule_flag_only`) over all rips of the plan: flagged
    length and stretch count by reason (`common.water_flag_segments`), and the water reasons the rip
    pieces would fail on if the rule cut (count, length)."""
    length = {o: 0.0 for o in k.WATER_FLAG_REASONS}
    n_items = {o: 0 for o in k.WATER_FLAG_REASONS}
    reasons, would_fail = {}, 0
    for _, _, m, _ in results:
        for (_, _, ms, _), (so, segs) in zip(m.get("rips", []), m.get("rip_flag", []), strict=True):
            for a, b, o in segs:
                length[o] += b - a
                n_items[o] += 1
            would_fail += bool(so)
            for o in so:
                x = reasons.setdefault(o, {"n_items": 0, "length_m": 0.0})
                x["n_items"] += 1
                x["length_m"] += ms["length_m"]
    return {"length_m": length, "segment_count": n_items, "would_fail_rip_count": would_fail, "reasons": reasons,
            "remark": "bundle.water_rule_flag_only = true: the water rules do not fail a row, they "
                          "only flag (water_flags layer). toward_valley: the metrics.axis_distance_m "
                          "stretch on the bad side of a wrong valley crossing (the subsoiled strip "
                          "slopes towards the valley); above_p90, above_max: measuring windows "
                          "steeper than the limit (above_max is part of above_p90); reasons: the "
                          "water reasons a rip piece would fail on if the rule cut."}


def main(argv=None):
    ap = k.base_cli("Step 07: measure the selected rows and check them against the rules.")
    arg = ap.parse_args(argv)
    return run_it(k.load_config(arg.config), arg.quiet)


def run_it(cfg, quiet=False):
    path_of = k.file_paths(cfg)

    def output(text_value=""):
        if not quiet:
            print(text_value)

    missing = k.missing_values(cfg, ["metrics.*", "block.target"])
    if missing:
        k.exit_with(k.CODE_BAD_INPUT, "Error: missing configuration value: " + ", ".join(missing))
    open = k.missing_values(cfg, ["equipment.min_turning_radius_m", "pattern.row_spacing_m"])
    c = {"p90_max": float(k.value(cfg, "metrics.p90_max_pct")),
         "max_max": float(k.value(cfg, "metrics.max_max_pct")),
         "correct_min": float(k.value(cfg, "metrics.correct_ratio_min")),
         "deadband": float(k.value(cfg, "metrics.deadband_percent")),
         "win": float(k.value(cfg, "metrics.window_m")),
         "R_min": float(k.value(cfg, "equipment.min_turning_radius_m")),
         "row_spacing": float(k.value(cfg, "pattern.row_spacing_m")),
         "row_spacing_tol": float(k.value(cfg, "metrics.row_spacing_tol_m")),
         "row_spacing_error_max": float(k.value(cfg, "metrics.row_spacing_error_max_ratio"))}
    target_base = str(k.value(cfg, "block.target"))
    accepted = accepted_rows(k.decision(cfg, "deviations_accepted"))

    # 1. Read the inputs, check the projection.
    f = read_raster(cfg, path_of.work_dem)
    valley_dist = read_raster(cfg, path_of.valley_distance_raster)
    rows_df = read_layer(cfg, path_of.pattern, "rows")
    turn_area_df = read_layer(cfg, path_of.pattern, "headlands")
    block_df = read_layer(cfg, path_of.blocks, "blocks")
    guidelines_df = read_layer(cfg, path_of.guidelines, "start_lines")
    valley_df = read_layer(cfg, path_of.landform, "valley_lines")
    ridge_df = read_layer(cfg, path_of.landform, "ridge_lines")
    excluded_df = read_layer(cfg, path_of.landform, "excluded_areas")
    input_files = [path_of.work_dem, path_of.valley_distance_raster, f"{path_of.pattern}|rows", f"{path_of.pattern}|headlands",
                 f"{path_of.blocks}|blocks", f"{path_of.guidelines}|start_lines",
                 f"{path_of.landform}|valley_lines", f"{path_of.landform}|ridge_lines",
                 f"{path_of.landform}|excluded_areas"]

    blocks = {}
    for r in block_df.itertuples():
        if r.geometry is None or r.geometry.is_empty:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: block {r.id} has no geometry.")
        target = r.target if isinstance(r.target, str) and r.target not in ("", "-") else target_base
        if target not in ("ridge", "valley"):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: unknown target of block {r.id}: {target!r}.")
        blocks[str(r.id)] = {"geom": r.geometry, "target": target,
                              "mode": r.mode if isinstance(r.mode, str) else "-",
                              "guideline_id": r.guideline_id if isinstance(r.guideline_id, str)
                              else None,
                              "anchor": None if is_blank(hx := getattr(r, "anchor_x", None))
                              or is_blank(hy := getattr(r, "anchor_y", None))
                              else (float(hx), float(hy))}
    guideline_type = {str(r.id): r.type_name for r in guidelines_df.itertuples()}

    rows = []
    for r in rows_df.itertuples():
        if is_blank(r.selected) or int(r.selected) != 1:
            continue
        g = r.geometry
        if g is None or g.is_empty or g.geom_type != "LineString":
            k.exit_with(k.CODE_BAD_INPUT, f"Error: the geometry of row {r.id} is not a LineString.")
        if str(r.block_id) not in blocks:
            k.exit_with(k.CODE_BAD_INPUT,
                    f"Error: the block of row {r.id} ({r.block_id}) is not in the blocks layer.")
        rows.append({"id": str(r.id), "block_id": str(r.block_id),
                      "k": None if is_blank(r.k) else int(r.k), "geom": g,
                      "infill_row": not is_blank(getattr(r, "infill_row", None)) and int(r.infill_row) == 1,
                      "mode": r.mode if isinstance(getattr(r, "mode", None), str) else "-",
                      "d_m": None if is_blank(getattr(r, "d_m", None)) else float(r.d_m)})
    if not rows:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: no selected row ({path_of.pattern}|rows, "
                                     "selected = 1). Make the step 06 decision first.")
    ids_list = [s["id"] for s in rows]
    if len(set(ids_list)) != len(ids_list):
        k.exit_with(k.CODE_BAD_INPUT, "Error: duplicate row id among the selected rows.")
    rows.sort(key=lambda s: (k.natural_key(s["id"]), s["geom"].wkb))

    turn_area = geoms_list(turn_area_df)
    excluded = geoms_list(excluded_df)
    # shrunk by 0.01 m (as in step 06): a k = 0 row lying on the headland boundary of the
    # neighbouring block only touches the strip, it does not cross it
    banned = shapely.union_all(turn_area + excluded).buffer(-EPS_BOUNDARY_M) if turn_area or excluded else None
    environment = {"valley_dist": valley_dist, "valley_lines": geoms_list(valley_df),
                 "ridge_lines": geoms_list(ridge_df), "banned": banned}
    # Spacing independent of blocks: from every measuring point of every row to the nearest of any
    # other selected row, on both sides (common.row_spacing_points).
    if math.isfinite(c["row_spacing"]):
        row_spacing_distance = k.row_spacing_points([s["geom"] for s in rows], c["row_spacing"],
                                     obstacle=banned)
    else:
        row_spacing_distance = [np.full((1, 2), np.nan) for _ in rows]
    same = k.nearly_same_rows([s["geom"] for s in rows], [s["id"] for s in rows])
    # Bundle mode: the facing spacing to the neighbour (k ± 1) within a bundle and the smallest
    # distance to any other row (common.bundle_row_spacing_row).
    bundle_mode = any(s["mode"] == k.BUNDLE_MODE for s in rows)
    # Infill rows (wedge filling): between an infill row and a row of another bundle the minimum
    # spacing is bundle.wedge_min_spacing_m; these pairs do not count at the spacing measuring
    # points, their smallest distance is measured separately (common.infill_row_filters).
    # Foreign spacing in the bundle build: every foreign pair uses bundle.wedge_min_spacing_m.
    l3 = bundle_mode and bool(k.value(cfg, "bundle.foreign_spacing_in_bundle_build"))
    has_infill_row = bundle_mode and (any(s["infill_row"] for s in rows) or l3)
    wedge_min = float("nan")
    if has_infill_row and math.isfinite(c["row_spacing"]):
        wedge_min = float(k.value(cfg, "bundle.wedge_min_spacing_m"))
        if not math.isfinite(wedge_min):
            k.exit_with(k.CODE_BAD_INPUT,
                    "Error: there is an infill row among the rows (infill_row = 1), or "
                    "bundle.foreign_spacing_in_bundle_build = true, but bundle.wedge_min_spacing_m is "
                    "not set (nan).")
        complete, gentle = k.pair_filters([s["block_id"] for s in rows],
                                     [s["infill_row"] for s in rows], l3)
        row_spacing_distance = k.row_spacing_points_filtered([s["geom"] for s in rows], c["row_spacing"], complete,
                                           obstacle=banned)
        min_gentle = k.minimal_dists_filtered([s["geom"] for s in rows], wedge_min + 1.0, gentle)
    if bundle_mode and math.isfinite(c["row_spacing"]):
        minimal = k.minimal_dists_filtered([s["geom"] for s in rows],
                                            c["row_spacing"] - c["row_spacing_tol"] + 1.0,
                                            complete if has_infill_row else None)
        for i, (s, min_spacing_val) in enumerate(zip(rows, minimal)):
            s["minimal_dist_m"] = float(min_spacing_val)
            s["minimal_gentle_m"] = float(min_gentle[i]) if has_infill_row else float("nan")
            if s["mode"] == k.BUNDLE_MODE and s["k"] is not None:
                the_rest = [(x["k"], x["geom"]) for x in rows if x["mode"] == k.BUNDLE_MODE
                         and x["block_id"] == s["block_id"] and x["k"] is not None]
                s["spacings"] = k.bundle_spacings(s["geom"], s["k"], the_rest, ROW_SPACING_STEP_M,
                                           k.BUNDLE_SEARCH_MULTIPLIER * c["row_spacing"])

    # Tree row and rip: the rip pieces from the `rips` layer, per row (tree row).
    fs_mode = bundle_mode and bool(k.value(cfg, "bundle.separate_tree_row_and_rip"))
    # The water rule only flags: the water reasons of the rip are flags, not reasons (`water_flags`
    # layer, `plan.tree_row_rip.water_flag`).
    flag_only_mode = bundle_mode and bool(k.value(cfg, "bundle.water_rule_flag_only"))
    if flag_only_mode and not fs_mode:
        k.exit_with(k.CODE_BAD_INPUT, "Error: bundle.water_rule_flag_only = true works only with a "
                                     "separate tree row and rip (bundle.separate_tree_row_and_rip = true).")
    rips = {}
    if fs_mode:
        if "rips" not in k.gpkg_layers(path_of.pattern):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: bundle.separate_tree_row_and_rip = true, but there is "
                                         f"no `rips` layer in {path_of.pattern}; run steps 05–06 "
                                         "(draw_bundles) with this configuration.")
        rip_df = read_layer(cfg, path_of.pattern, "rips")
        input_files.append(f"{path_of.pattern}|rips")
        tree_rows = {s["id"]: s["geom"] for s in rows}
        for r in rip_df.itertuples():
            g, sid = r.geometry, str(r.row_id)
            if g is None or g.is_empty or g.geom_type != "LineString":
                k.exit_with(k.CODE_BAD_INPUT, f"Error: the geometry of rip {r.id} is not a LineString.")
            if sid not in tree_rows:
                k.exit_with(k.CODE_BAD_INPUT, f"Error: the row of rip {r.id} ({sid}) is not among "
                                             "the selected rows.")
            d = shapely.distance(tree_rows[sid], shapely.points(shapely.get_coordinates(g)))
            if float(np.max(d)) > RIP_ON_TREE_ROW_TOL_M:
                k.exit_with(k.CODE_BAD_INPUT,
                        f"Error: rip {r.id} does not run on its tree row ({sid}): the largest "
                        f"deviation is {k.number(float(np.max(d)), 3)} m (the rip is part of the tree row).")
            rips.setdefault(sid, []).append((str(r.id), g))
        for sid in rips:
            rips[sid].sort(key=lambda x: (tree_rows[sid].project(Point(x[1].coords[0])), x[0]))

    # 2. Measure row by row (common.row_metrics), spacing, acceptance.
    results = []
    for s, separation in zip(rows, row_spacing_distance):
        b = blocks[s["block_id"]]
        ridge_side = b["guideline_id"] is not None and \
            guideline_type.get(b["guideline_id"]) == "below_ridge"
        m = k.row_metrics(f, s["geom"], environment, cfg, target=b["target"], ridge_side=ridge_side)
        bundle_row = "spacings" in s
        if bundle_row:
            spacing_row = k.bundle_row_spacing_row(separation, s["spacings"], c["row_spacing"], c["row_spacing_tol"])
            spacing_row["minimal_dist_m"] = s["minimal_dist_m"]
        else:
            spacing_row = k.row_spacing_row(separation, c["row_spacing"], c["row_spacing_tol"])
        m["row_spacing"], m["_row_spacing_dist"] = spacing_row, separation
        m["row_spacing_min_m"], m["row_spacing_max_m"] = spacing_row["min_m"], spacing_row["max_m"]
        m["row_spacing_p50_m"] = spacing_row["p50_m"]
        m["row_spacing_within_tol_ratio"] = spacing_row["good_ratio"]
        m["row_spacing_bad_ratio"] = spacing_row["bad_ratio"]
        reasons = [o for o in m["reasons"].split(";") if o]
        if fs_mode and s["mode"] == k.BUNDLE_MODE:
            # geometric reasons on the tree row; the water reasons come from the rip pieces
            reasons = [o for o in reasons if o not in WATER_REASONS]
            m["rips"], m["rip_flag"] = [], []
            for sid, sg in rips.get(s["id"], []):
                ms = k.row_metrics(f, sg, environment, cfg, target=b["target"], ridge_side=ridge_side)
                so = [o for o in ms["reasons"].split(";") if o in WATER_REASONS]
                if flag_only_mode:
                    # the water reasons are flags: they fail neither the rip piece nor the row
                    m["rip_flag"].append((so, k.water_flag_segments(ms, ms["length_m"], cfg)))
                    so = []
                m["rips"].append((sid, sg, ms, so))
            reasons += [o for o in WATER_REASONS if any(o in x[3] for x in m["rips"])]
        if bundle_row:
            if k.bundle_row_spacing_fails(spacing_row, c["row_spacing_error_max"], s["minimal_dist_m"],
                                    c["row_spacing"], c["row_spacing_tol"]) or \
                    (math.isfinite(s["minimal_gentle_m"])
                     and s["minimal_gentle_m"] < wedge_min - 1e-6):
                reasons.append("row_spacing")
        elif math.isfinite(c["row_spacing"]) and k.row_spacing_fails(spacing_row, c["row_spacing_error_max"]):
            reasons.append("row_spacing")
        m["reasons"] = ";".join(reasons)
        m["passed"] = all(o == "short row" for o in reasons)
        m["accepted"] = s["id"] in accepted
        results.append((s, b, m, reasons))

    # 3. Layers: row_metrics_items, row_segments, collect_points.
    field_names = k.SCHEMA["metrics"]["row_metrics_items"][1]
    recs, geo, segment_recs, segment_geoms_list, collector_recs, collector_geoms = [], [], [], [], [], []
    for s, b, m, _ in results:
        recs.append({"row_id": s["id"], "block_id": s["block_id"],
                    **{code_k: m[code_k] for code_k in field_names if code_k in m}})
        geo.append(s["geom"])
        sc = [x["s_m"] for x in m["segments"]]
        if sc:
            a, bb = segment_bounds(sc, m["length_m"], c["win"])
            for x, sa, sb in zip(m["segments"], a, bb):
                segment_recs.append({"row_id": s["id"], "s_m": x["s_m"],
                               "gradient_pct": x["gradient_pct"], "direction": x["direction"]})
                segment_geoms_list.append(substring(s["geom"], float(sa), float(sb)))
                x["length_m"] = float(sb - sa)
        for x in m["collect_points"]:
            collector_recs.append({"row_id": s["id"], "s_m": x["s_m"]})
            collector_geoms.append(Point(x["x"], x["y"]))
    crs = k.value(cfg, "project.crs")
    k.write_gpkg(path_of.metrics, "row_metrics_items", recs, geo, crs)
    k.write_gpkg(path_of.metrics, "row_segments", segment_recs, segment_geoms_list, crs)
    k.write_gpkg(path_of.metrics, "collect_points", collector_recs, collector_geoms, crs)
    if fs_mode or "rip_metrics_items" in k.gpkg_layers(path_of.metrics):
        sm_recs, sm_geoms = [], []
        for s, _, m, _ in results:
            for sid, sg, ms, so in m.get("rips", []):
                sm_recs.append({"rip_id": sid, "row_id": s["id"], "block_id": s["block_id"],
                               **{code_k: ms[code_k] for code_k in ("length_m", "p90_pct",
                                                        "max_pct", "correct_ratio",
                                                        "bad_ratio", "valley_crossing_count",
                                                        "valley_crossing_bad_count")},
                               "passed": not so, "reasons": ";".join(so)})
                sm_geoms.append(sg)
        k.write_gpkg(path_of.metrics, "rip_metrics_items", sm_recs, sm_geoms, crs)
    if flag_only_mode or "water_flags" in k.gpkg_layers(path_of.metrics):
        flag_only_recs, flag_only_geoms = [], []
        for s, _, m, _ in results:
            for (sid, sg, _, _), (_, segs) in zip(m.get("rips", []), m.get("rip_flag", [])):
                for a, bb, o in segs:
                    flag_only_recs.append({"rip_id": sid, "row_id": s["id"], "block_id": s["block_id"],
                                   "reason": o, "length_m": bb - a})
                    flag_only_geoms.append(substring(sg, a, bb))
        k.write_gpkg(path_of.metrics, "water_flags", flag_only_recs, flag_only_geoms, crs)

    # 4–5. Block summary and informative metrics (M-15, M-E10, M-28).
    def summarize(items_list):
        L = sum(m["length_m"] for _, _, m, _ in items_list)
        L_ok = sum(m["length_m"] for _, _, m, _ in items_list if m["passed"])
        p = [(m["length_m"], m["p90_pct"]) for _, _, m, _ in items_list
             if math.isfinite(m["p90_pct"])]
        wh = sum(x.get("length_m", 0.0) for _, _, m, _ in items_list for x in m["segments"]
                 if x["direction"] == "correct")
        wr = sum(x.get("length_m", 0.0) for _, _, m, _ in items_list for x in m["segments"]
                 if x["direction"] == "bad")
        wo = sum(x.get("length_m", 0.0) for _, _, m, _ in items_list for x in m["segments"])
        correct = ratio(wh, wh + wr) if wo > 0 and (wh + wr) / wo >= 0.1 else float("nan")
        return {"row_length_m": L, "passed_length_ratio": ratio(L_ok, L),
                "p90_length_weighted": ratio(sum(w * v for w, v in p), sum(w for w, _ in p)),
                "correct_ratio": correct,
                "row_spacing_distribution": k.row_spacing_distribution([m["_row_spacing_dist"] for _, _, m, _ in items_list],
                                                     [m["length_m"] for _, _, m, _ in items_list],
                                                     c["row_spacing"], c["row_spacing_tol"],
                                                     [m["row_spacing"] for _, _, m, _ in items_list])}

    # Character of the curved-row blocks (truly curved / contour infill; common.curved_character).
    character_text = k.curved_character(
        [{"id": bid, "guideline_id": b["guideline_id"], "anchor": b["anchor"]}
         for bid, b in blocks.items()],
        [{"block_id": s["block_id"], "d_m": s["d_m"]} for s in rows
         if s["mode"] == "curved" and s["d_m"] is not None])

    block_recs, block_marks = [], []
    for bid in sorted({s["block_id"] for s, _, _, _ in results}, key=k.natural_key):
        items_list = [e for e in results if e[0]["block_id"] == bid]
        b = blocks[bid]
        o = summarize(items_list)
        bg = b["geom"]
        own_turn_area = [r.geometry for r in turn_area_df.itertuples() if str(r.block_id) == bid
                       and r.geometry is not None and not r.geometry.is_empty]
        inner = bg.difference(shapely.union_all(own_turn_area + excluded)) \
            if own_turn_area or excluded else bg
        if math.isfinite(c["row_spacing"]):
            buffer_m_val = shapely.union_all([s["geom"].buffer(c["row_spacing"] / 2, cap_style="flat")
                                        for s, _, _, _ in items_list])
            covered = buffer_m_val.intersection(inner).area
            remainder = inner.difference(buffer_m_val).area
            grid = ratio(o["row_length_m"] * c["row_spacing"], inner.area)
        else:
            covered = remainder = grid = float("nan")
        steep, r2 = fitting_p90_k([s["k"] if s["k"] is not None else np.nan
                                       for s, _, _, _ in items_list],
                                      [m["p90_pct"] for _, _, m, _ in items_list])
        o["remainder_ratio"] = ratio(remainder, bg.area)
        se = o["row_spacing_distribution"]
        block_recs.append({"block_id": bid, **{code_k: v for code_k, v in o.items() if code_k != "row_spacing_distribution"},
                      "row_spacing_p50_m": se["p50_m"],
                      "row_spacing_within_tol_ratio": se["within_tol_length_ratio"],
                      "character_text": character_text.get(bid, "-")})
        block_marks.append({"block_id": bid, "target": b["target"], "mode": b["mode"],
                      "character_text": character_text.get(bid, "-"), "row_total": len(items_list),
                      **o, "coverage_share": ratio(covered, bg.area),
                      "p90_k_slope_pct_points": steep, "p90_k_R2": r2,
                      "row_length_grid_ratio": grid, "area_m2": bg.area})
    k.write_gpkg(path_of.metrics, "block_summary", block_recs, None, crs)

    # 5b. Threshold sensitivity (share of passed row length at several p90 limits) and coverage.
    thresholds = [float(x) for x in (k.value(cfg, "metrics.sensitivity_thresholds_pct") or [])]
    if fs_mode:
        # with a separate tree row and rip the gradient limit applies to the rip: the rip pieces,
        # together with the geometric reasons of the tree row
        m_list, metrics_block = [], []
        for s, _, m, reasons in results:
            geo_reason = [o for o in reasons if o not in WATER_REASONS]
            for _, _, ms, so in m.get("rips", []):
                m_list.append({"length_m": ms["length_m"], "p90_pct": ms["p90_pct"],
                               "max_pct": ms["max_pct"], "reasons": so + geo_reason})
                metrics_block.append(s["block_id"])
    else:
        m_list = [{"length_m": m["length_m"], "p90_pct": m["p90_pct"],
                   "max_pct": m["max_pct"], "reasons": reasons}
                  for _, _, m, reasons in results]
        metrics_block = [s["block_id"] for s, _, _, _ in results]
    sensitivity_data = k.threshold_sensitivity(m_list, thresholds, c["p90_max"], c["max_max"])
    for x in block_marks:
        x["threshold_sensitivity"] = k.threshold_sensitivity(
            [mm for mm, bid in zip(m_list, metrics_block) if bid == x["block_id"]],
            thresholds, c["p90_max"], c["max_max"])
    workable_df = read_layer(cfg, path_of.landform, "workable_area", mandatory=False)
    workable = shapely.union_all(geoms_list(workable_df)) if workable_df is not None and len(workable_df) else None
    covering = None
    if workable is not None and math.isfinite(c["row_spacing"]):
        strip_zone = shapely.union_all([s["geom"].buffer(c["row_spacing"] / 2, cap_style="flat")
                                 for s, _, _, _ in results])
        # One definition of headland (common.headland_area), as in step 06: the headlands of the
        # selected mode (the letter in the id is the mode of the rows, `<block>-<letter>-F<n>`).
        letter = {}
        for s in rows:
            letter.setdefault(s["block_id"], set()).add({"curved": "i", "straight": "e",
                                                       "polyline": "t",
                                                       k.BUNDLE_MODE: "k"}.get(s["mode"], "?"))
        turn_area_with = [r.geometry for r in turn_area_df.itertuples()
                     if r.geometry is not None and not r.geometry.is_empty and (
                         str(r.block_id) not in letter or not isinstance(r.id, str)
                         or len(str(r.id).split("-")) < 3
                         or str(r.id).split("-")[-2] in letter[str(r.block_id)])]
        covering = {"workable_m2": workable.area, "row_strip_m2": strip_zone.intersection(workable).area,
                   "row_strip_ratio": ratio(strip_zone.intersection(workable).area, workable.area),
                   "headland_m2": k.headland_area(turn_area_with, workable)}
        covering["headland_ratio"] = ratio(covering["headland_m2"], workable.area)

    # 6. Verdict, code, report.
    plan = summarize(results)
    not_reason = [e for e in results if not e[2]["passed"]]
    open_rows = [e for e in not_reason if not e[2]["accepted"]]
    reason_stats = {}
    for s, _, m, reasons in results:
        for o in reasons:
            st = reason_stats.setdefault(o, {"n_items": 0, "length_m": 0.0})
            st["n_items"] += 1
            st["length_m"] += m["length_m"]
    warnings_list = [f"a row in decisions.deviations_accepted is not among the selected rows: "
                        f"{x}" for x in sorted(set(accepted) - set(ids_list), key=k.natural_key)]
    for x in same:
        warnings_list.append(
            f"row pair with nearly the same geometry: {x['row_a']} and {x['row_b']} "
            f"({k.number(x['shared_length_m'], 0)} m within {k.number(k.SAME_DIST_M, 1)} m); "
            "the plan contains the same line twice")
    length_b = {}
    for s, _, m, _ in results:
        length_b[s["block_id"]] = length_b.get(s["block_id"], 0.0) + m["length_m"]
    character_total = k.character_summary(character_text, {bid: b["geom"].area / 1e4
                                              for bid, b in blocks.items()}, length_b)
    unique_m = plan_unique_length(results, same)
    bundle_row_spacing = None
    if bundle_mode and math.isfinite(c["row_spacing"]):
        spacings = np.concatenate([s["spacings"].ravel() for s in rows if "spacings" in s]
                               or [np.array([])])
        spacings = spacings[np.isfinite(spacings)]
        min_spacing_val = [s["minimal_dist_m"] for s in rows if math.isfinite(s["minimal_dist_m"])]
        everything = np.concatenate([np.asarray(t, dtype=float).ravel() for t in row_spacing_distance])
        everything = everything[np.isfinite(everything)]
        bundle_row_spacing = {
            "tightest_allowed_m": c["row_spacing"] - c["row_spacing_tol"],
            "minimal_dist_between_two_rows_m": float(min(min_spacing_val)) if min_spacing_val else None,
            "minimal_opposite_spacing_m": float(everything.min()) if everything.size else None,
            "tight_measure_point_count": int((everything < c["row_spacing"] - c["row_spacing_tol"] - 1e-6).sum()),
            "intra_bundle_spacing_min_m": float(spacings.min()) if spacings.size else None,
            "intra_bundle_spacing_max_m": float(spacings.max()) if spacings.size else None,
            "intra_bundle_within_tol_ratio": float(
                ((spacings >= c["row_spacing"] - c["row_spacing_tol"] - 1e-6)
                 & (spacings <= c["row_spacing"] + c["row_spacing_tol"] + 1e-6)).mean())
            if spacings.size else None,
            "between_bundles_wide_length_ratio": ratio(
                sum(m["row_spacing"].get("between_bundles_wide_ratio", 0.0) * m["length_m"]
                    for _, _, m, _ in results),
                sum(m["length_m"] for _, _, m, _ in results))}
        if has_infill_row:
            down = [s["minimal_gentle_m"] for s in rows if math.isfinite(s["minimal_gentle_m"])]
            bundle_row_spacing.update({
                "wedge_min_spacing_m": wedge_min,
                "infill_row_count": sum(1 for s in rows if s["infill_row"]),
                "infill_row_length_m": float(sum(s["geom"].length for s in rows if s["infill_row"])),
                "minimal_dist_infill_foreign_m": float(min(down)) if down else None,
                "infill_row_tight_count": sum(1 for x in down if x < wedge_min - 1e-6)})
        if l3:
            bundle_row_spacing["foreign_spacing_in_bundle_build"] = True
    tree_row_rip = None
    if fs_mode:
        sm = [(s, ms, so) for s, _, m, _ in results for _, _, ms, so in m.get("rips", [])]
        step_m = float(k.value(cfg, "metrics.sampling_step_m"))
        tree_row_L = sum(m["length_m"] for s, _, m, _ in results if s["mode"] == k.BUNDLE_MODE)
        rip_L = sum(ms["length_m"] for _, ms, _ in sm)
        many_map = {}
        for _, ms, so in sm:
            for o in so:
                x = many_map.setdefault(o, {"n_items": 0, "length_m": 0.0})
                x["n_items"] += 1
                x["length_m"] += ms["length_m"]
        tree_row_rip = {
            "tree_row_length_m": tree_row_L, "rip_count": len(sm), "rip_length_m": rip_L,
            "tree_row_without_rip_length_m": tree_row_L - rip_L,
            "rip_passed_count": sum(1 for _, _, so in sm if not so), "rip_reasons": many_map,
            "rip_valley_crossing_bad_count": sum(int(ms["valley_crossing_bad_count"]) for _, ms, _ in sm),
            "rip_wrong_direction_window_length_m": step_m * sum(
                1 for _, ms, _ in sm for x in ms["segments"] if x["direction"] == "bad"),
            "rip_p90_max_pct": max((ms["p90_pct"] for _, ms, _ in sm
                                          if math.isfinite(ms["p90_pct"])), default=None),
            "rip_max_max_pct": max((ms["max_pct"] for _, ms, _ in sm
                                          if math.isfinite(ms["max_pct"])), default=None),
            "rip_p90_length_weighted": ratio(
                sum(ms["length_m"] * ms["p90_pct"] for _, ms, _ in sm
                    if math.isfinite(ms["p90_pct"])),
                sum(ms["length_m"] for _, ms, _ in sm if math.isfinite(ms["p90_pct"]))),
            "tree_row_bad_valley_crossing_count": sum(int(m["valley_crossing_bad_count"])
                                               for _, _, m, _ in results),
            "threshold_sensitivity_basis": "the rip pieces",
            **({"water_flag": water_flag_sum(results)} if flag_only_mode else {}),
            "remark": "The water rules are measured on the rip pieces (rip_metrics_items); the "
                          "gradient and valley crossings of the tree row are for information (row_metrics_items)."}
        tree_row_rip["rip_without_water_error_count"] = (len(sm) - tree_row_rip["water_flag"]["would_fail_rip_count"]
                                                if flag_only_mode else tree_row_rip["rip_passed_count"])
    for key_of in open:
        warnings_list.append(f"{key_of} is not set: the condition that depends on it cannot be measured")

    if open:
        code, open_decision = k.CODE_DECISION_NEEDED, ", ".join(open)
    elif open_rows:
        code, open_decision = k.CODE_CONDITION_FAILED, "deviations_accepted"
    else:
        code, open_decision = k.CODE_DONE, None

    row_mark = []
    for s, b, m, reasons in results:
        row_mark.append({
            "row_id": s["id"], "block_id": s["block_id"], "k": s["k"], "target": b["target"],
            **{code_k: m[code_k] for code_k in field_names if code_k in m}, "reasons": reasons,
            "reason_numbers": {o: reason_counts(o, m, c) for o in reasons},
            "acceptance_reason": accepted.get(s["id"]), "row_spacing": m["row_spacing"],
            "ridge_crossing_count": m["ridge_crossing_count"], "banned_length_m": m["banned_length_m"],
            "collect_points_s_m": [x["s_m"] for x in m["collect_points"]],
            "crossings": m["crossings"],
            **({"rips": [{"rip_id": sid, "length_m": ms["length_m"],
                            "p90_pct": ms["p90_pct"],
                            "max_pct": ms["max_pct"],
                            "valley_crossing_bad_count": ms["valley_crossing_bad_count"],
                            "reasons": so, "crossings": ms["crossings"],
                            **({"flags": flg[0]} if flag_only_mode else {})}
                           for (sid, _, ms, so), flg in zip(
                               m.get("rips", []),
                               m.get("rip_flag") or [None] * len(m.get("rips", [])))]}
               if fs_mode and "rips" in m else {})})
    report = k.write_report(cfg, STEP, {
        "step": STEP, "code": code, "config": k.config_digest(cfg, CONFIG_KEYS),
        "decisions": {"deviations_accepted": k.decision(cfg, "deviations_accepted")},
        "plan": {**plan, "row_total": len(results), "passed_count":
                 len(results) - len(not_reason), "accepted_count": len(not_reason) - len(open_rows),
                 "noncompliant_count": len(open_rows), "reasons": reason_stats,
                 "threshold_sensitivity": sensitivity_data, "covering": covering,
                 "unique_row_length_m": unique_m, "nearly_same_row_pairs": same,
                 "curved_character": character_total, "bundle_row_spacing": bundle_row_spacing,
                 **({"tree_row_rip": tree_row_rip} if fs_mode else {})},
        "blocks": block_marks, "rows": row_mark, "reason_meanings": {o: REASONS[o] for o in reason_stats},
        "warnings_list": warnings_list, "open_decision": open_decision,
        "possibilities": (BUNDLE_OPTIONS_AVAILABLE if bundle_mode else OPTIONS_AVAILABLE)
        if code == k.CODE_CONDITION_FAILED else []})
    summary = {"row_total": len(results), "noncompliant_count": len(open_rows),
                 "row_length_m": plan["row_length_m"],
                 "row_strip_ratio": covering["row_strip_ratio"] if covering else None,
                 "accepted_count": len(not_reason) - len(open_rows),
                 "passed_length_ratio": plan["passed_length_ratio"],
                 "p90_length_weighted": plan["p90_length_weighted"],
                 "row_spacing_within_tol_ratio": plan["row_spacing_distribution"][
                     "within_tol_length_ratio"],
                 "nearly_same_row_pairs_count": len(same)}
    k.update_status(cfg, STEP, code, input_files, CONFIG_KEYS, DECISION_KEYS,
                      [path_of.metrics, report], summary, open_decision)

    # Summary for people.
    output(f"07. Measurement and compliance: {len(results)} rows, {len(block_marks)} blocks.")
    for s, b, m, reasons in results:
        if m["passed"]:
            continue
        mark = " [accepted]" if m["accepted"] else ""
        output(f"  {s['id']} (block {s['block_id']}, {k.number(m['length_m'], 1)} m){mark}: "
           + "; ".join(reason_text(o, m, c) for o in reasons))
    output("Blocks:")
    for x in block_marks:
        output(f"  {x['block_id']} ({x['target']}, {x['mode']}): {x['row_total']} rows, "
           f"{k.number(x['row_length_m'], 0)} m; passed length "
           f"{k.number(100 * x['passed_length_ratio'], 0)}%, "
           f"p90 (length-weighted) {k.percent(x['p90_length_weighted'])}, "
           f"correct ratio {k.number(x['correct_ratio'])}, "
           f"remainder {k.number(100 * x['remainder_ratio'], 1)}%; "
           f"row spacing p50 {k.number(x['row_spacing_distribution']['p50_m'], 1)} m, within tolerance "
           f"{k.number(100 * x['row_spacing_distribution']['within_tol_length_ratio'], 0)}%; "
           f"for information: p90 ~ k slope {k.number(x['p90_k_slope_pct_points'], 3)} "
           f"percentage points/row (R² {k.number(x['p90_k_R2'])}), row length / grid "
           f"{k.number(x['row_length_grid_ratio'])}")
    for warn_msg in warnings_list:
        output(f"Warning: {warn_msg}")
    if sensitivity_data:
        print(f"Threshold sensitivity (share of passed {'rip length' if fs_mode else 'row length'}; "
              "the max limit is "
              f"{k.number(c['max_max'] / c['p90_max'], 1)} times the p90 limit, the other reasons unchanged; H-24):")
        for x in sensitivity_data:
            print(f"  p90 ≤ {k.percent(x['threshold_pct'], 1)}, max ≤ "
                  f"{k.percent(x['max_threshold_pct'], 1)}: passed "
                  f"{k.percent(100 * x['passed_length_ratio'], 1)} ({x['passed_count']} "
                  f"{'rip pieces' if fs_mode else 'rows'}); "
                  f"by p90 alone {k.percent(100 * x['p90_only_length_ratio'], 1)}")
    if covering:
        print(f"Coverage: the row strips (± row spacing/2) cover "
              f"{k.percent(100 * covering['row_strip_ratio'], 1)} of the workable area, the headland "
              f"{k.percent(100 * covering['headland_ratio'], 1)}.")
    print("Row spacing (independent of blocks, to the nearest other row, on both sides): "
          + k.row_spacing_distribution_text(plan["row_spacing_distribution"]) + f"; expected "
          f"{k.number(c['row_spacing'])} ± {k.number(c['row_spacing_tol'])} m, a row fails if it is outside on more than "
          f"{k.number(100 * c['row_spacing_error_max'], 0)}% of its length.")
    if bundle_row_spacing:
        x = bundle_row_spacing
        print(f"Bundle mode: smallest distance between two rows "
              + (f"{k.number(x['minimal_dist_between_two_rows_m'])} m"
                 if x["minimal_dist_between_two_rows_m"] is not None else
                 f"more than {k.number(x['tightest_allowed_m'] + 1.0, 1)} m")
              + f" (at least {k.number(x['tightest_allowed_m'], 1)} m needed), tight measuring points "
              f"{x['tight_measure_point_count']}; facing spacing within a bundle "
              f"{k.number(x['intra_bundle_spacing_min_m'])}–{k.number(x['intra_bundle_spacing_max_m'])} m; "
              f"the wider gap between bundles is on "
              f"{k.number(100 * x['between_bundles_wide_length_ratio'], 1)}% of the row length (wedge, not a fault).")
        if "infill_row_count" in x and x.get("foreign_spacing_in_bundle_build"):
            print("Foreign spacing (bundle.foreign_spacing_in_bundle_build): smallest distance between "
                  "rows of two different bundles "
                  + (f"{k.number(x['minimal_dist_infill_foreign_m'])} m"
                     if x["minimal_dist_infill_foreign_m"] is not None else
                     f"more than {k.number(x['wedge_min_spacing_m'] + 1.0, 1)} m")
                  + f" (at least {k.number(x['wedge_min_spacing_m'], 2)} m needed, bundle.wedge_min_spacing_m); "
                  f"infill rows: {x['infill_row_count']}.")
        elif "infill_row_count" in x:
            print(f"Infill rows: {x['infill_row_count']} rows, {k.number(x['infill_row_length_m'], 0)} m; smallest "
                  f"distance between an infill row and a row of another bundle "
                  + (f"{k.number(x['minimal_dist_infill_foreign_m'])} m"
                     if x["minimal_dist_infill_foreign_m"] is not None else
                     f"more than {k.number(x['wedge_min_spacing_m'] + 1.0, 1)} m")
                  + f" (at least {k.number(x['wedge_min_spacing_m'], 2)} m needed, bundle.wedge_min_spacing_m).")
    if tree_row_rip:
        x = tree_row_rip
        print(f"Tree row and rip: tree row {k.number(x['tree_row_length_m'], 0)} m, rip {x['rip_count']} "
              f"pieces, {k.number(x['rip_length_m'], 0)} m (tree row without rip "
              f"{k.number(x['tree_row_without_rip_length_m'], 0)} m); water rules on the rip: "
              f"{x['rip_without_water_error_count']}/{x['rip_count']} pieces without a water rule violation, wrong "
              f"valley crossings {x['rip_valley_crossing_bad_count']}, highest p90 "
              f"{k.percent(x['rip_p90_max_pct'])}, highest gradient "
              f"{k.percent(x['rip_max_max_pct'])}; on the tree row (for information) wrong "
              f"valley crossings {x['tree_row_bad_valley_crossing_count']}.")
        if flag_only_mode:
            j = x["water_flag"]
            print("The water rules only flag (bundle.water_rule_flag_only; they do not fail "
                  f"a row): subsoiling sloping towards the valley {k.number(j['length_m']['toward_valley'], 0)} m, "
                  f"above the p90 limit {k.number(j['length_m']['above_p90'], 0)} m, above the "
                  f"maximum gradient limit {k.number(j['length_m']['above_max'], 0)} m; "
                  f"{j['would_fail_rip_count']} rip pieces would fail on a water rule (" + (", ".join(
                      f"{o} {v['n_items']}" for o, v in j["reasons"].items()) or "none") + ").")
    if character_text:
        print("Character of the curved blocks: " + k.character_description(character_total) + ".")
    if same:
        print(f"Nearly identical row pairs: {len(same)} (" + ", ".join(
            f"{x['row_a']} = {x['row_b']}" for x in same[:10])
            + (", …" if len(same) > 10 else "") + f"); unique row length "
            f"{k.number(unique_m, 0)} m of {k.number(plan['row_length_m'], 0)} m.")
    print(f"Plan: {len(results)} rows, passed {len(results) - len(not_reason)}, "
          f"accepted {len(not_reason) - len(open_rows)}, failing {len(open_rows)}; "
          f"passed length {k.number(100 * plan['passed_length_ratio'], 1)}%, "
          f"p90 (length-weighted) {k.percent(plan['p90_length_weighted'])}"
          + (f" (that of the tree row, for information; of the rip "
             f"{k.percent(tree_row_rip['rip_p90_length_weighted'])})" if tree_row_rip else "")
          + f". Code: {code}.")
    if code == k.CODE_DECISION_NEEDED:
        print(f"Decision needed: {open_decision} (project decision; until then the condition that "
              "depends on it cannot be measured). The measurement is done.")
    elif code == k.CODE_CONDITION_FAILED:
        print("There are failing rows (reasons and numbers above and in the report). Options:")
        for i, x in enumerate(BUNDLE_OPTIONS_AVAILABLE if bundle_mode else OPTIONS_AVAILABLE, 1):
            print(f"  {i}. {x}")
    print(f"Report: {report}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
