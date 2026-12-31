"""Step 04: guidelines (keyline in two variants, guideline through a guide point, ridge contour).

From the chosen keypoints it makes a keyline (`valley_shape` and `shared` variants), from the
chosen guide points a guideline, and from the lowest point of every ridge line a `below_ridge`
contour. For every line it reports the suggested direction, the direction prediction for both
directions, q90, the estimated block depth and the smallest radius of curvature
(`references/steps.md`).

Input: `R/work-dem.tif`, `R/valley-distance.tif`; `K/landform.gpkg` (`valley_lines`,
`ridge_lines`, `catchments`, `workable_area`; `excluded_areas` optional); `K/keypoint.gpkg`
(`keypoint_candidates`, `guide_point_candidates`); decisions: `keypoints`, `guide_points` (lists
of ids, for example ["V1-A1"], ["GP1"]), `keyline_length` ("valley_shape" | "shared", or a table
keyed by the base id of the keyline: {KV1 = "shared"}), `guideline_directions` ({line_id:
"down" | "up" | "both"}, for a keyline the id of the chosen variant: KV1 or KV1-C); the forms:
`references/steps.md`; keys: `guidelines.*`, `metrics.*`, `pattern.row_spacing_m`.

Output: `K/guidelines.gpkg` (`start_lines`, `shared_intersections`), the report
`04-guidelines.json`, the `04-guidelines` entry of the status file.
Code: 1 bad input or malformed decision (including several keypoints in one valley); 3 if there is
neither `keypoints` nor `guide_points` (no output), or `keyline_length` (only if there is a
keyline) or `guideline_directions` is missing (lines written); 2 if a **chosen** line deviates
from its contour by more than `guidelines.contour_tol_m`, or a chosen point gave no line;
otherwise 0. All to-dos, unmet conditions and warnings are printed in one place at the end.

Ids (stable, independent of the order of the decision list, `line_ident`): a keyline is named
after the valley of the keypoint (V5-A1 → KV5, KV5-C; one keypoint per valley), a guideline
after its guide point (GP2 → GL2, RE1 → GL-RE1), below_ridge after its ridge (G7 → BR7).

Printed output: a detail line only for keylines, guidelines and chosen lines (the keys of
`guideline_directions`, `below_ridge` too); the other lines (mostly `below_ridge`) get one summary
line (count, ranges). The "estimated block depth < row spacing" warning appears once, in the
block at the end. The JSON report holds every line in full.

Run: bash <skill>/scripts/run.sh draw_guidelines --config <project file> [--quiet]

Assumptions and limits:
- `ridge_lines` has no `primary` field, so every ridge line gets a `below_ridge` line. Of the
  `below_ridge` lines with the same geometry (Hausdorff distance <= one cell) one is kept (that of
  the first ridge, `source_id`); the other ridges go into the `merged_below_ridge` table of the
  report ({BR id: [ridge id, ...]}).
- The `keyline_length` decision is needed only if there is a keyline.
- An inner deadband (CURVATURE_DEADBAND, 1e-4 1/m, R = 10 km) filters noise when looking for a
  change of curvature sign; on a plane slope the `valley_shape` variant thus runs to the boundary
  of the workable area.
- A valley counts as crossed if the line only touches the valley line (distance <= half a cell),
  for example a valley running along the boundary of the workable area.
- `predicted_collect_point`: the collect points of both directions in one string
  ("down: E N; E N | up: E N", rounded to 0.1 m).
- `predict_direction` runs on the whole line; q90 on the part clipped to the line's own catchment.
- Contour deviation is measured on the written (simplified) line, because that is staked out.
- Keypoint in an excluded area: if the contour clipped to the workable area does not come within
  one cell of the keypoint, but step 03 marked the point as workable (`on_workable_area` = 1:
  `in_excluded_strip`, or `decisions.keypoint_in_excluded_area`), the clip area is the workable
  area plus the `excluded_areas` polygons containing the keypoint. The keyline thus starts from
  the keypoint; every other excluded area still cuts it. The length inside the excluded area:
  `in_excluded_area_m` (report).
- The form of the decisions (`_check_decision`, code 1) is checked before writing: with a
  malformed decision `guidelines.gpkg` is not rewritten.

Algorithm:
1. keyline: the contour of the keypoint (`contour_through_point`), on the `skewed` surface if a
   skew is set; clipped to the workable area (widened by its own excluded area for a keypoint that
   stays in one), the piece nearest the keypoint = `shared` variant;
2. `valley_shape`: the bearing of the contour resampled at 1 m, Gaussian smoothing
   (`guidelines.curvature_smoothing_m`), the first change of sign of its derivative (curvature)
   from the keypoint in both directions, or the end of the piece (the workable boundary);
3. `shared`: at every crossing of another main valley line dz = z(that valley's own keypoint: the
   chosen one, else the first A not at the mouth, else the B candidate) - z(line at the crossing);
   `keyline_position` = |dz| <= tolerance;
4. guideline through the guide point; `below_ridge` through the lowest point of the ridge, clipped
   at the neighbouring valley lines; both clipped to the workable area;
5. per line: suggested direction (M-6, M-10, M-11), `predict_direction` down and up, q90 on the
   part clipped to its own catchment, d_estimated = p90_max / q90, min_R, warning;
6. simplification with tolerance `guidelines.simplification_tol_m`, then measure the contour
   deviation; if it exceeds `guidelines.contour_tol_m`, halve the tolerance (below 1 cm the raw
   line). The deviation comes from simplification (lateral tolerance x slope), not from DTM noise:
   it is measured on the same surface the line was made from.
"""
import math
import sys
from pathlib import Path

import numpy as np
import shapely
from scipy.ndimage import gaussian_filter1d
from shapely.geometry import Point
from shapely.ops import nearest_points, substring

sys.path.insert(0, str(Path(__file__).resolve().parent))

import analyse_landform as lmod  # noqa: E402
import common as k  # noqa: E402

STEP = "04-guidelines"
CONFIG_KEYS = ["guidelines.*", "metrics.*", "pattern.row_spacing_m"]
SIMPLIFY_MIN_M = 0.01     # below this simplification tolerance the raw line is kept
DECISION_KEYS = ["keypoints", "guide_points", "keyline_length", "guideline_directions"]
CURVATURE_STEP_M = 1.0         # resampling step for the curvature
CURVATURE_DEADBAND = 1e-4        # 1/m; a smaller |curvature| does not change the sign
SUGGESTED = {"keyline": "both", "guideline": "down", "below_ridge": "up"}
VARIANTS = k.KEYLINE_VARIANTS


# --- Helpers ----------------------------------------------------------------------------------

_natural_key = k.natural_key  # natural sort (V2 < V10)


def _machine_piece(line, workable, point_item, tolerance):
    """Of the pieces of the line clipped to the workable area, the one nearest the point (on a tie
    the longer one); None if no piece is within `tolerance`."""
    candidates = [(d.distance(point_item), i, d) for i, d in enumerate(k.pieces(line.intersection(workable)))]
    candidates = [j for j in candidates if j[0] <= tolerance]
    return min(candidates, key=lambda j: (j[0], j[1]))[2] if candidates else None


def _intersection_s(line, other, tolerance):
    """Arc lengths (m) on the line of its crossings with another line, sorted. If they do not
    cross but the distance is <= tolerance (touching), the arc length of the nearest point."""
    g = line.intersection(other)
    if g.is_empty:
        if line.distance(other) > tolerance:
            return []
        p = nearest_points(line, other)[0]
        return [float(line.project(p))]
    s = sorted({round(float(line.project(Point(c))), 3) for c in shapely.get_coordinates(g)})
    # the two ends of a line-like overlap are one crossing: merge within 1 m
    output = []
    for x in s:
        if not output or x - output[-1] > 1.0:
            output.append(x)
    return output


def curvature(line, smoothing_m, step=CURVATURE_STEP_M):
    """Plan curvature (1/m) along the arc length: Gaussian smoothing of the bearing
    (standard deviation = smoothing_m), then its derivative by arc length. Returns (s, kappa) at
    segment midpoints."""
    s, p = k.resample_again(line, step)
    d = np.diff(p, axis=0)
    h = float(s[1] - s[0])
    theta = np.unwrap(np.arctan2(d[:, 1], d[:, 0]))
    theta = gaussian_filter1d(theta, sigma=max(smoothing_m / h, 1e-9), mode="nearest")
    return s[:-1] + h / 2.0, np.gradient(theta, h)


def valley_shape_bounds(line, s0, smoothing_m):
    """The two ends of the valley shape on the line: the first change of curvature sign from s0 in
    both directions (with a deadband), or the end of the line. Returns (s_low, s_high, ok_lower,
    ok_upper); each ok is "curvature" or "boundary"."""
    s, curv = curvature(line, smoothing_m)
    L = float(line.length)
    if len(s) < 3:
        return 0.0, L, "boundary", "boundary"
    i0 = int(np.argmin(np.abs(s - s0)))
    mark0 = np.sign(curv[i0]) if abs(curv[i0]) > CURVATURE_DEADBAND else 0.0
    if mark0 == 0:
        return 0.0, L, "boundary", "boundary"

    def search(step):
        zero = None
        rng = range(i0 + step, len(s), 1) if step > 0 else range(i0 - 1, -1, -1)
        for j in rng:
            a, b = curv[j - step] * mark0, curv[j] * mark0
            if a > 0 >= b:  # zero crossing: linear interpolation
                zero = s[j - step] + (s[j] - s[j - step]) * a / (a - b)
            if b < -CURVATURE_DEADBAND and zero is not None:
                return float(zero), "curvature"
        return (L if step > 0 else 0.0), "boundary"

    s_high, ok_upper = search(1)
    s_low, ok_lower = search(-1)
    return s_low, s_high, ok_lower, ok_upper


def level_deviation(f, line, level):
    """Largest deviation (m) from the level of the elevations sampled every 1 m along the line."""
    m = k.sampling_step(f, line, 1.0)
    d = np.abs(m["z"] - level)
    d = d[np.isfinite(d)]
    return float(d.max()) if d.size else float("nan")


def line_ident(type_name, source_id):
    """Stable guideline id from the source point, independent of the order of the decision list:
    a keyline from the keypoint's valley (V5-A1 → KV5; one keypoint per valley), a guideline from
    the guide point (GP2 → GL2, RE1 → GL-RE1), below_ridge from the ridge (G7 → BR7)."""
    f = str(source_id)
    if type_name == "keyline":
        return "K" + f.split("-")[0]
    if type_name == "guideline":
        return "GL" + f[2:] if f.startswith("GP") else "GL-" + f
    return "BR" + f[1:] if f.startswith("G") and f[1:].isdigit() else "BR-" + f


def simplify_line(ft, v, level, tolerance_m, max_deviation_m):
    """The written line: simplified with `tolerance_m`; if the contour deviation then exceeds
    `max_deviation_m`, halve the tolerance (below SIMPLIFY_MIN_M keep the raw line). The deviation
    comes from simplification (lateral tolerance x slope), not from DTM noise: it is measured on
    the surface the line was made from. Returns (line, deviation m, tolerance m)."""
    t = float(tolerance_m)
    while True:
        output = v.simplify(t, preserve_topology=True) if t > 0 else v
        e = level_deviation(ft, output, level)
        if e <= max_deviation_m or t <= 0:
            return output, e, t
        t = t / 2.0 if t / 2.0 >= SIMPLIFY_MIN_M else 0.0


def _collector_text(predict):
    parts_list = []
    for direction in ("down", "up"):
        points = predict[direction]["collect_points"]
        parts_list.append(f"{direction}: " + ("; ".join(f"{x:.1f} {y:.1f}" for x, y in points) or "-"))
    return " | ".join(parts_list)


def _catchment(catchments, point_item, valley_id=None):
    """The line's own catchment: that of the source valley if any; otherwise the smallest
    catchment containing the point; None if there is none."""
    if valley_id is not None:
        g = [geom for vid, geom in catchments if vid == valley_id]
        if g:
            return shapely.union_all(g)
    keep_mask = [geom for _, geom in catchments if geom.covers(point_item)]
    return min(keep_mask, key=lambda g: (g.area, g.wkb)) if keep_mask else None


# --- Input -----------------------------------------------------------------------------------

def _check_decision(cfg, lines, left_out=()):
    """Form of the `keyline_length` and `guideline_directions` decisions (references/steps.md). Exit
    code 1 on error, before the output is written. Input: lines = {id: (type_name, variant)};
    left_out (why some points gave no line; goes into the error message, as it is often the cause).
    Returns the list of missing decisions."""
    missing = []
    keyline_base = {i for i, (t, v) in lines.items() if t == "keyline" and v == "valley_shape"}
    keyline_length_choice = k.decision(cfg, "keyline_length")
    if keyline_length_choice is None:
        if keyline_base:
            missing.append("keyline_length")
    else:
        values_list = keyline_length_choice.values() if isinstance(keyline_length_choice, dict) else [keyline_length_choice]
        if any(e not in VARIANTS for e in values_list):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: decisions.keyline_length: {keyline_length_choice!r}; "
                                         f"allowed values: {', '.join(VARIANTS)}, or a table "
                                         "{ KV1 = \"shared\" }.")
        unknown = sorted(set(keyline_length_choice) - keyline_base, key=_natural_key) if isinstance(keyline_length_choice, dict) else []
        absent = sorted(keyline_base - set(keyline_length_choice), key=_natural_key) if isinstance(keyline_length_choice, dict) else []
        if unknown or absent:
            k.exit_with(k.CODE_BAD_INPUT, "Error: the decisions.keyline_length table must name the base "
                    f"ids of the keylines ({', '.join(sorted(keyline_base, key=_natural_key)) or '-'}); "
                    + "; ".join(
                        ([f"unknown: {', '.join(unknown)}"] if unknown else [])
                        + ([f"missing: {', '.join(absent)}"] if absent else [])) + ".")
    if k.decision(cfg, "guideline_directions") is None:
        missing.append("guideline_directions")
    errors = k.guideline_directions_errors(cfg, lines)
    if errors:
        k.exit_with(k.CODE_BAD_INPUT, "Error: " + "; ".join(errors) + "."
                + "".join(f"\nPoint left out (no line made from it): {h}" for h in left_out)
                + "\nThe output (guidelines.gpkg) was not rewritten.")
    return missing


# --- Main program ----------------------------------------------------------------------------

def _value_range(values_list, notes_map):
    """Range of the finite values as "a–b"; "–" if there is none."""
    v = [float(x) for x in values_list if x is not None and math.isfinite(float(x))]
    return "–" if not v else f"{k.number(min(v), notes_map)}–{k.number(max(v), notes_map)}"


def _summary_row(rows, report_path):
    """One summary line for the lines not printed in detail (count, ranges)."""
    types = {}
    for o in rows:
        types[o["type_name"]] = types.get(o["type_name"], 0) + 1
    title = ", ".join(f"{n_items} {t}" for t, n_items in sorted(types.items()))
    warn_mask = sum(1 for o in rows if o["warning"])
    return (f"Not detailed: {len(rows)} lines ({title}); length "
            f"{_value_range((o['length_m'] for o in rows), 0)} m, q90 "
            f"{_value_range((o['q90_per_km'] for o in rows), 2)} 1/km, estimated block depth "
            f"{_value_range((o['d_estimated_m'] for o in rows), 1)} m, min R "
            f"{_value_range((o['min_R_m'] for o in rows), 1)} m, contour deviation "
            f"{_value_range((o['level_deviation_m'] for o in rows), 3)} m; prediction warnings on "
            f"{warn_mask} lines. All numbers of every line are in the report: {report_path}.")


def _log(cfg, topic):
    """Example decision log path to write in: <decision_log_dir>/YYYY-MM-DD-<topic>.md."""
    return f"{k.value(cfg, 'project.decision_log_dir')}/YYYY-MM-DD-{topic}.md"


def _closing(code, warning, failed, todos):
    """End of output: every warning, unmet condition and to-do in one place."""
    sys.stdout.flush()
    if warning or failed or todos:
        print("=" * 72)
    for row_line in warning:
        print(f"Warning: {row_line}")
    for row_line in failed:
        print(f"Not met: {row_line}")
    for row_line in todos:
        print(f"Decision needed: {row_line}")
    print({k.CODE_DONE: "Step 04 done (0).",
           k.CODE_CONDITION_FAILED: "Step 04: a measurable condition is not met (2).",
           k.CODE_DECISION_NEEDED: "Step 04 stopped (decision needed) (3)."}[code])
    return code


def main(argv=None):
    ap = k.base_cli("Step 04: guidelines (keyline, guideline, below_ridge).")
    args = ap.parse_args(argv)
    try:
        sys.stdout.reconfigure(line_buffering=True)   # error messages land at the end of the output
    except (AttributeError, ValueError):
        pass
    return run_it(k.load_config(args.config), args.quiet)


def run_it(cfg, quiet=False):
    path_of = k.file_paths(cfg)
    print_out = (lambda *a: None) if quiet else print
    report_path = path_of.report_dir / f"{STEP}.json"
    input_files = [path_of.work_dem, path_of.valley_distance_raster, path_of.landform, path_of.keypoint]

    def status(code, summary, open):
        mark = k.write_report(cfg, STEP, {**summary, "code": code, "open_decision": open,
                                         "config": k.config_digest(cfg, CONFIG_KEYS)})
        output_files = ([path_of.guidelines] if path_of.guidelines.exists() else []) + [mark]
        k.update_status(cfg, STEP, code, input_files, CONFIG_KEYS, DECISION_KEYS,
                          output_files, summary, open)

    missing = k.missing_values(cfg, CONFIG_KEYS)
    if missing:
        msg = ("Missing configuration value (project decision needed, references/steps.md): "
              + ", ".join(missing))
        status(k.CODE_DECISION_NEEDED, {"missing_values": missing}, msg)
        return _closing(k.CODE_DECISION_NEEDED, [], [], [msg])

    # Inputs
    f = k.read_raster(cfg, path_of.work_dem)
    vdist = k.read_raster(cfg, path_of.valley_distance_raster)
    if vdist.z.shape != f.z.shape or vdist.transform != f.transform:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the grid of {path_of.valley_distance_raster} differs from that of the working DEM.")
    valley_df = k.read_layer(cfg, path_of.landform, "valley_lines")
    ridge_df = k.read_layer(cfg, path_of.landform, "ridge_lines")
    catchment_df = k.read_layer(cfg, path_of.landform, "catchments")
    workable_df = k.read_layer(cfg, path_of.landform, "workable_area")
    kp_df = k.read_layer(cfg, path_of.keypoint, "keypoint_candidates")
    guide_pt_df = k.read_layer(cfg, path_of.keypoint, "guide_point_candidates", mandatory=False)
    workable = shapely.union_all([g for g in workable_df.geometry if g is not None])
    excluded_df = k.read_layer(cfg, path_of.landform, "excluded_areas", mandatory=False)
    excluded_parts = [] if excluded_df is None else [
        (str(r.reason), d) for r in excluded_df.itertuples() if r.geometry is not None
        for d in shapely.get_parts(r.geometry) if not d.is_empty]
    valleys = sorted(((str(r.id), bool(r.primary), r.geometry) for r in valley_df.itertuples()),
                     key=lambda t: _natural_key(t[0]))
    main_line = lmod.read_main_lines(cfg, path_of.landform, valley_df)
    catchments = [(str(r.valley_id), r.geometry) for r in catchment_df.itertuples()]
    candidates = {str(r.id): r for r in kp_df.itertuples()}
    guide_points = {} if guide_pt_df is None else {str(r.id): r for r in guide_pt_df.itertuples()}

    # Decision gate 1: nothing to compute without a starting point
    d_kp = k.decision(cfg, "keypoints") or []
    d_guide_pt = k.decision(cfg, "guide_points") or []
    if not d_kp and not d_guide_pt:
        option_pair = (sorted(candidates, key=_natural_key), sorted(guide_points, key=_natural_key))
        msg = ("decisions.keypoints or decisions.guide_points is missing: make the step 03 "
              "decision first (references/steps.md).\n"
              f"  Keypoint candidates: {', '.join(option_pair[0]) or '-'}\n"
              f"  Guide point candidates: {', '.join(option_pair[1]) or '-'}")
        status(k.CODE_DECISION_NEEDED, {"keypoint_candidates": option_pair[0],
                                    "guide_point_candidates": option_pair[1]},
                "keypoints or guide_points")
        return _closing(k.CODE_DECISION_NEEDED, [], [], [msg])
    for title, items_list, available_set in (("keypoints", d_kp, candidates), ("guide_points", d_guide_pt, guide_points)):
        if not isinstance(items_list, list) or any(str(x) not in available_set for x in items_list):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: decisions.{title} = {items_list!r}: no such candidate; "
                                         f"choose from: {', '.join(sorted(available_set, key=_natural_key)) or '-'}.")
    per_valley = {}
    for kp_id in map(str, d_kp):
        per_valley.setdefault(str(candidates[kp_id].valley_id), []).append(kp_id)
    more = {v: ids for v, ids in per_valley.items() if len(ids) > 1}
    if more:
        k.exit_with(k.CODE_BAD_INPUT, "Error: decisions.keypoints: keep one keypoint per valley "
                "(T-17), the keyline id is that of the valley (V5-A1 → KV5); several in: "
                + "; ".join(f"{v}: {', '.join(ids)}" for v, ids in
                            sorted(more.items(), key=lambda t: _natural_key(t[0]))) + ".")

    # Configuration (ratios for the functions)
    skew = float(k.value(cfg, "guidelines.skew_pct"))
    smoothing_m = float(k.value(cfg, "guidelines.curvature_smoothing_m"))
    shared_tol = float(k.value(cfg, "guidelines.shared_keyline_tol_m"))
    simplification = float(k.value(cfg, "guidelines.simplification_tol_m"))
    level_tol = float(k.value(cfg, "guidelines.contour_tol_m"))
    win = float(k.value(cfg, "metrics.window_m"))
    step = float(k.value(cfg, "metrics.sampling_step_m"))
    p90_max = float(k.value(cfg, "metrics.p90_max_pct")) / 100.0
    row_spacing = float(k.value(cfg, "pattern.row_spacing_m"))
    f_plan = k.skewed(f, vdist, skew / 100.0) if skew > 0 else f
    tolerance = f.cell  # the starting point may be at most one cell from the line

    lines = []      # (record, geometry, level, design_surface)
    intersections_list = []
    errors = []

    def _field(r, title):
        v = getattr(r, title, None)
        return False if k.has_no_value(v) else bool(v)

    def candidate_z(valley_id):
        """Elevation of the valley's own keypoint (T-29): the chosen keypoint; if none, the first A
        candidate not at the mouth; if none, the B candidate."""
        own = [r for i, r in candidates.items() if str(r.valley_id) == valley_id]
        selected = [r for r in own if str(r.id) in per_valley.get(valley_id, [])]
        a = sorted((r for r in own if r.type_name == "A" and not _field(r, "at_mouth")),
                   key=lambda r: r.rank)
        b = [r for r in own if r.type_name == "B"]
        for r in selected + a[:1] + b[:1]:
            return float(f.z_xy(r.geometry.x, r.geometry.y))
        return float("nan")

    # 1–3. Keylines (id from the valley of the keypoint: stable)
    for kp_id in sorted(map(str, d_kp), key=_natural_key):
        r = candidates[kp_id]
        P = r.geometry
        z_kp = float(f.z_xy(P.x, P.y))
        complete = k.contour_through_point(f_plan, P.x, P.y)
        shared = None if complete is None else _machine_piece(complete, workable, P, tolerance)
        own_excluded, excluded_reasons = None, []
        if shared is None and complete is not None and _field(r, "on_workable_area"):
            # Step 03 says the keypoint is workable although it lies in an excluded area
            # (`in_excluded_strip`, or the owner's `keypoint_in_excluded_area`). Exclusions apply
            # to rows, not to the keypoint: the line also runs through the excluded area(s)
            # containing the keypoint; every other excluded area still cuts it.
            # Rows (steps 05–07) are still kept out of the excluded area.
            # Only the polygon containing the keypoint; if none covers it (point on an edge,
            # within a cell), the nearest. A touching neighbour with another reason still cuts.
            own = [(reason, g) for reason, g in excluded_parts if g.covers(P)]
            if not own:
                nearby = [(g.distance(P), reason, g) for reason, g in excluded_parts if g.distance(P) <= tolerance]
                own = [min(nearby, key=lambda x: x[0])[1:]] if nearby else []
            if own:
                own_excluded = shapely.union_all([g for _, g in own])
                excluded_reasons = sorted({reason for reason, _ in own})
                shared = _machine_piece(complete, workable.union(own_excluded), P, tolerance)
        if shared is None:
            reason = ("the keypoint is not on the workable area" if not workable.buffer(tolerance).covers(P)
                  else "no contour runs through the keypoint on the workable area")
            errors.append(f"{kp_id}: {reason}; no keyline was made from it. Choose another candidate "
                         "in the same valley, or add the valley to decisions.without_keypoint "
                         "(step 03), then rerun steps 03 and 04.")
            continue
        s0 = float(shared.project(P))
        s_low, s_high, ok_lower, ok_upper = valley_shape_bounds(shared, s0, smoothing_m)
        valley_shape = substring(shared, s_low, s_high)
        level = float(f_plan.z_xy(P.x, P.y))
        keyline_variants_geom = line_ident("keyline", r.valley_id)
        base = {"type_name": "keyline", "source_id": kp_id, "z_m": z_kp,
                "skew_pct": skew, "anchor_x": P.x, "anchor_y": P.y,
                "valley_id": str(r.valley_id), "excluded_reasons": excluded_reasons}
        lines.append(({**base, "id": keyline_variants_geom, "variant": "valley_shape",
                         "ends": [ok_lower, ok_upper]}, valley_shape, level, f_plan))
        lines.append(({**base, "id": f"{keyline_variants_geom}-C", "variant": "shared"}, shared, level, f_plan))
        # 3. crossings of the shared variant with the other main valley lines (T-28, T-29)
        for o in main_line:
            vid = o["id"]
            if vid == str(r.valley_id):
                continue
            for i, s in enumerate(_intersection_s(shared, o["geom"], f.cell / 2.0), start=1):
                q = shared.interpolate(s)
                dz = candidate_z(vid) - float(f.z_xy(q.x, q.y))
                intersections_list.append(({"id": f"{keyline_variants_geom}-C-{vid}" + (f"-{i}" if i > 1 else ""),
                                   "guideline_id": f"{keyline_variants_geom}-C", "valley_id": vid, "dz_m": dz,
                                   "keyline_position": (abs(dz) <= shared_tol
                                                          if math.isfinite(dz) else None)}, q))

    # 4a. Guidelines
    for guide_pt_id in sorted(map(str, d_guide_pt), key=_natural_key):
        P = guide_points[guide_pt_id].geometry
        complete = k.contour_through_point(f_plan, P.x, P.y)
        v = None if complete is None else _machine_piece(complete, workable, P, tolerance)
        if v is None:
            errors.append(f"{guide_pt_id}: no contour runs through the guide point on the workable area; "
                         "no guideline was made from it. Choose another guide point (step 03).")
            continue
        lines.append(({"id": line_ident("guideline", guide_pt_id), "type_name": "guideline",
                         "variant": "-", "source_id": guide_pt_id, "z_m": float(f.z_xy(P.x, P.y)),
                         "skew_pct": skew, "anchor_x": P.x, "anchor_y": P.y},
                        v, float(f_plan.z_xy(P.x, P.y)), f_plan))

    # 4b. below_ridge: the contour of the ridge's lowest point, clipped at the neighbouring
    # valleys. If the same line runs through the lowest points of two ridges (for example mirrored
    # ridges with equally high lower ends), one line is kept, that of the first ridge; the other
    # ridge ids go into the `merged_below_ridge` report field.
    all_the_valleys = [catchments_list for _, _, catchments_list in valleys]
    guidelines_axis_geom, merged = [], {}
    for r in sorted(ridge_df.itertuples(), key=lambda t: _natural_key(t.id)):
        m = k.sampling_step(f, r.geometry, f.cell)
        if not np.isfinite(m["z"]).any():
            continue
        i = int(np.nanargmin(m["z"]))
        P = Point(m["x"][i], m["y"][i])
        complete = k.contour_through_point(f, P.x, P.y)
        if complete is None:
            continue
        s0 = float(complete.project(P))
        trimmed = sorted({s for catchments_list in all_the_valleys for s in _intersection_s(complete, catchments_list, 0.0)})
        lower = max([s for s in trimmed if s < s0], default=0.0)
        upper = min([s for s in trimmed if s > s0], default=float(complete.length))
        v = _machine_piece(substring(complete, lower, upper), workable, P, float("inf"))
        if v is None:
            continue
        same = next((gid for gid, g in guidelines_axis_geom if g.hausdorff_distance(v) <= f.cell), None)
        if same is not None:
            merged.setdefault(same, []).append(str(r.id))
            continue
        guidelines_axis = line_ident("below_ridge", r.id)
        guidelines_axis_geom.append((guidelines_axis, v))
        lines.append(({"id": guidelines_axis, "type_name": "below_ridge", "variant": "-",
                         "source_id": str(r.id), "z_m": float(m["z"][i]),
                         "skew_pct": 0.0, "anchor_x": P.x, "anchor_y": P.y},
                        v, float(m["z"][i]), f))

    # Decision gate 2 (form): before writing, so a malformed decision does not rewrite the output.
    line_type = {recs["id"]: (recs["type_name"], recs["variant"]) for recs, _, _, _ in lines}
    missing = _check_decision(cfg, line_type, errors)

    # 5–6. Per-line measurement, simplification, contour check
    records_list, geoms_list, summary_lines = [], [], []
    for recs, v, level, ft in lines:
        P = Point(recs["anchor_x"], recs["anchor_y"])
        proposed = SUGGESTED[recs["type_name"]]
        predict = {dir_codes: k.predict_direction(f, v, dir_codes, valley_dist=vdist, step=step) for dir_codes in ("down", "up")}
        catchment_geom = _catchment(catchments, P, recs.get("valley_id"))
        own = v if catchment_geom is None else (_machine_piece(v, catchment_geom, P, float("inf")) or v)
        q = k.q90(f, own, win, step=step)
        d_estimate = p90_max / (q / 1000.0) if math.isfinite(q) and q > 0 else float("nan")
        R = k.curvature_radii(v)
        R = R[np.isfinite(R)]
        warn_mask = []
        for dir_codes in ("down", "up"):
            if proposed in (dir_codes, "both"):
                if predict[dir_codes]["reason"] is False:
                    warn_mask.append(f"{dir_codes}: water collects on the valley axis (M-E3, experiment 2)")
                elif predict[dir_codes]["reason"] is None:
                    warn_mask.append(f"{dir_codes}: no valley distance data, no prediction")
        output, deviation, t_used = simplify_line(ft, v, level, simplification, level_tol)
        records_list.append({code_k: recs[code_k] for code_k in ("id", "type_name", "variant", "source_id", "z_m",
                                                  "skew_pct", "anchor_x", "anchor_y")}
                        | {"length_m": output.length, "proposed_direction": proposed,
                           "predicted_down_ok": predict["down"]["reason"], "predicted_up_ok": predict["up"]["reason"],
                           "predicted_collect_point": _collector_text(predict), "q90_per_km": q,
                           "d_estimated_m": d_estimate, "min_R_m": float(R.min()) if R.size else float("nan"),
                           "warning": "; ".join(warn_mask), "stakeout_status": "plan"})
        geoms_list.append(output)
        summary_lines.append({**records_list[-1], "level_deviation_m": deviation,
                                  "simplification_m": t_used,
                                  "ends": recs.get("ends"),
                                  "d_below_row_spacing": bool(d_estimate < row_spacing),
                                  "in_excluded_area_m": (output.difference(workable).length
                                                         if recs.get("excluded_reasons") else 0.0)})

    k.write_gpkg(path_of.guidelines, "start_lines", records_list, geoms_list, k.value(cfg, "project.crs"))
    k.write_gpkg(path_of.guidelines, "shared_intersections", [m for m, _ in intersections_list],
              [g for _, g in intersections_list], k.value(cfg, "project.crs"))

    # Human-readable summary: keylines, guidelines and chosen lines in detail (the keys of
    # `guideline_directions`, so a chosen `below_ridge` too); the rest (mostly `below_ridge`)
    # get one summary line, the details are in the JSON report.
    d_dir = k.decision(cfg, "guideline_directions")
    decided_dir = {str(x) for x in d_dir} if isinstance(d_dir, dict) else set()
    detailed = [o for o in summary_lines
                 if o["type_name"] != "below_ridge" or o["id"] in decided_dir]
    detailed.sort(key=lambda o: (o["id"] not in decided_dir, _natural_key(o["id"])))
    detailed_ids = {o["id"] for o in detailed}
    the_rest = [o for o in summary_lines if o["id"] not in detailed_ids]
    for o in detailed:
        print_out(f"{o['id']} ({o['type_name']}, {o['variant']}, source {o['source_id']}): "
             f"z = {k.number(o['z_m'])} m, length {k.number(o['length_m'], 1)} m, "
             f"suggested direction: {o['proposed_direction']}; prediction down/up ok: "
             f"{o['predicted_down_ok']}/{o['predicted_up_ok']}; q90 = {k.number(o['q90_per_km'])} 1/km, "
             f"estimated block depth {k.number(o['d_estimated_m'], 1)} m; "
             f"min R = {k.number(o['min_R_m'], 1)} m; contour deviation "
             f"{k.number(o['level_deviation_m'], 3)} m")
        if o["ends"]:
            print_out(f"  valley shape ends: {o['ends'][0]}, {o['ends'][1]}")
        if o["warning"]:
            print_out(f"  WARNING: {o['warning']}")
    if the_rest:
        print_out(_summary_row(the_rest, report_path))
    for m, _ in sorted(intersections_list, key=lambda t: _natural_key(t[0]["id"])):
        print_out(f"{m['guideline_id']} × {m['valley_id']}: dz = {k.number(m['dz_m'])} m, "
             f"keyline position: {m['keyline_position']}")
    if merged:
        print_out("Merged below_ridge lines (one line runs through the lowest points of the ridges): "
             + "; ".join(f"{gid} ← {', '.join(t)}"
                         for gid, t in sorted(merged.items(), key=lambda t: _natural_key(t[0]))) + ".")

    # The measurable conditions (decision gate 2 ran before writing). The contour condition
    # applies to chosen lines only; for the others it is information.
    decided = k.decided_guideline_ids(cfg, line_type) if not missing else set()
    bad_level = [o["id"] for o in summary_lines
                   if o["id"] in decided and not (o["level_deviation_m"] <= level_tol)]
    bad_not_decided = [o["id"] for o in summary_lines
                         if o["id"] not in decided and not (o["level_deviation_m"] <= level_tol)]
    summary = {"lines": summary_lines, "merged_below_ridge": merged,
                 "shared_intersections": [m for m, _ in sorted(intersections_list, key=lambda t: _natural_key(t[0]["id"]))],
                 "left_out": errors, "contour_tol_m": level_tol,
                 "contour_bad": bad_level,
                 "contour_bad_not_decided": bad_not_decided,
                 "decided_lines": sorted(decided, key=_natural_key)}
    warning = []
    small = [o for o in summary_lines if o["d_below_row_spacing"]]
    if small:
        named = detailed_ids
        named_ones = sorted((o["id"] for o in small if o["id"] in named), key=_natural_key)
        rest_count = sum(1 for o in small if o["id"] not in named)
        parts_list = ([", ".join(named_ones)] if named_ones else []) \
            + ([f"{rest_count} more lines (details: {report_path}, `d_below_row_spacing`)"]
               if rest_count else [])
        warning.append(
            f"estimated block depth is smaller than the row spacing ({k.number(row_spacing, 1)} m) on "
            f"{len(small)} of {len(summary_lines)} lines: {'; '.join(parts_list)}. In curved mode probably "
            "not even one offset fits on these (experiment 6).")
    for recs, _, _, _ in lines:
        if recs["type_name"] == "keyline" and recs["excluded_reasons"] and recs["variant"] == "shared":
            lengths = {o["id"]: o["in_excluded_area_m"] for o in summary_lines
                       if o["id"] in (recs["id"], recs["id"][:-2])}
            warning.append(
                f"keypoint {recs['source_id']} is in an excluded area "
                f"({', '.join(recs['excluded_reasons'])}); step 03 keeps it as a keypoint "
                "(`in_excluded_strip` or decisions.keypoint_in_excluded_area), so the keyline "
                "starts from the keypoint and also runs through the excluded area: "
                + ", ".join(f"{i} {k.number(h, 1)} m" for i, h in sorted(lengths.items(),
                                                                      key=lambda t: _natural_key(t[0])))
                + ". Rows (steps 05–07) still do not enter the excluded area.")
    if bad_not_decided:
        warning.append(
            f"contour deviation of lines not chosen > {k.number(level_tol)} m (information only, "
            f"does not change the code): {', '.join(sorted(bad_not_decided, key=_natural_key))}.")
    failed = list(errors) + [
        f"{i}: contour deviation {k.number(next(o['level_deviation_m'] for o in summary_lines if o['id'] == i), 3)} m "
        f"> guidelines.contour_tol_m = {k.number(level_tol)} m (M-E1); even the raw contour is "
        "outside the tolerance: inspect the line in QGIS (gap, flat patch)"
        for i in bad_level]
    if missing:
        kv_base = sorted((i for i, (t, v) in line_type.items()
                          if t == "keyline" and v == "valley_shape"), key=_natural_key)
        todo = ("Decide about the guidelines (references/steps.md): "
                  + ", ".join(f"decisions.{h}" for h in missing) + ". Options: "
                  "keyline_length = \"valley_shape\" or \"shared\" (dz values above), "
                  "also per keyline; guideline_directions = { <line_id> = \"down\" | \"up\" | "
                  "\"both\" }, for a keyline use the id of the chosen variant. Add to the "
                  "[decisions] table (this shows the form; the project owner makes the choice):")
        if kv_base:
            todo += ("\n  keyline_length = { value = { "
                       + ", ".join(f"{i} = \"shared\"" for i in kv_base)
                       + f" }}, decision = \"{_log(cfg, 'keyline')}\" }}")
        example = ([f"{i}-C = \"both\"" for i in kv_base[:2]]
                 + [f"{r['id']} = \"{r['proposed_direction']}\"" for r in records_list
                    if r["type_name"] == "guideline"][:1])
        if example:
            todo += ("\n  guideline_directions = { value = { " + ", ".join(example)
                       + f" }}, decision = \"{_log(cfg, 'keyline')}\" }}")
        status(k.CODE_DECISION_NEEDED, summary, ", ".join(missing))
        return _closing(k.CODE_DECISION_NEEDED, warning, failed, [todo])
    code = k.CODE_CONDITION_FAILED if failed else k.CODE_DONE
    status(code, summary, None)
    print_out(f"Done: {len(records_list)} guidelines ({len(decided)} chosen), {len(intersections_list)} shared "
         f"crossings ({path_of.guidelines}).")
    return _closing(code, warning, failed, [])


if __name__ == "__main__":
    raise SystemExit(main())
