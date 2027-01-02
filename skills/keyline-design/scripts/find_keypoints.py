"""Step 03: keypoint candidates from the long profiles of the valley lines (`references/steps.md`).

For every main valley line (`valley_main_lines` from step 02; from the valley head to the outlet,
whatever its Strahler order), measured candidates are produced from the valley head downward:
C (inflection, the steepest gradient; for comparison only, not a keypoint), A (local minima of the
gradient ratio), B (the first contour strip where the contour spacing in the valley stays equal to
or larger than that on the ridge). If a valley has no A or B, or its head lies outside the
boundary, guide point candidates are produced too. The project owner chooses
(`decisions.keypoints`, `decisions.guide_points`); the script does not choose. There is no source
threshold for a keypoint, so every candidate comes with its measured numbers and flags
(`confluence`, T-19; `at_mouth`; `on_workable_area`; `in_excluded_strip`).
`decisions.without_keypoint` lists the valleys that get no keypoint of their own.

Input: `R/work-dem.tif`, `R/flow-accumulation.tif` (for contributing areas, guide points and the
extension to the valley head); `K/landform.gpkg` (`valley_main_lines`, `valley_confluences`: the profile
and the confluences; if missing, they are built from the segments of `valley_lines`;
`valley_lines`: used to find the nose of a contour; `ridge_lines`; `catchments`, `workable_area`
and `excluded_areas` are optional, the last one serves the `in_excluded_strip` flag through its
`secondary_valley` reason); `project.boundary`; keys: `keypoint.*`; decisions: `keypoints`,
`without_keypoint`, `guide_points`, `keypoint_in_excluded_area` (optional, default []).
Output: `K/keypoint.gpkg` (`keypoint_candidates`, `guide_point_candidates`, `valley_profiles`),
the report `03-keypoints.json`, the `03-keypoints` entry of the status file.
Exit code: 1 = bad input (missing file or layer, wrong CRS, invalid `keypoint.*` value) or a
malformed decision (several keypoints in one valley, unknown valley in `without_keypoint`, the same
valley in both lists, `keypoint_in_excluded_area` not a list or naming an unknown candidate);
3 = decision needed; 0 = every valley with an A or B candidate is covered (keypoint,
`without_keypoint` or guide point) and there is at least one keypoint or guide point. The to-dos
are printed in one place at the end of the output, with an example.

Run from the project root:
  bash <skill>/scripts/run.sh find_keypoints --config <project file>

Algorithm:
  1. Long profile of each main valley line from the valley head (the higher end) downward, every
     `keypoint.profile_step_m`, with bilinear z on the working DEM. The step 02 valley line starts
     at the valley threshold, while the valley head (T-8) and the keypoint are often higher, so
     the profile is extended upward from the top of the line along the flow accumulation raster
     (`trace_valley_head`): always the neighbour with the largest catchment that is smaller than
     the current one, not lower, at most 45 degrees off the travel direction, while the catchment
     is at least `keypoint.valley_head_min_flow_acc_m2`.
  2. C: the steepest point above the last crossing of the boundary. Gradient = central difference
     of the profile (np.gradient), then a 10 m moving average. This also goes into
     `valley_profiles.gradient_pct`. Flags for every candidate (`candidate_flags`): `confluence`
     (at most `keypoint.confluence_dist_m` from a confluence), `at_mouth` (at most
     `keypoint.mouth_dist_m` from the end of the valley: the last boundary crossing, or the lower
     end of the profile, which is the outlet or, for a valley that joins another, the confluence
     point), `on_workable_area`, `in_excluded_strip` (inside the `secondary_valley` strip of
     `excluded_areas`; the candidate still counts as workable and can be chosen).
  3. A: r(s) = gradient(s ... s + L) / gradient(s - L ... s), the gradient of the length L below
     over that of the length above (L = `keypoint.gradient_window_m`, full windows only). A
     candidate is a local minimum below C with r < 1; of the close minima within L from one
     flattening, only one is kept: a significant one before any other (so a flattening within the
     roughness never hides a significant one next to it), and among equals the smaller r.
     Significant flattening:
     r <= `keypoint.a_significant_r_max` and a drop in gradient (above minus below, `drop_pct`) of
     at least the noise floor (`noise_floor_pct`): on a gentle floor a low ratio can be noise
     alone (experiment 8). The floor is `keypoint.a_noise_sigmas` standard errors of the drop,
     with the height noise estimated from the profile itself: the robust spread (MAD) of the
     residual of a local quadratic fit over a window of about L, corrected for the noise the fit
     absorbs; 0 turns the floor off. Every record carries `drop_pct`, `noise_floor_pct` and
     `significant`. Rank (`rank` field, A1, A2, ...): the significant candidates first, in order
     downward from the valley head (T-17: the first significant flattening is the keypoint, the
     ones below do not override it), then the others in the same way (noted in `remark`: a minor
     flattening, or one within the roughness of the profile); r is only a secondary sort key. r is
     kept in `ratio_r`.
  4. Strips for every contour interval in `keypoint.contour_intervals_m` (levels are whole
     multiples of the interval). Per strip (upper and lower level):
       - valley spacing: arc length on the profile between the first crossings of the two levels;
         the upstream direction of the valley is the chord of the stretch around both crossings,
         10 m longer at each end;
       - ridge point: on the lower contour of the strip (the piece through the valley line
         crossing), the nearest ridge line crossing in each direction, if the contour crosses a
         ridge line before the next valley line; otherwise the nose of the contour: the point
         reaching farthest down the valley's fall direction (where it turns back on the ridge);
       - ridge spacing: arc length along the ridge line between the two levels; if it cannot be
         measured there, or the ridge point is a nose, the distance from the ridge point to the
         upper level along a ray parallel to the upstream direction of the valley;
       - shoulder: on the contour, at `keypoint.shoulder_fraction` of the arc length between the
         valley point and the ridge point; shoulder spacing: distance from the shoulder point to
         the upper level along a ray parallel to the upstream direction of the valley (the
         gradient of the slope that runs alongside the valley floor, in the same strip);
       - R_ridge = valley spacing / mean of the two ridge spacings, R_shoulder likewise with the
         two shoulders.
  5. B: the first strip from the valley head where R_ridge >= 1, stays >= 1 in the next
     `keypoint.b_sustained_strips` - 1 measured strips too, after some earlier strip had
     R_ridge < 1 (T-8: the valley is steeper below its head; T-12, T-14: it is flatter below the
     keypoint and stays so). Its place is where the upper level of that strip crosses the valley
     line: the contour separating the last steeper strip from the first flatter one. The 1 m
     interval gives the `V<n>-B` candidate; B for the other intervals and the crossing by
     R_shoulder go into `remark` and the report.
  6. Strength (of the A1 and B candidates of a valley): `strong` if |z(A1) - z(B)| <= 1 m,
     otherwise `weak`; `-` if one is missing. If A or B lies above C, `remark` says so. The R
     values of A and C are those of the 1 m strip containing them.
  7. T-11: with the valleys in order of decreasing head elevation (closest to the main ridge
     first), the elevation of the chosen candidate (without a decision A1, else B) must not rise.
     A deviation only goes into the report and the output; the valleys in
     `decisions.without_keypoint` are left out (they have no chosen keypoint).
  8. Guide points, if there is no main valley line, a valley has no A or B, or a valley head is
     outside the boundary or within one cell of it. The outer rings of the boundary are sampled
     once per cell (at segment midpoints); an entry point is where the ground falls inward (lower
     2 cells in). `lowest`: the lowest of the entry points in the upper third of the boundary
     (z >= zmin + 2/3 * range); `flow_acc`: the entry cell with the largest flow accumulation. On
     a tie, the middle point in boundary order. Both are moved to the nearest point of the
     boundary offset inward by `keypoint.guide_point_inward_m`. A guide point (`GP<n>`) can only
     be in the upper third of the boundary (T-35: the entry point of outside runoff, usually the
     lowest point of the topmost boundary fence). If the largest runoff enters below the upper
     third (for example from the side, mid-slope), it is not a guide point but a separate
     candidate type in the same layer: id `RE<n>`, `method` = `runoff_entry`
     (`decisions.guide_points` may choose it, but the report does not count it as a guide point).
  9. Decision gate: 0 if every main line with an A or B candidate is covered (a candidate in
     `decisions.keypoints`, the `decisions.without_keypoint` list or `decisions.guide_points`)
     and there is a keypoint or guide point; 1 for a malformed decision; otherwise 3.

Assumptions and limits:
  - The profile follows the main valley line, not the Strahler order, which depends on the
    threshold (H-31). The main line takes the larger branch at a confluence; tributaries are
    separate main lines (step 02). A candidate id carries that of its main line (`V<n>-A1`).
  - C can only lie above the last boundary crossing, so that an outside ditch bank does not push
    the candidates out.
  - A valley without candidates needs no decision; a valley with candidates can also be covered by
    `without_keypoint` (T-28, T-31), without a guide point.
  - Shoulder spacing is not measured as dz / |grad z| at the shoulder: there |grad z| is the cross
    fall of the valley side, so R_shoulder would reach 1 already in the steep valley head. The
    source compares the fall of the valley floor with that of the shoulder beside it in the same
    strip, that is, going in the valley direction. On a ridge line this is the spacing along the
    ridge; the shoulder is the same measurement between valley and ridge.
  - Where B lies within its strip is not given by the source; the upper level crossing is used.
    The first R >= 1 strip only counts after an earlier R < 1 strip and if it holds for
    `b_sustained_strips` strips (above the valley head and in noise R swings around 1).
  - The profile is extended to the valley head (item 1) because the step 02 valley line starts at
    the valley threshold, which can be so close above the keypoint that the upper window of A and
    the strips of B would not fit.
  - The step 02 ridge lines start at the ridge threshold and often end below them above the level
    of the keypoint, hence the contour nose (item 4).
  - Differences between the B elevations of the contour intervals do not change the strength; the
    three elevations and their range are in the report.
  - The `catchments` layer is optional: if present, the share of the valley catchment inside the
    boundary goes into the report (T-7: truncated profile).
  - The excluded strip (`secondary_valley_exclusion` of step 02) does not make a candidate
    unworkable. The keypoint lies on the valley axis and the strip exclusion concerns the rows;
    the candidate gets `in_excluded_strip` = 1.
  - A candidate inside the boundary listed in `decisions.keypoint_in_excluded_area` counts as
    workable whatever the exclusion reason (`on_workable_area` true, with a remark); step 04
    draws the keyline from the keypoint. It affects the listed candidates only.
  - For a valley that joins another, the mouth is also the end of the valley (the confluence).
  - The T-11 order uses valley head elevation, because step 02 does not identify the main ridge.
"""
import math
import sys

import numpy as np
import shapely
from shapely.geometry import LineString, Point
from shapely.ops import nearest_points
from scipy.signal import savgol_coeffs, savgol_filter

import analyse_landform as lmod
import common as k

STEP = "03-keypoints"
SMOOTHING_M = 10.0          # moving average of the profile gradient
STRONG_TOL_M = 1.0        # |z(A1) - z(B)| limit for the 'strong' mark
B_CONTOUR_INTERVAL = 1.0          # the contour interval that gives the V<n>-B candidate
ENTRY_GRADIENT = 1e-4        # threshold for 'falls inward' (ratio)
RADIUS_MAX_M = 300.0       # longest ray spacing (shoulder, divide)
RADIUS_STEP_M = 0.5       # sampling step along the ray
TRACE_DIRECTION_COUNT = 5         # travel direction of the trace to the valley head: this many last steps
TRACE_COS_MIN = 0.70       # a step may deviate at most 45 degrees from the travel direction
TRACE_START_DIRECTION_M = 5.0  # chord length giving the direction of the top of the valley line
DIRECTION_EXTENSION_M = 10.0     # the fall-direction chord extends this far past the strip on both ends
VALLEY_OWN_M = 5.0       # a contour crossing of a valley within this distance is its own valley
DECISION_EXCLUDED = "keypoint_in_excluded_area"   # keypoints that stay in an excluded area


# --- Input ------------------------------------------------------------------------------------

def _surface(cfg, path_of, title):
    if not path_of.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: {title}: file does not exist: {path_of}")
    f = k.Surface.open_raster(path_of)
    k.check_crs(cfg, f.crs, title)
    return f


def _layer(cfg, path_of, layer_name, mandatory=True):
    if layer_name not in k.gpkg_layers(path_of):
        if mandatory:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: missing layer {path_of}|{layer_name}.")
        return None
    df = k.read_gpkg(path_of, layer_name)
    k.check_crs(cfg, df.crs, f"{path_of}|{layer_name}")
    return df


def _parameters(cfg):
    try:
        p = {"step": float(k.value(cfg, "keypoint.profile_step_m")),
             "L": float(k.value(cfg, "keypoint.gradient_window_m")),
             "r_max": float(k.value(cfg, "keypoint.a_significant_r_max")),
             "noise_sigmas": float(k.value(cfg, "keypoint.a_noise_sigmas")),
             "contour_intervals": sorted(float(h) for h in k.value(cfg, "keypoint.contour_intervals_m")),
             "shoulder": float(k.value(cfg, "keypoint.shoulder_fraction")),
             "inward": float(k.value(cfg, "keypoint.guide_point_inward_m")),
             "comparison_base": float(k.value(cfg, "keypoint.comparison_gradient_ratio")),
             "valley_head_acc": float(k.value(cfg, "keypoint.valley_head_min_flow_acc_m2")),
             "b_sustained": k.value(cfg, "keypoint.b_sustained_strips"),
             "confluence_dist": float(k.value(cfg, "keypoint.confluence_dist_m")),
             "mouth_dist": float(k.value(cfg, "keypoint.mouth_dist_m"))}
    except (TypeError, ValueError) as e:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: invalid keypoint.* value: {e}")
    bad = [n for n, v in (("profile_step_m", p["step"]), ("gradient_window_m", p["L"]),
                            ("guide_point_inward_m", p["inward"]),
                            ("a_significant_r_max", p["r_max"]))
             if not (math.isfinite(v) and v > 0)]
    if not p["contour_intervals"] or any(not (math.isfinite(h) and h > 0) for h in p["contour_intervals"]):
        bad.append("contour_intervals_m")
    if not (math.isfinite(p["shoulder"]) and 0 < p["shoulder"] < 1):
        bad.append("shoulder_fraction")
    if not (math.isfinite(p["valley_head_acc"]) and p["valley_head_acc"] >= 0):
        bad.append("valley_head_min_flow_acc_m2")
    for title, key_of in (("noise_sigmas", "a_noise_sigmas"), ("confluence_dist", "confluence_dist_m"),
                          ("mouth_dist", "mouth_dist_m")):
        if not (math.isfinite(p[title]) and p[title] >= 0):
            bad.append(key_of)
    if isinstance(p["b_sustained"], bool) or not isinstance(p["b_sustained"], int) \
            or p["b_sustained"] < 1:
        bad.append("b_sustained_strips")
    if bad:
        k.exit_with(k.CODE_BAD_INPUT,
                "Error: invalid value: " + ", ".join(f"keypoint.{n}" for n in bad))
    return p


# --- Long profile -----------------------------------------------------------------------------

def trace_valley_head(f, flow_acc, x, y, direction, min_acc):
    """Cell centres traced upward from the top of a valley line to the valley head (T-8).

    The step 02 valley line starts where the catchment reaches the valley threshold; the valley
    head and the keypoint are often higher. At each step, of the 8 neighbours the next cell is the
    one with the largest catchment that is smaller than the current one, is not lower, and is at
    most 45 degrees off the travel direction (up the valley floor, not sideways along the
    contour); on a tie, the smaller flat index. The travel direction starts as `direction` (that
    of the upper end of the valley line, pointing up), then is the sum of the last
    `TRACE_DIRECTION_COUNT` steps. Stops if there is no such neighbour or the catchment would fall
    below `min_acc`.
    Returns [(x, y), ...] going up, without the start cell; empty if the grid of the flow
    accumulation raster differs from that of the working DEM.
    """
    acc = flow_acc.z
    if acc.shape != f.z.shape or not flow_acc.transform.almost_equals(f.transform) \
            or direction is None:
        return []
    H, W = acc.shape
    r, c = (int(round(float(v))) for v in f.pixel(x, y))
    if not (0 <= r < H and 0 <= c < W) or not np.isfinite(acc[r, c]):
        return []
    # Grid direction (column, row) to world direction: x = column, y = -row (north-up grid).
    steps = [direction]
    output, seen = [], {(r, c)}
    while True:
        hx = sum(v[0] for v in steps[-TRACE_DIRECTION_COUNT:])
        hy = sum(v[1] for v in steps[-TRACE_DIRECTION_COUNT:])
        h = _unit_vector(hx, hy)
        best_one = None
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                rr, cc = r + dr, c + dc
                if (dr == 0 and dc == 0) or not (0 <= rr < H and 0 <= cc < W) \
                        or (rr, cc) in seen:
                    continue
                v = _unit_vector(dc, -dr)
                if h is not None and v[0] * h[0] + v[1] * h[1] < TRACE_COS_MIN:
                    continue
                a_n, z_n = acc[rr, cc], f.z[rr, cc]
                if not (np.isfinite(a_n) and np.isfinite(z_n)) or a_n >= acc[r, c] \
                        or z_n < f.z[r, c] or a_n < min_acc:
                    continue
                key_of = (-float(a_n), rr * W + cc)
                if best_one is None or key_of < best_one[0]:
                    best_one = (key_of, rr, cc, v)
        if best_one is None:
            return output
        _, r, c, v = best_one
        seen.add((r, c))
        steps.append(v)
        output.append((f.transform.c + (c + 0.5) * f.transform.a,
                   f.transform.f + (r + 0.5) * f.transform.e))


def cross_section(f, line, step, flow_acc=None, min_acc=math.inf):
    """Long profile of a valley line from the valley head (the higher end) downward.

    With `flow_acc`, the upper end of the line is extended to the valley head by
    `trace_valley_head`. Returns dict(s, x, y, z, gradient, line, extension_m) over the samples
    with a finite elevation; gradient is a ratio (positive downhill), smoothed with a moving
    average. With fewer than 3 finite samples, keep the stations but return no gradient.
    """
    m = k.sampling_step(f, line, step)
    if np.isfinite(m["z"][-1]) and np.isfinite(m["z"][0]) and m["z"][-1] > m["z"][0]:
        line = line.reverse()
    extension = 0.0
    if flow_acc is not None and math.isfinite(min_acc):
        x0, y0 = line.coords[0]
        q = line.interpolate(min(TRACE_START_DIRECTION_M, line.length))
        trace_path = trace_valley_head(f, flow_acc, x0, y0, _unit_vector(x0 - q.x, y0 - q.y), min_acc)
        if trace_path:
            new = LineString(trace_path[::-1] + list(line.coords))
            extension = new.length - line.length
            line = new
    m = k.sampling_step(f, line, step)
    reason = np.isfinite(m["z"])
    s, z = m["s"][reason], m["z"][reason]
    gradient = None
    if len(s) >= 3:
        step_map = float(np.median(np.diff(s)))
        win = max(int(round(SMOOTHING_M / step_map)), 1)
        gradient = k._moving_mean(np.gradient(-z, s), win)
    return {"s": s, "x": m["x"][reason], "y": m["y"][reason], "z": z, "gradient": gradient, "line": line,
            "extension_m": extension, "missing_heights": not reason.all(),
            "internal_gap": bool((np.diff(np.flatnonzero(reason)) > 1).any())}


def z_s(sz, s):
    return float(np.interp(s, sz["s"], sz["z"]))


def _full_windows(sz, s, L):
    """Both windows fit at the given station or array of stations."""
    return (s - L >= sz["s"][0] - 1e-9) & (s + L <= sz["s"][-1] + 1e-9)


def window_gradients(sz, s, L):
    """Gradient of the length L above and below the point (ratios), and r = below / above.
    NaN if a window is truncated."""
    if not _full_windows(sz, s, L):
        return math.nan, math.nan, math.nan
    above = (z_s(sz, s - L) - z_s(sz, s)) / L
    below_down = (z_s(sz, s) - z_s(sz, s + L)) / L
    return above, below_down, (below_down / above if above > 0 else math.nan)


def noise_floor(sz, L, n_sigmas):
    """The smallest drop in gradient (above minus below, a ratio) that stands out from the noise of
    the profile: `n_sigmas` standard errors of the drop. The drop is (z(s - L) - 2 z(s) + z(s + L))
    / L, so with independent height noise sigma_z its standard error is sqrt(6) sigma_z / L.
    sigma_z is the robust standard deviation (1.4826 MAD) of the residual of z against a local
    quadratic fit over a window of about L, divided by sqrt(1 - h), where h is the share of a
    height's own noise that the fit absorbs. 0 if `n_sigmas` is 0 or the profile is too short for
    the fit."""
    z = sz["z"]
    half = min(int(round(L / float(np.median(np.diff(sz["s"]))) / 2)), (len(z) - 1) // 2)
    if n_sigmas == 0 or half < 2:
        return 0.0
    n = 2 * half + 1
    residual = (z - savgol_filter(z, n, 2))[half:len(z) - half]   # full windows only
    spread = 1.4826 * float(np.median(np.abs(residual - np.median(residual))))
    sigma_z = spread / math.sqrt(1 - float(savgol_coeffs(n, 2)[half]))
    return n_sigmas * math.sqrt(6) * sigma_z / L


def is_significant(sz, s, L, r_max, floor):
    """True if the flattening at s is significant: r <= r_max and the drop in gradient is at least
    `floor` (`noise_floor`). False where a window is truncated."""
    above, below_down, r = window_gradients(sz, s, L)
    return bool(r <= r_max and above - below_down >= floor)


def a_candidates(sz, s_c, L, r_max=1.0, floor=0.0):
    """Local minima of r(s) below C, r < 1. Of the minima within L of each other only one is a
    candidate (the two windows of length L overlap, and noise would make several close minima out
    of one flattening): a significant one (`is_significant`: r <= r_max and a drop of at least
    `floor`) before any other, so a flattening within the roughness never hides a significant one
    next to it; among equals the smaller r. Order (T-17): the significant ones first, downward from
    the valley head (increasing s), then the rest likewise; r is the secondary key. Every candidate
    is returned. Returns [(r, s)]."""
    r = np.array([window_gradients(sz, s, L)[2] for s in sz["s"]])
    minima = []
    for i in range(1, len(r) - 1):
        if not (np.isfinite(r[i]) and np.isfinite(r[i - 1]) and np.isfinite(r[i + 1])):
            continue
        if sz["s"][i] > s_c and r[i] < 1 and r[i] < r[i - 1] and r[i] <= r[i + 1]:
            minima.append((float(r[i]), float(sz["s"][i])))
    insignificant = {ss: not is_significant(sz, ss, L, r_max, floor) for _, ss in minima}
    output = []
    for rr, ss in sorted(minima, key=lambda x: (insignificant[x[1]], x)):
        if all(abs(ss - s2) >= L for _, s2 in output):
            output.append((rr, ss))
    return sorted(output, key=lambda x: (insignificant[x[1]], x[1], x[0]))


def check_windows(sz, s_c, p, usable):
    """First usable significant break on this same line with shorter and longer windows."""
    if sz["internal_gap"]:
        return None  # Do not claim agreement across an interpolation through missing samples.
    results = []
    for L in (0.8 * p["L"], 1.2 * p["L"]):
        floor = noise_floor(sz, L, p["noise_sigmas"])
        choices = a_candidates(sz, s_c, L, p["r_max"], floor)
        # The measured profile may extend beyond the field. Keep the configured mouth
        # exclusion in usable() and extend it when the trial window is longer.
        station = next((s for _, s in choices if sz["s_mouth"] is not None and s < sz["s_mouth"] - L
                        and is_significant(sz, s, L, p["r_max"], floor) and usable(s)), None)
        results.append({"window_m": L, "s_m": station})
    return results


def local_drop(sz, station, s_c, L, r_max, floor, usable):
    """Largest fitted drop near a significant A, for a field comparison only."""
    if sz["internal_gap"] or sz["s_mouth"] is None:
        return None
    s, z = sz["s"], sz["z"]

    def fall(i, j):
        # Positive downhill. Centre the samples to keep the fit independent of the datum.
        x, y = s[i:j], z[i:j]
        q = x - x.mean()
        return -float(q @ (y - y.mean()) / (q @ q))

    options = []
    # Two A points must be at least L apart. Stay within half that distance of this one.
    for i in range(s.searchsorted(station - L / 2), s.searchsorted(station + L / 2, "right")):
        x = float(s[i])
        if not (s_c < x < sz["s_mouth"] - L and is_significant(sz, x, L, r_max, floor)):
            continue
        lo, hi = s.searchsorted(x - L - 1e-9), s.searchsorted(x + L + 1e-9, "right")
        if i - lo < 2 or hi - i < 3:  # at least three measured heights per fit, including x
            continue
        above, below = fall(lo, i + 1), fall(i, hi)
        if above > 0 and above > below:
            options.append((above - below, -abs(x - station), -x, above, below))
    for _, _, neg_s, above, below in sorted(options, reverse=True):
        if usable(-neg_s):
            return dict(s_m=-neg_s, window_m=L, above_pct=100 * above, below_pct=100 * below)
    return None


def cut_through(sz, level):
    """First s where the profile drops to the level or below (from the valley head); else None."""
    z = sz["z"]
    if z[0] <= level:
        return float(sz["s"][0]) if z[0] == level else None
    idx = np.nonzero(z <= level)[0]
    if idx.size == 0:
        return None
    i = int(idx[0])
    t = (z[i - 1] - level) / (z[i - 1] - z[i])
    return float(sz["s"][i - 1] + t * (sz["s"][i] - sz["s"][i - 1]))


def _contour_cuts(s, z, level):
    d = z - level
    output = []
    for i in range(len(d) - 1):
        if d[i] == 0:
            output.append(float(s[i]))
        elif d[i] * d[i + 1] < 0:
            output.append(float(s[i] + d[i] / (d[i] - d[i + 1]) * (s[i + 1] - s[i])))
    if len(d) and d[-1] == 0:
        output.append(float(s[-1]))
    return output


# --- Strips and R --------------------------------------------------------------------------------

class Contours:
    """Per-level cache of the `common.contours` result."""

    def __init__(self, f):
        self.f = f
        self.stash = {}

    def through_point(self, level, x, y):
        if level not in self.stash:
            self.stash[level] = k.contours(self.f, level)
        p = Point(x, y)
        candidate = [(v.distance(p), i, v) for i, v in enumerate(self.stash[level])]
        candidate = [j for j in candidate if j[0] <= 2 * self.f.cell + 1e-9]
        return min(candidate, key=lambda j: (j[0], j[1]))[2] if candidate else None


def _intersections(section_tool, s0, lines):
    """Nearest crossing of the lines on the contour, in both directions from s0.
    Returns {"forward": (d, line_index, Point) | None, "backward": ...}; d is arc length (m)."""
    Lc = section_tool.length
    closed = section_tool.is_closed
    output = {"forward": None, "backward": None}
    for gi, g in enumerate(lines):
        intersect_it = section_tool.intersection(g)
        if intersect_it.is_empty:
            continue
        for x, y in shapely.get_coordinates(intersect_it):
            sc = section_tool.project(Point(x, y))
            if closed:
                candidates = (("forward", (sc - s0) % Lc), ("backward", (s0 - sc) % Lc))
            else:
                candidates = (("forward", sc - s0), ("backward", s0 - sc))
            for direction, d in candidates:
                if d > 1e-6 and (output[direction] is None or (d, gi) < output[direction][:2]):
                    output[direction] = (float(d), gi, Point(x, y))
    return output


def _ridge_spacing(ridge_section, point_item, lower, upper):
    """Arc length along the ridge line between the lower and upper level, using the crossings
    nearest to the intersection. ridge_section: (ridge line, s, z)."""
    g, s, z = ridge_section
    sr = g.project(point_item)
    lo = _contour_cuts(s, z, lower)
    hi = _contour_cuts(s, z, upper)
    if not lo or not hi:
        return math.nan
    s_lo = min(lo, key=lambda v: (abs(v - sr), v))
    s_hi = min(hi, key=lambda v: (abs(v - s_lo), v))
    return abs(s_hi - s_lo)


def spacing_radius(f, q, u, target_z, max_length=RADIUS_MAX_M, step=RADIUS_STEP_M):
    """Horizontal distance from q along the ray in direction u until `target_z` is first reached (m).
    NaN if the ray does not reach it within `max_length` or leaves the data first."""
    if u is None:
        return math.nan
    t = np.arange(0.0, max_length + step / 2, step)
    z = f.z_xy(q.x + t * u[0], q.y + t * u[1])
    bad = ~np.isfinite(z)
    above = np.nonzero(z >= target_z)[0]
    if above.size == 0:
        return math.nan
    i = int(above[0])
    if bad[:i + 1].any():
        return math.nan
    if i == 0:
        return 0.0
    return float(t[i - 1] + (target_z - z[i - 1]) / (z[i] - z[i - 1]) * step)


def _unit_vector(dx, dy):
    n = math.hypot(dx, dy)
    return None if n < 1e-9 else (dx / n, dy / n)


def _mean(v):
    v = [x for x in v if math.isfinite(x)]
    return float(np.mean(v)) if v else math.nan


def _in_direction(section_tool, s0, direction, d):
    """Point of the contour at arc length d from s0 in the given direction (wraps on a ring)."""
    sq = s0 + d if direction == "forward" else s0 - d
    return section_tool.interpolate(sq % section_tool.length if section_tool.is_closed else sq)


def _dist_forward(section_tool, s0, lines, min_d):
    """Arc length to the nearest crossing with the lines per direction, farther than `min_d`."""
    output = {"forward": math.inf, "backward": math.inf}
    Lc = section_tool.length
    for g in lines:
        intersect_it = section_tool.intersection(g)
        if intersect_it.is_empty:
            continue
        for x, y in shapely.get_coordinates(intersect_it):
            sc = section_tool.project(Point(x, y))
            d_e, d_h = ((sc - s0) % Lc, (s0 - sc) % Lc) if section_tool.is_closed else (sc - s0, s0 - sc)
            for direction, d in (("forward", d_e), ("backward", d_h)):
                if d > min_d and d < output[direction]:
                    output[direction] = float(d)
    return output


def contour_nose(section_tool, s0, direction, d_end, p, u_valley, step):
    """Position of the ridge on the contour when it crosses no ridge line before the next valley:
    the point where the contour reaches farthest down the valley's fall direction (the nose of
    the ridge, where the contour turns back). Returns (d, Point), or None if the farthest point
    is the end of the examined stretch (no turn back)."""
    d = np.arange(step, d_end, step)
    if d.size < 3:
        return None
    pts = [_in_direction(section_tool, s0, direction, x) for x in d]
    xy = np.array([(q.x, q.y) for q in pts])
    crs_label = (xy[:, 0] - p.x) * u_valley[0] + (xy[:, 1] - p.y) * u_valley[1]
    i = int(np.argmin(crs_label))
    if i >= len(d) - 2 or crs_label[i] >= 0:
        return None
    return float(d[i]), pts[i]


def strips(f, sz, h, ridges, ridge_cross_sections, section_cache, shoulder_fraction, valleys=()):
    """Contour strips of the profile at interval h, with measured spacings and R (list, from the
    valley head).

    Per strip (upper and lower level): the valley spacing on the profile; the fall direction of
    the valley is the chord of the profile stretch around the two crossings, longer by
    `DIRECTION_EXTENSION_M` at each end. On the lower contour, the ridge point in each direction
    from the valley line crossing: the nearest ridge line crossing if it comes before the next
    valley, otherwise the contour nose (`contour_nose`). Ridge spacing is the arc length along
    the ridge line between the two levels; if it cannot be measured, or the ridge point is a
    nose, it runs from the ridge point to the upper level along a ray parallel to the upstream
    direction of the valley (`spacing_radius`). Shoulder: on the contour at `shoulder_fraction`
    of the arc length from valley point to ridge point; its spacing is measured the same way.
    """
    z0, zmin = float(sz["z"][0]), float(np.min(sz["z"]))
    levels = [round(i * h, 6) for i in range(math.floor(z0 / h + 1e-9),
                                               math.ceil(zmin / h - 1e-9) - 1, -1)]
    s_end = float(sz["s"][-1])
    output = []
    for upper, lower in zip(levels[:-1], levels[1:]):
        s_hi, s_lo = cut_through(sz, upper), cut_through(sz, lower)
        if s_hi is None or s_lo is None:
            continue
        strip_zone = {"upper_m": upper, "lower_m": lower, "s_upper_m": s_hi, "s_lower_m": s_lo,
               "spacing_valley_m": s_lo - s_hi}
        p = sz["line"].interpolate(s_lo)
        a_ = sz["line"].interpolate(max(s_hi - DIRECTION_EXTENSION_M, 0.0))
        b_ = sz["line"].interpolate(min(s_lo + DIRECTION_EXTENSION_M, s_end))
        u_valley = _unit_vector(a_.x - b_.x, a_.y - b_.y)        # upstream direction
        section_tool = section_cache.through_point(lower, p.x, p.y)
        ridge_gap, line_stakes, source = {}, {}, {}
        if section_tool is not None and u_valley is not None:
            s0 = section_tool.project(p)
            gm = _intersections(section_tool, s0, ridges) if ridges else {"forward": None, "backward": None}
            next_valley = _dist_forward(section_tool, s0, valleys, VALLEY_OWN_M)
            for direction in ("forward", "backward"):
                finish_end = section_tool.length - s0 if direction == "forward" else s0
                d_end = min(next_valley[direction], math.inf if section_tool.is_closed else finish_end,
                            section_tool.length if section_tool.is_closed else math.inf)
                m = gm[direction]
                if m is not None and m[0] < d_end:
                    d, gi, ridge_pt = m
                    source[direction] = "ridge_line"
                    ridge_gap[direction] = _ridge_spacing(ridge_cross_sections[gi], ridge_pt, lower, upper)
                    if not math.isfinite(ridge_gap[direction]):
                        ridge_gap[direction] = spacing_radius(f, ridge_pt, u_valley, upper)
                else:
                    nose = contour_nose(section_tool, s0, direction, d_end, p, u_valley, f.cell)
                    if nose is None:
                        ridge_gap[direction] = line_stakes[direction] = math.nan
                        continue
                    d, ridge_pt = nose
                    source[direction] = "contour_nose"
                    ridge_gap[direction] = spacing_radius(f, ridge_pt, u_valley, upper)
                q = _in_direction(section_tool, s0, direction, shoulder_fraction * d)
                line_stakes[direction] = spacing_radius(f, q, u_valley, upper)
                strip_zone[f"shoulder_{direction}_x"], strip_zone[f"shoulder_{direction}_y"] = q.x, q.y
                strip_zone[f"ridge_{direction}_x"], strip_zone[f"ridge_{direction}_y"] = ridge_pt.x, ridge_pt.y
        for direction in ("forward", "backward"):
            strip_zone[f"spacing_ridge_{direction}_m"] = ridge_gap.get(direction, math.nan)
            strip_zone[f"spacing_shoulder_{direction}_m"] = line_stakes.get(direction, math.nan)
            strip_zone[f"ridge_point_{direction}"] = source.get(direction, "-")
        g_avg = _mean(ridge_gap.values())
        v_avg = _mean(line_stakes.values())
        strip_zone["R_ridge"] = strip_zone["spacing_valley_m"] / g_avg if g_avg > 0 else math.nan
        strip_zone["R_shoulder"] = strip_zone["spacing_valley_m"] / v_avg if v_avg > 0 else math.nan
        output.append(strip_zone)
    return output


def threshold_crossing(strip_list, field_name, sustained=1):
    """First strip from the valley head where R >= 1 and stays >= 1 in the next `sustained` - 1
    measured strips, after an earlier strip had R < 1 (T-8: the valley that is steeper than its
    two sides starts at the valley head; T-12, T-14: the valley is flatter below the keypoint and
    stays so). Point B is the upper level of this strip: the contour separating the last steeper
    valley strip from the first flatter one (T-26). Unmeasured (NaN) strips are skipped. Returns
    the strip or None."""
    measured = [strip_zone for strip_zone in strip_list if math.isfinite(strip_zone[field_name])]
    was_below = False
    for i, strip_zone in enumerate(measured):
        if strip_zone[field_name] < 1:
            was_below = True
        elif was_below and len(measured) >= i + sustained \
                and all(v[field_name] >= 1 for v in measured[i:i + sustained]):
            return strip_zone
    return None


def strip_at_s(strip_list, s):
    return next((v for v in strip_list if v["s_upper_m"] <= s < v["s_lower_m"]), None)


# --- Per-valley processing ----------------------------------------------------------------------

def candidate_flags(sz, s, point_item, confluences, boundary, lower_end, workable, p, excluded_strip=None,
                    excluded_decision=False):
    """Situation of a candidate in the valley (T-19, T-7). Returns dict(confluence, at_mouth,
    on_workable_area, in_excluded_strip, remark).

    - confluence: the candidate is within `keypoint.confluence_dist_m` of a confluence (a
      tributary arrives, or the valley joins the receiving one here). By T-19 a keypoint may be
      here too; it is a flag, not an exclusion.
    - at_mouth: the candidate is at most `keypoint.mouth_dist_m` from the end of the valley along
      the profile. The end is the last crossing of the boundary, or the lower end of the profile:
      the outlet if the valley leaves the DEM there, the confluence point if it joins another.
      A flattening here is the valley running out, not a keypoint. `confluence` is different:
      the candidate is where a tributary arrives (T-19); a candidate can be both.
    - on_workable_area: the candidate is on the workable area (None without a `workable_area`
      layer). The `secondary_valley` strip does not make it unworkable: that exclusion concerns
      the rows, the keypoint is on the valley axis.
    - in_excluded_strip: the candidate is in the strip excluded by
      `decisions.secondary_valley_exclusion` (reason `secondary_valley` in `excluded_areas`;
      None without that layer). It can still be chosen.
    - excluded_decision (input): the candidate is listed in `decisions.keypoint_in_excluded_area`.
      If it is excluded for another reason (outer layer, slope, edge) but inside the boundary, it
      counts as workable by the owner's decision (`on_workable_area` true, with a remark): the
      exclusion concerns the rows, the keypoint is a measuring point on the valley axis. No
      effect on unlisted candidates.
    """
    note_text, confluences_list = [], False
    for x, y, ids in confluences:
        d = math.hypot(point_item.x - x, point_item.y - y)
        if d <= p["confluence_dist"]:
            confluences_list = True
            title = ", ".join(i for i in ids if i) or "-"
            note_text.append(f"at a confluence (T-19), {k.number(d, 1)} m away: "
                        + (f"joins valley {title} here" if (x, y) == sz["lower_end_xy"]
                           else f"tributary: {title}"))
    s_end = sz["s_mouth"]
    at_mouth = s_end is not None and s >= s_end - p["mouth_dist"]
    if at_mouth:
        where_at = (f"the valley ends {k.number(s_end - s, 1)} m further down" if s <= s_end else
               f"the candidate is below the end of the valley, {k.number(s - s_end, 1)} m outside the boundary")
        if sz["lower_end_xy"] is not None and s <= s_end:
            where_at += " (the valley joins the receiving valley here)"
        note_text.append(f"at_mouth: {where_at} (keypoint.mouth_dist_m = "
                    f"{k.number(p['mouth_dist'], 0)} m); this is the valley running out, not a keypoint")
    in_strip = None if excluded_strip is None else bool(excluded_strip.covers(point_item))
    on_workable = None if workable is None else bool(workable.covers(point_item) or in_strip)
    if in_strip:
        note_text.append("inside an excluded strip (decisions.secondary_valley_exclusion): still a candidate, "
                    "because the strip excludes rows and the keypoint is on the valley axis")
    if on_workable is False and excluded_decision and boundary.covers(point_item):
        on_workable = True
        note_text.append("in an excluded area, kept as a keypoint by the project owner's decision "
                    "(decisions.keypoint_in_excluded_area): the exclusion applies to rows, "
                    "step 04 draws the keyline from the keypoint")
    if on_workable is False:
        note_text.append("not on the workable area: step 04 draws no keyline through it")
    return {"confluence": confluences_list, "at_mouth": at_mouth, "on_workable_area": on_workable,
            "in_excluded_strip": in_strip, "remark": note_text}


def _mouth_s(sz, boundary):
    """End of the valley on the profile (s, m): the last boundary crossing if the profile ends
    outside the boundary; otherwise the lower end of the profile, that is the outlet, or the
    confluence point for a valley that joins another. None if no point of the profile is inside
    the boundary."""
    is_inside = shapely.contains_xy(boundary, sz["x"], sz["y"])
    s_finish = float(sz["s"][-1])
    if not is_inside.any():
        return None
    s_boundary = float(sz["s"][np.nonzero(is_inside)[0][-1]])
    return s_boundary if s_boundary < s_finish - 1e-9 else s_finish


def contributing_area_m2(f, flow_acc, routed_centres, point):
    """Step 02 stores m², including the cell itself. Only use a cell on this routed line."""
    if (flow_acc is None or flow_acc.z.shape != f.z.shape or flow_acc.transform != f.transform
            or flow_acc.crs != f.crs):
        return None
    row, col = f.pixel(point.x, point.y)
    r, c = round(float(row)), round(float(col))
    h, w = f.z.shape
    # write_gpkg rounds each coordinate to a millimetre. Do not guess which cell
    # owns a point if rounding can put it on the other side of a cell boundary.
    if not (0 < r < h - 1 and 0 < c < w - 1) or max(abs(row - r), abs(col - c)) >= .5 - .0005 / f.cell:
        return None
    centre = f.transform @ (c + .5, r + .5)
    if centre not in routed_centres and tuple(np.round(centre, 3)) not in routed_centres:
        return None
    # The router treats the rim and cells next to missing heights as outlets.
    neighbours = np.s_[r-1:r+2, c-1:c+2]
    if not np.isfinite(f.z[neighbours]).all() or not np.isfinite(flow_acc.z[neighbours]).all():
        return None
    area = float(flow_acc.z[r, c])
    # Step 02 writes float32. A drainage area covers at least its own cell.
    return area if np.float32(f.cell**2) <= area <= np.float32(f.z.size * f.cell**2) else None


def process_valley(f, vid, line, ridges, ridge_profiles, section_cache, p, boundary, flow_acc=None,
                    valleys=(), confluences=(), lower_end="outlet", workable=None, excluded_strip=None,
                    excluded_decision=frozenset()):
    """Candidates of one main valley line. Returns (records, points, profile rows, summary).
    excluded_decision: candidate ids from `decisions.keypoint_in_excluded_area`."""
    sz = cross_section(f, line, p["step"], flow_acc, p["valley_head_acc"])
    summary_data = {"valley_id": vid, "length_m": line.length, "candidates": [], "remark": []}
    if not sz["missing_heights"]:
        # Two measured ends establish length even when there are too few samples for a gradient.
        span = float(sz["s"][-1] - sz["s"][0])
        if span < 2 * p["L"] - 2e-9:  # window_gradients allows 1e-9 m at either end.
            summary_data["A_window_limit"] = (
                f"the {span:g} m profile is too short for two full gradient windows "
                f"of {p['L']:g} m each ({2 * p['L']:g} m needed)")
        elif sz["gradient"] is not None and not _full_windows(sz, sz["s"], p["L"]).any():
            summary_data["A_window_limit"] = (
                f"the {span:g} m profile has no sampled point with {p['L']:g} m on each side")
    if sz["gradient"] is None:
        summary_data.setdefault("A_window_limit", "too little elevation data along the valley line")
        summary_data["no_candidate_reason"] = summary_data["A_window_limit"]
        summary_data["valley_head_inside_boundary"] = None
        return [], [], [], summary_data
    main = Point(sz["x"][0], sz["y"][0])
    sz["lower_end_xy"] = tuple(line.coords[-1][:2]) if lower_end == "confluence" else None
    sz["s_mouth"] = _mouth_s(sz, boundary)
    summary_data.update({"s_mouth_m": sz["s_mouth"], "profile_length_m": float(sz["s"][-1]),
                 "lower_end": lower_end,
                 "confluences": [{"x": x, "y": y, "s_m": float(sz["line"].project(Point(x, y))),
                                    "z_m": float(f.z_xy(x, y)), "valleys": ids}
                                   for x, y, ids in confluences]})
    summary_data.update({"z_above_m": float(sz["z"][0]), "z_below_m": float(sz["z"][-1]),
                 "valley_head_x": main.x, "valley_head_y": main.y,
                 "valley_head_extension_m": sz["extension_m"],
                 "valley_head_inside_boundary": bool(boundary.buffer(-f.cell).contains(main))})
    cross_section_rows = [{"valley_id": vid, "s_m": float(s), "x": float(x), "y": float(y),
                       "z_m": float(z), "gradient_pct": 100 * float(e)}
                      for s, x, y, z, e in zip(sz["s"], sz["x"], sz["y"], sz["z"], sz["gradient"])]

    # (2) C: the steepest smoothed gradient above the last boundary crossing. The stretch beyond
    # the boundary (DEM buffer, often a ditch or road cut at the DEM edge) must not give C: the A
    # candidates below C would land off the property, leaving the valley inside it without any.
    is_inside = shapely.contains_xy(boundary, sz["x"], sz["y"])
    gradient_c = np.where(sz["s"] <= (sz["s"][np.nonzero(is_inside)[0][-1]] if is_inside.any()
                                  else sz["s"][-1]) + 1e-9, sz["gradient"], np.nan)
    ic = int(np.nanargmax(gradient_c)) if np.isfinite(gradient_c).any() else int(np.nanargmax(sz["gradient"]))
    s_c = float(sz["s"][ic])
    # (4) B: strips for every contour interval.
    strips_h = {h: strips(f, sz, h, ridges, ridge_profiles, section_cache, p["shoulder"], valleys)
               for h in p["contour_intervals"]}
    b_h, b_shoulder_h = {}, {}
    for h, sl in strips_h.items():
        for target, field_name in ((b_h, "R_ridge"), (b_shoulder_h, "R_shoulder")):
            strip_zone = threshold_crossing(sl, field_name, p["b_sustained"])
            target[h] = None if strip_zone is None else {
                "s_m": strip_zone["s_upper_m"], "z_m": strip_zone["upper_m"], "R_ridge": strip_zone["R_ridge"],
                "R_shoulder": strip_zone["R_shoulder"], **_xy(sz, strip_zone["s_upper_m"])}
    strips_1m = strips_h.get(B_CONTOUR_INTERVAL, [])
    floor = noise_floor(sz, p["L"], p["noise_sigmas"])

    def record(cand_id, type_name, rank, s, note_text):
        above, below_down, r = window_gradients(sz, s, p["L"])
        strip_zone = strip_at_s(strips_1m, s)
        rec = {"id": f"{vid}-{cand_id}", "valley_id": vid, "type_name": type_name, "rank": rank,
               "z_m": z_s(sz, s), "s_m": s, "gradient_above_pct": 100 * above,
               "gradient_below_pct": 100 * below_down, "ratio_r": r,
               "drop_pct": 100 * (above - below_down), "noise_floor_pct": 100 * floor,
               "significant": is_significant(sz, s, p["L"], p["r_max"], floor),
               "R_ridge": strip_zone["R_ridge"] if strip_zone else math.nan,
               "R_shoulder": strip_zone["R_shoulder"] if strip_zone else math.nan,
               "contour_interval_m": B_CONTOUR_INTERVAL, "strength": "-", "remark": note_text}
        pt = sz["line"].interpolate(s)
        mark = candidate_flags(sz, s, pt, confluences, boundary, lower_end, workable, p, excluded_strip,
                              rec["id"] in excluded_decision)
        rec.update({code_k: mark[code_k] for code_k in ("confluence", "at_mouth", "on_workable_area",
                                           "in_excluded_strip")})
        if type_name != "C" and mark["remark"]:
            rec["remark"] = "; ".join(x for x in [note_text] + mark["remark"] if x)
        return rec, pt

    records_list, points = [], []
    rc, pc = record("C", "C", 1, s_c,
                    f"inflection, steepest gradient {k.percent(100 * sz['gradient'][ic])}: "
                    "for comparison, not a keypoint (T-16)")
    records_list.append(rc)
    points.append(pc)
    # (3) A candidates.
    for rank, (r, s) in enumerate(a_candidates(sz, s_c, p["L"], p["r_max"], floor), start=1):
        if r > p["r_max"]:
            note = f"minor flattening (r > {k.number(p['r_max'], 2)})"
        elif not is_significant(sz, s, p["L"], p["r_max"], floor):
            above, below_down, _ = window_gradients(sz, s, p["L"])
            note = (f"the flattening is within the roughness of the profile (drop {k.percent(100 * (above - below_down))}"
                    f" < noise floor {k.percent(100 * floor)})")
        else:
            note = ""
        rec, pt = record(f"A{rank}", "A", rank, s, note)
        records_list.append(rec)
        points.append(pt)
    # B candidate (1 m interval); the other intervals go into the remark.
    b = b_h.get(B_CONTOUR_INTERVAL)
    if b is not None:
        the_rest = [f"{k.number(h, 1)} m: " + ("none" if b_h[h] is None else
                 f"s = {k.number(b_h[h]['s_m'], 1)}, z = {k.number(b_h[h]['z_m'], 2)}")
                 for h in p["contour_intervals"] if h != B_CONTOUR_INTERVAL]
        b_shoulder = b_shoulder_h.get(B_CONTOUR_INTERVAL)
        the_rest.append("first R_shoulder ≥ 1: " + ("none" if b_shoulder is None else
                     f"s = {k.number(b_shoulder['s_m'], 1)}, z = {k.number(b_shoulder['z_m'], 2)}"))
        rec, pt = record("B", "B", 1, b["s_m"], "B at other contour intervals: " + "; ".join(the_rest))
        rec["R_ridge"], rec["R_shoulder"] = b["R_ridge"], b["R_shoulder"]
        records_list.append(rec)
        points.append(pt)

    # (5) Strength and order.
    a1 = next((r for r in records_list if r["type_name"] == "A" and r["rank"] == 1), None)
    br = next((r for r in records_list if r["type_name"] == "B"), None)
    strength = "-"
    if a1 and br:
        strength = "strong" if abs(a1["z_m"] - br["z_m"]) <= STRONG_TOL_M else "weak"
        a1["strength"] = br["strength"] = strength
    for r in records_list:
        if r["type_name"] in ("A", "B") and r["s_m"] < s_c:
            r["remark"] = "; ".join(x for x in (r["remark"], "lies above C (inflection)")
                                        if x)
    b_z = [v["z_m"] for v in b_h.values() if v is not None]
    profile_breaks = [r for r in records_list if r["type_name"] == "A"]
    if not profile_breaks and sz["missing_heights"]:
        summary_data["A_window_limit"] = "heights are missing along the valley profile"
    # A decision about a named candidate cannot be carried to a different ranking.
    exception = any(r["id"] in excluded_decision for r in profile_breaks)
    if not exception and any(r["significant"] and r["on_workable_area"] and not r["at_mouth"]
                             for r in profile_breaks):
        def usable(s):
            flags = candidate_flags(sz, s, sz["line"].interpolate(s), confluences, boundary,
                                    lower_end, workable, p, excluded_strip)
            return flags["on_workable_area"] and not flags["at_mouth"]
        summary_data["A_windows"] = check_windows(sz, s_c, p, usable)
        drops = {}
        for a in profile_breaks:
            if a["significant"] and a["on_workable_area"] and not a["at_mouth"]:
                drop = local_drop(sz, a["s_m"], s_c, p["L"], p["r_max"], floor, usable)
                if drop is not None:
                    drops[a["id"]] = drop
        if drops:
            summary_data["A_local_drops"] = drops
    # Step 02 writes a vertex at each routed cell centre. The uphill extension is a
    # heuristic trace and may cross to a different flow path.
    routed_centres = set(line.coords)
    summary_data.update({
        "C": {"s_m": s_c, "z_m": z_s(sz, s_c), "gradient_pct": 100 * float(sz["gradient"][ic]),
              **_xy(sz, s_c)},
        "A": [{"id": r["id"], "rank": r["rank"], "significant": r["significant"],
               "s_m": r["s_m"], "z_m": r["z_m"], "ratio_r": r["ratio_r"],
               "drop_pct": r["drop_pct"], "noise_floor_pct": r["noise_floor_pct"],
               "gradient_above_pct": r["gradient_above_pct"],
               "gradient_below_pct": r["gradient_below_pct"],
               "confluence": r["confluence"], "at_mouth": r["at_mouth"],
               "on_workable_area": r["on_workable_area"], "in_excluded_strip": r["in_excluded_strip"],
               "contributing_area_m2": (contributing_area_m2(f, flow_acc, routed_centres, pt)
                                        if not r["at_mouth"] and r["s_m"] >= sz["extension_m"] else None)}
              for r, pt in zip(records_list, points) if r["type_name"] == "A"],
        "B_per_contour_interval": {k.number(h, 1): v for h, v in b_h.items()},
        "B_range_m": (max(b_z) - min(b_z)) if b_z else math.nan,
        "R_shoulder_crossing_per_contour_interval": {k.number(h, 1): v for h, v in b_shoulder_h.items()},
        "strips": {k.number(h, 1): sl for h, sl in strips_h.items()},
        "strength": strength,
        "A1_B_diff_m": abs(a1["z_m"] - br["z_m"]) if a1 and br else math.nan,
        "candidates": [r["id"] for r in records_list],
    })
    if not a1 and not br:
        reason = summary_data.get("A_window_limit", "no local minimum with r < 1 below C")
        summary_data["no_candidate_reason"] = f"no A candidate ({reason}) and no B candidate (strip with R_ridge ≥ 1)"
    return records_list, points, cross_section_rows, summary_data


def _xy(sz, s):
    pt = sz["line"].interpolate(s)
    return {"x": pt.x, "y": pt.y}


# --- Guide points ------------------------------------------------------------------------------

def _middle(idx):
    return idx[(len(idx) - 1) // 2]


def guide_points(f, flow_acc, boundary, inward):
    """Guide point candidates (`GP<n>`) and the largest runoff entry below the upper third
    (`RE<n>`, not a guide point). Returns (records, points, info)."""
    rings_geom = [g.exterior for g in getattr(boundary, "geoms", [boundary])]
    pts, normal = [], []
    for gy in rings_geom:
        L = gy.length
        n = max(int(L // f.cell), 4)
        s = (np.arange(n) + 0.5) * L / n
        p = shapely.get_coordinates(shapely.line_interpolate_point(gy, s))
        a = shapely.get_coordinates(shapely.line_interpolate_point(gy, (s - 0.25) % L))
        b = shapely.get_coordinates(shapely.line_interpolate_point(gy, (s + 0.25) % L))
        t = b - a
        t /= np.hypot(t[:, 0], t[:, 1])[:, None]
        left_side = np.column_stack([-t[:, 1], t[:, 0]])
        pts.append(p)
        normal.append(left_side if gy.is_ccw else -left_side)
    P, N = np.vstack(pts), np.vstack(normal)
    z = f.z_xy(P[:, 0], P[:, 1])
    d = 2 * f.cell
    z_in = f.z_xy(P[:, 0] + d * N[:, 0], P[:, 1] + d * N[:, 1])
    entering = np.isfinite(z) & np.isfinite(z_in) & (z - z_in > ENTRY_GRADIENT * d)
    row_line, col_i = flow_acc.pixel(P[:, 0], P[:, 1])
    row_line = np.clip(np.round(row_line).astype(int), 0, flow_acc.z.shape[0] - 1)
    col_i = np.clip(np.round(col_i).astype(int), 0, flow_acc.z.shape[1] - 1)
    q = flow_acc.z[row_line, col_i]
    info = {"boundary_points_count": int(len(P)), "entering_count": int(entering.sum())}
    zf = z[np.isfinite(z)]
    if zf.size == 0:
        return [], [], {**info, "remark": "no elevation data along the boundary"}
    zmin, zmax = float(zf.min()), float(zf.max())
    threshold = zmin + 2.0 / 3.0 * (zmax - zmin)
    info.update({"boundary_zmin_m": zmin, "boundary_zmax_m": zmax, "upper_third_threshold_m": threshold})

    selected = []
    upper = np.nonzero(entering & (z >= threshold))[0]
    if upper.size:
        zm = float(z[upper].min())
        selected.append(("lowest", _middle(upper[z[upper] <= zm + 1e-3])))
    good_q = np.nonzero(entering & np.isfinite(q))[0]
    if good_q.size:
        qm = float(q[good_q].max())
        j = _middle(good_q[q[good_q] >= qm])
        # An entry below the upper third is not a guide point (T-35), only a runoff entry.
        selected.append(("flow_acc" if z[j] >= threshold else "runoff_entry", j))
    inner = boundary.buffer(-inward)
    records_list, points, detail = [], [], []
    numerator_val = {}
    for method, j in selected:
        prefix_text = "RE" if method == "runoff_entry" else "GP"
        numerator_val[prefix_text] = numerator_val.get(prefix_text, 0) + 1
        ids_taken = f"{prefix_text}{numerator_val[prefix_text]}"
        hp = Point(P[j])
        guide_pt = nearest_points(inner.boundary, hp)[0] if not inner.is_empty else hp
        records_list.append({"id": ids_taken, "method": method, "z_m": f.z_xy(guide_pt.x, guide_pt.y),
                         "entering_flow_acc_m2": float(q[j])})
        points.append(guide_pt)
        detail.append({"id": ids_taken, "method": method, "boundary_point_x": hp.x,
                        "boundary_point_y": hp.y, "boundary_point_z_m": float(z[j]), "x": guide_pt.x,
                        "y": guide_pt.y, "dist_from_boundary_m": boundary.boundary.distance(guide_pt),
                        "entering_flow_acc_m2": float(q[j])})
    info["points"] = detail
    if not upper.size:
        info["remark"] = "no entry stretch (falling inward) in the upper third of the boundary"
    return records_list, points, info


# --- Decision and consistency ------------------------------------------------------------------

def _list(v):
    return [str(x) for x in (v if isinstance(v, (list, tuple)) else ([] if v is None else [v]))]


def read_excluded_decision(cfg):
    """Candidate ids of `decisions.keypoint_in_excluded_area` (set). Empty if malformed (not a
    list): `check_decision` reports that error."""
    d = k.decision(cfg, DECISION_EXCLUDED)
    return frozenset(_list(d)) if isinstance(d, list) else frozenset()


def check_decision(cfg, valley_ids, candidate_valleys, candidate_ids, kp_candidate_ids=None):
    """Check the `keypoints`, `guide_points`, `without_keypoint` and `keypoint_in_excluded_area`
    decisions.

    Input: valley_ids (every main line), candidate_valleys (main lines with an A or B candidate;
    only these need a choice), candidate_ids (ids of all candidates and guide points). A valley is
    covered if `keypoints` names one of its candidates, or it is in `without_keypoint` (no
    keypoint of its own: a shared keyline serves it, T-28, T-31, or it only has a candidate at
    its mouth), or there is a `guide_points` decision. `keypoint_in_excluded_area` (default [])
    lists keypoint candidates (kp_candidate_ids; None = candidate_ids). Returns a dict; `errors`
    (malformed decision) gives exit code 1, the other gaps give 3.
    """
    kp = k.decision(cfg, "keypoints")
    guide_pt = k.decision(cfg, "guide_points")
    without = k.decision(cfg, "without_keypoint")
    kp_list, without_list = _list(kp), _list(without)
    errors = []
    if without is not None and not isinstance(without, list):
        errors.append(f"decisions.without_keypoint must be a list of valley ids, for example "
                     f"[\"V13\"]; now: {without!r}")
    unknown = sorted((x for x in kp_list if x not in candidate_ids), key=k.natural_key)
    selected = {}
    for x in kp_list:
        if x in candidate_ids:
            selected.setdefault(x.split("-")[0], []).append(x)
    more = {v: ids for v, ids in selected.items() if len(ids) > 1}
    for v, ids in sorted(more.items(), key=lambda t: k.natural_key(t[0])):
        errors.append(f"decisions.keypoints gives several candidates in valley {v} "
                     f"({', '.join(ids)}); keep one keypoint per valley (T-17)")
    repeat_valley = sorted((v for v in without_list if v not in valley_ids), key=k.natural_key)
    if repeat_valley:
        errors.append("decisions.without_keypoint names an unknown valley: "
                     + ", ".join(repeat_valley) + f" (valleys: {', '.join(valley_ids) or '-'})")
    excluded_d = k.decision(cfg, DECISION_EXCLUDED)
    excluded_list = _list(excluded_d) if isinstance(excluded_d, list) else []
    if excluded_d is not None and not isinstance(excluded_d, list):
        errors.append(f"decisions.{DECISION_EXCLUDED} must be a list of keypoint candidate ids, "
                     f"for example [\"V5-A1\"]; now: {excluded_d!r}")
    kp_ids = candidate_ids if kp_candidate_ids is None else kp_candidate_ids
    repeat_excluded = sorted((x for x in excluded_list if x not in kp_ids), key=k.natural_key)
    if repeat_excluded:
        errors.append(f"decisions.{DECISION_EXCLUDED} names an unknown candidate: "
                     + ", ".join(repeat_excluded) + " (keypoint candidate ids are listed above, per valley)")
    excluded_not_chosen = sorted((x for x in excluded_list if x in kp_ids and x not in kp_list),
                                   key=k.natural_key)
    both = sorted(set(selected) & set(without_list), key=k.natural_key)
    if both:
        errors.append("the same valley is in both the keypoints and the without_keypoint decision: "
                     + ", ".join(both))
    has_guide_pt = bool(_list(guide_pt))
    uncovered = [] if has_guide_pt else [v for v in candidate_valleys
                                    if v not in selected and v not in without_list]
    c_choice = sorted(x for x in kp_list if x.endswith("-C") and x in candidate_ids)
    no_guidelines = not selected and not has_guide_pt
    return {"keypoints": kp, "guide_points": guide_pt, "without_keypoint": without,
            DECISION_EXCLUDED: excluded_d, "excluded_not_chosen": excluded_not_chosen,
            "unknown_idents": unknown, "uncovered_valleys": uncovered,
            "c_candidate_chosen": c_choice, "errors": errors,
            "no_guidelines_point": no_guidelines,
            "done": not uncovered and not unknown and not errors and not no_guidelines}


def consistency(summaries, records_list, kp_decision, without_keypoint=None):
    """T-11: with the valleys in order of decreasing head elevation, candidate elevations must not
    rise. The valleys in `decisions.without_keypoint` are skipped: T-11 is about chosen
    keypoints, and a valley without its own keypoint has no candidate to compare."""
    selected = set(kp_decision) if isinstance(kp_decision, (list, tuple)) else set()
    without = set(without_keypoint) if isinstance(without_keypoint, (list, tuple)) else set()
    row_line = []
    for o in sorted((o for o in summaries if "z_above_m" in o and o["valley_id"] not in without),
                    key=lambda o: (-o["z_above_m"], o["valley_id"])):
        own = [r for r in records_list if r["valley_id"] == o["valley_id"]]
        candidate = (next((r for r in own if r["id"] in selected), None)
                  or next((r for r in own if r["type_name"] == "A" and r["rank"] == 1), None)
                  or next((r for r in own if r["type_name"] == "B"), None))
        if candidate:
            row_line.append({"valley_id": o["valley_id"], "z_above_m": o["z_above_m"],
                        "candidate_id": candidate["id"], "z_m": candidate["z_m"]})
    deviations = [{"earlier": a["candidate_id"], "later": b["candidate_id"], "dz_m": b["z_m"] - a["z_m"]}
                 for a, b in zip(row_line[:-1], row_line[1:]) if b["z_m"] > a["z_m"]]
    return {"sequence": row_line, "deviations": deviations}


# --- Main program ------------------------------------------------------------------------------

def _row_buffer():
    """Line-buffered output, so error messages (stderr) land at the end of the output, not inside."""
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except (AttributeError, ValueError):
        pass


def _flag_label(r):
    label = []
    if r.get("confluence"):
        label.append("at a confluence")
    if r.get("at_mouth"):
        label.append("at_mouth")
    if r.get("in_excluded_strip"):
        label.append("in excluded strip")
    if r.get("on_workable_area") is False:
        label.append("outside workable area")
    return f" [{', '.join(label)}]" if label else ""


def selectable(r):
    """A candidate that can be chosen as a keypoint: A or B, not at the mouth and not outside the
    workable area (one in an excluded strip can: `on_workable_area` is true there). The printed
    example suggests one of these."""
    return (r["type_name"] in ("A", "B") and not r["at_mouth"]
            and r["on_workable_area"] is not False)


def _todos(cfg, decide, summaries, records_list, guide_pt_recs):
    """To-dos printed at the end when stopping: what is missing, which key, with an example."""
    log = f"{k.value(cfg, 'project.decision_log_dir')}/YYYY-MM-DD-keypoint.md"
    rows = []
    if decide["unknown_idents"]:
        rows.append("decisions.keypoints names an unknown candidate: "
                     + ", ".join(decide["unknown_idents"])
                     + ". Candidate ids are listed above, per valley.")
    candidate_valley = [o["valley_id"] for o in summaries if o.get("has_ab_candidate")]
    if decide["uncovered_valleys"] or decide["no_guidelines_point"]:
        where_at = decide["uncovered_valleys"] or candidate_valley
        example_kp = []
        for v in where_at:
            r = next((r for r in records_list if r["valley_id"] == v and selectable(r)), None)
            if r and len(example_kp) < 2:
                example_kp.append(r["id"])
        row_line = ("Keypoint choice (H-1, H-21; options: references/steps.md). "
               + (f"Valleys without a choice: {', '.join(where_at)}. " if where_at else "")
               + "For each valley choose an A candidate, the B candidate, or no keypoint of its own "
               "(decisions.without_keypoint: a neighbouring valley's shared keyline serves it, "
               "T-28, T-31, or it only has a candidate at its mouth). If the area has no keypoint "
               "at all, a guide point is needed (S-41, T-34). Walking the candidates in the field "
               "is recommended (T-22). Add to the [decisions] table (this shows the form; the "
               "project owner makes the choice):")
        if example_kp:
            items_list = ", ".join(f'"{x}"' for x in example_kp)
            row_line += f"\n  keypoints = {{ value = [{items_list}], decision = \"{log}\" }}"
        example_kp_valleys = {r["valley_id"] for r in records_list if r["id"] in example_kp}
        rest = [v for v in where_at if v not in example_kp_valleys]
        if rest:
            row_line += f"\n  without_keypoint = {{ value = [\"{rest[-1]}\"], decision = \"{log}\" }}"
        if guide_pt_recs:
            row_line += f"\n  guide_points = {{ value = [\"{guide_pt_recs[0]['id']}\"], decision = \"{log}\" }}"
        rows.append(row_line)
    return rows


def main(argv=None):
    ap = k.base_cli("Step 03: keypoint and guide point candidates from the long "
                           "profiles of the valleys")
    a = ap.parse_args(argv)
    _row_buffer()
    cfg = k.load_config(a.config)
    path_of = k.file_paths(cfg)
    p = _parameters(cfg)
    crs = k.value(cfg, "project.crs")

    # Inputs.
    f = _surface(cfg, path_of.work_dem, "work-dem.tif")
    flow_acc = _surface(cfg, path_of.flow_raster, "flow-accumulation.tif")
    if not path_of.landform.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: file does not exist: {path_of.landform}")
    valleys = _layer(cfg, path_of.landform, "valley_lines")
    ridge_df = _layer(cfg, path_of.landform, "ridge_lines")
    catchments = _layer(cfg, path_of.landform, "catchments", mandatory=False)
    workable_df = _layer(cfg, path_of.landform, "workable_area", mandatory=False)
    excluded_df = _layer(cfg, path_of.landform, "excluded_areas", mandatory=False)
    excluded_strip = None       # strip excluded as secondary_valley (None: no excluded_areas)
    if excluded_df is not None:
        g = [x for x, reason in zip(excluded_df.geometry, excluded_df["reason"].astype(str))
             if reason == "secondary_valley" and x is not None and not x.is_empty]
        excluded_strip = shapely.union_all(g) if g else shapely.MultiPolygon()
    workable = None
    if workable_df is not None:
        g = [x for x in workable_df.geometry if x is not None and not x.is_empty]
        workable = shapely.union_all(g) if g else shapely.MultiPolygon()
    boundary = k.read_boundary(cfg)
    main_line = lmod.read_main_lines(cfg, path_of.landform, valleys)
    excluded_decision = read_excluded_decision(cfg)

    all_valleys = sorted((g for g in valleys.geometry if g is not None and not g.is_empty),
                          key=lambda g: shapely.to_wkb(g))
    ridges = sorted((g for g in ridge_df.geometry if g is not None and not g.is_empty),
                      key=lambda g: shapely.to_wkb(g))
    ridge_profiles = []
    for g in ridges:
        m = k.sampling_step(f, g, p["step"])
        reason = np.isfinite(m["z"])
        ridge_profiles.append((g, m["s"][reason], m["z"][reason]))
    section_cache = Contours(f)

    # (1)–(5) Per main valley line.
    records_list, points, cross_section_rows, summaries = [], [], [], []
    for o_main in sorted(main_line, key=lambda o: k.natural_key(o["id"])):
        vid = o_main["id"]
        r, pt, row_line, o = process_valley(f, vid, o_main["geom"], ridges, ridge_profiles, section_cache, p,
                                        boundary, flow_acc, all_valleys, o_main["confluences"],
                                        o_main["lower_end"], workable, excluded_strip, excluded_decision)
        o.update({"segments": o_main["segments"], "strahler_max": o_main["strahler_max"],
                  "receiver_id": o_main["receiver_id"],
                  "has_ab_candidate": any(x["type_name"] in ("A", "B") for x in r)})
        if catchments is not None:
            w = catchments[catchments["valley_id"].astype(str).isin(o_main["segments"])]
            if len(w):
                t, b = float(w["area_m2"].sum()), float(w["inside_boundary_m2"].sum())
                o["catchment_inside_boundary_ratio"] = b / t if t > 0 else math.nan
        records_list += r
        points += pt
        cross_section_rows += row_line
        summaries.append(o)

    # (7) Guide points.
    reasons = []
    if not main_line:
        reasons.append("no valley")
    for o in summaries:
        if "no_candidate_reason" in o:
            reasons.append(f"{o['valley_id']}: {o['no_candidate_reason']}")
        if o.get("valley_head_inside_boundary") is False:
            reasons.append(f"{o['valley_id']}: the valley head is outside or next to the boundary "
                        "(truncated profile, T-7)")
    guide_pt_recs, guide_pt_point, guide_pt_data = ([], [], {})
    if reasons:
        guide_pt_recs, guide_pt_point, guide_pt_data = guide_points(f, flow_acc, boundary, p["inward"])

    # Write (flag fields: confluence, at_mouth, on_workable_area, in_excluded_strip; SCHEMA).
    k.write_gpkg(path_of.keypoint, "keypoint_candidates", records_list, points, crs)
    k.write_gpkg(path_of.keypoint, "guide_point_candidates", guide_pt_recs, guide_pt_point, crs)
    k.write_gpkg(path_of.keypoint, "valley_profiles", cross_section_rows, None, crs)

    # (6) and (8): consistency, decision.
    candidate_ids = {r["id"] for r in records_list} | {r["id"] for r in guide_pt_recs}
    decide = check_decision(cfg, [o["id"] for o in main_line],
                            [o["valley_id"] for o in summaries if o["has_ab_candidate"]], candidate_ids,
                            {r["id"] for r in records_list})
    t11 = consistency(summaries, records_list, decide["keypoints"], decide["without_keypoint"])
    code = (k.CODE_BAD_INPUT if decide["errors"] else
           k.CODE_DONE if decide["done"] else k.CODE_DECISION_NEEDED)
    type_count = {t: sum(1 for r in records_list if r["type_name"] == t) for t in ("A", "B", "C")}
    flag_count = {"confluence": sum(1 for r in records_list if r["type_name"] != "C" and r["confluence"]),
                 "at_mouth": sum(1 for r in records_list if r["type_name"] != "C" and r["at_mouth"]),
                 "not_on_workable_area": sum(1 for r in records_list if r["type_name"] != "C"
                                             and r["on_workable_area"] is False),
                 "in_excluded_strip": sum(1 for r in records_list if r["type_name"] != "C"
                                      and r["in_excluded_strip"])}
    # Candidates kept in an excluded area by the owner's decision (`keypoint_in_excluded_area`).
    excluded_decision_ids = [r["id"] for r, pt in zip(records_list, points)
                         if r["id"] in excluded_decision and r["on_workable_area"]
                         and not r["in_excluded_strip"] and workable is not None and not workable.covers(pt)]
    flag_count["decision_in_excluded_area"] = len(excluded_decision_ids)
    selected = set(_list(decide["keypoints"]))
    warning = [f"{c} is the inflection point, not a keypoint (T-16)"
                      for c in decide["c_candidate_chosen"]]
    warning += [f"the chosen {r['id']} is at the mouth: the end of the valley, not a keypoint; "
                       "step 04 will probably draw no keyline on it"
                       for r in records_list if r["id"] in selected and r["at_mouth"]]
    warning += [f"the chosen {r['id']} is not on the workable area: step 04 draws no "
                       "keyline through it"
                       for r in records_list if r["id"] in selected and r["on_workable_area"] is False
                       and not r["at_mouth"]]
    warning += [f"the chosen {r['id']} is in the excluded strip (still a candidate, `in_excluded_strip` "
                       "= 1); step 04 draws the keyline from the keypoint, the strip excludes "
                       "the rows"
                       for r in records_list if r["id"] in selected and r["in_excluded_strip"]]
    warning += [f"the chosen {i} is in an excluded area; by the project owner's decision "
                       f"(decisions.{DECISION_EXCLUDED}) it stays a keypoint, step 04 draws the keyline "
                       "from it, and the excluded area still excludes rows"
                       for i in excluded_decision_ids if i in selected]
    warning += [f"candidate {i} in decisions.{DECISION_EXCLUDED} is not among the chosen "
                       "keypoints: the flag applies to it too, but it gives no keyline"
                       for i in decide["excluded_not_chosen"]]

    report = {
        "step": STEP, "code": code, "config": k.config_digest(cfg, ["keypoint.*"]),
        "valleys": summaries,
        "guide_points": {"needed": bool(reasons), "reasons": reasons, **guide_pt_data},
        "consistency_T11": t11, "decision": decide,
        "comparison_base": (f"On map 1 of KP the gradient falls to about {k.number(p['comparison_base'], 2)} of "
                        "its value; a number measured from a drawing, not a threshold (H-21)."),
        "candidates_count": len(records_list), "candidates_per_type": type_count, "flags": flag_count,
        "guide_points_count": len(guide_pt_recs), "warning": warning,
    }
    todos = _todos(cfg, decide, summaries, records_list, guide_pt_recs) \
        if code == k.CODE_DECISION_NEEDED else []
    report["todos"] = todos
    report_path_written = k.write_report(cfg, STEP, report)

    # Human-readable summary.
    if not a.quiet:
        for o in summaries:
            print(f"{o['valley_id']}: main line {' → '.join(o['segments']) or o['valley_id']}"
                  + (f" (highest order {o['strahler_max']})" if o.get("strahler_max") else "")
                  + f", length {k.number(o['length_m'], 1)} m, valley head {k.number(o.get('z_above_m'), 2)} m"
                  + ("" if o.get("valley_head_inside_boundary") else " (outside/next to the boundary)")
                  + (f"; joins valley {o['receiver_id']}" if o.get("receiver_id")
                     else ""))
            for oo in o.get("confluences", []):
                print(f"  confluence: s = {k.number(oo['s_m'], 1)} m, z = {k.number(oo['z_m'], 2)} m, "
                      f"{', '.join(oo['valleys'])}")
            for r in (r for r in records_list if r["valley_id"] == o["valley_id"]):
                print(f"  {r['id']:8} z = {k.number(r['z_m'], 2)} m, s = {k.number(r['s_m'], 1)} m, "
                      f"gradient above {k.percent(r['gradient_above_pct'])}, below "
                      f"{k.percent(r['gradient_below_pct'])}, r = {k.number(r['ratio_r'], 3)}, "
                      f"R_ridge = {k.number(r['R_ridge'], 3)}, R_shoulder = {k.number(r['R_shoulder'], 3)}"
                      f", strength {r['strength']}"
                      + (_flag_label(r) if r["type_name"] != "C" else "")
                      + (f"\n           {r['remark']}" if r["remark"] else ""))
            if "no_candidate_reason" in o:
                print(f"  no candidate: {o['no_candidate_reason']}")
            elif "A_window_limit" in o:
                print(f"  no A candidate: {o['A_window_limit']}")
        for r, d in zip(guide_pt_recs, guide_pt_data.get("points", [])):
            print(f"{r['id']} ({r['method']}): z = {k.number(r['z_m'], 2)} m, entering flow "
                  f"{k.number(r['entering_flow_acc_m2'], 0)} m², "
                  f"{k.number(d['dist_from_boundary_m'], 1)} m from the boundary")
        for e in t11["deviations"]:
            print(f"T-11 deviation: {e['later']} is {k.number(e['dz_m'], 2)} m higher than "
                  f"{e['earlier']} (whose valley head is higher).")
        print(report["comparison_base"])
    n_re = sum(1 for r in guide_pt_recs if r["method"] == "runoff_entry")
    print(f"Summary: {len(main_line)} main valley lines, {len(records_list)} keypoint candidates (A "
          f"{type_count['A']}, B {type_count['B']}, C {type_count['C']}; at a confluence "
          f"{flag_count['confluence']}, at the mouth {flag_count['at_mouth']}, outside the workable "
          f"area {flag_count['not_on_workable_area']}, in an excluded strip {flag_count['in_excluded_strip']}), "
          f"{len(guide_pt_recs) - n_re} guide point candidates"
          + (f", {n_re} runoff entries (not guide points)" if n_re else "")
          + f". → {path_of.keypoint}, {report_path_written}")

    input_files = [path_of.work_dem, path_of.flow_raster, f"{path_of.landform}|valley_lines",
                 f"{path_of.landform}|valley_main_lines", f"{path_of.landform}|valley_confluences",
                 f"{path_of.landform}|ridge_lines", f"{path_of.landform}|catchments",
                 f"{path_of.landform}|workable_area", str(k.value(cfg, "project.boundary"))]
    k.update_status(cfg, STEP, code, input_files, ["keypoint.*"],
                      ["keypoints", "guide_points", "without_keypoint", DECISION_EXCLUDED],
                      [path_of.keypoint, report_path_written],
                      {"valleys_count": len(main_line), "candidates_count": len(records_list),
                       "candidates_per_type": type_count, "guide_points_count": len(guide_pt_recs),
                       "t11_deviations_count": len(t11["deviations"])},
                      "keypoints" if code == k.CODE_DECISION_NEEDED else None)

    # End of output: warnings, errors and to-dos in one place.
    sys.stdout.flush()
    if warning or todos or decide["errors"]:
        print("=" * 72)
    for row_line in warning:
        print(f"Warning: {row_line}.")
    for row_line in decide["errors"]:
        print(f"Error: malformed decision: {row_line}.")
    for row_line in todos:
        print(f"Decision needed: {row_line}")
    print({k.CODE_DONE: "Step 03 done (0).",
           k.CODE_BAD_INPUT: "Step 03: invalid decision (1).",
           k.CODE_DECISION_NEEDED: "Step 03 stopped (decision needed) (3)."}[code])
    return code


if __name__ == "__main__":
    raise SystemExit(main())
