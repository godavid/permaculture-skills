"""Steps 05–06, main path: bundle pattern (long keyline rows laid in bundles).

What it does: fills the machine-workable area with bundles of rows. A bundle is one guideline (a
smoothed contour of the working DEM, or of the skewed surface when skew is used; the first ones
go through the chosen keypoints and guide points) and its parallel offsets, one row spacing
apart, up and down the slope (M-1, M-2, M-17). Every row is made of free runs inside the workable
area: at least row spacing − tolerance from every placed row, and outside the headlands of other
bundles. A headland is taken off both ends of a run. Inside the run, the stretches that fail the
measurements (gradient, wrong valley crossing, too wide a spacing within the bundle) drop out and
become passages. Bundles are added greedily: first the keyline bundles, then always the contour
candidate that adds the most new row length (first counting only long rows). After the step 07
measurement, ± `bundle.trimmed_m` around each faulty point is cut and the plan is measured again.
The land left over is a wedge (remainder patch): a dense ecological strip or grass, by its slope
(you decide, M-17, F-70).

Wedge filling (`bundle.wedge_min_spacing_m`; `nan` = off): after the bundles and the
post-measurement trim, each bundle continues its pattern with infill rows, in the gaps between
its own rows and outwards, ring by ring (one offset for each bundle, then the next), as long as
the offset still yields a piece. An infill row follows the usual rule towards its own bundle (row
spacing ± tolerance, at least row spacing − tolerance) and stays at least
`bundle.wedge_min_spacing_m` from any row of another bundle. All other limits (gradient, valley
crossing, curve radius, shortest row, headland at the run ends, passage) are the same. The
headland of an infill row is ± min(row spacing, wedge_min_spacing_m)/2 wide, so that it does not
reach the other row. Then infill bundles start in the remaining wedges from the contour
candidates (the lazy greedy choice of phase 2, with the same looser spacing); every row of an
infill bundle is an infill row. The post-measurement trim then cuts only infill rows; the other
rows are the same with the key off or on. With filling on, a remaining wedge can have three more
reasons: `tight_slot` (not even an infill row fits: closer than the minimum spacing to another
row, or in a headland), `headland` (the strip beside the narrow headland of an infill row) and
`boundary` (between the outermost row's strip and the workable area boundary; the next offset
would run outside). The rows and trimmed segments layers then also get an `infill_row` (0/1)
field.

Three switches (all `false` = the behaviour above, bit-identical output):
  - `bundle.separate_tree_row_and_rip`: the tree row and the rip are separate layers. The inside
    of a free run, under the geometric rules (row spacing + tolerance within the bundle, passage
    gap, shortest row), is the tree row. The rip is the gradient and valley-crossing trim above
    applied to each tree row piece, so the rip always lies on the tree row and is interrupted at a
    valley crossing where it slopes towards the water (L2). On the side of a bad valley crossing
    that slopes towards the valley there is no rip for `metrics.axis_distance_m` + one step
    (`toward_valley_forbidden`, `valley_crossing_cut`). The headland is at the end of the tree
    row. The post-measurement trim cuts the water reasons on the rip and the geometric reasons on
    the tree row (`postcut_trim_fs`). New layers: `rips`, `no_rip` (by reason, approximated from
    the tree row measurement), `row_ends`; `rows` gets a `rip_length_m` field.
  - `bundle.no_headland_beside_foreign_row` (L1): where a free run ends beside a row of another
    bundle, there is no headland. There is one at the workable area boundary, at the end of the
    line, on hitting a headland or a row of the same bundle, and where the row ends more than one
    headland length from the run end (in open land). After the post-measurement trim the ends
    without a headland are decided again by the same rule (`l1_headland_postprocess`); if the
    headland of an end that is now in open land would collide, the row fails with
    `headland_collides` (exit code 2).
  - `bundle.foreign_spacing_in_bundle_build` (L3): the minimum spacing to a row of another bundle
    is `bundle.wedge_min_spacing_m` already while bundles are built, and every foreign pair is
    measured that way (`full_pair`, `common.pair_filters`); an infill row then differs only in
    its narrower headland.

`bundle.water_rule_flag_only` (`false` = the behaviour above; only with
`bundle.separate_tree_row_and_rip` = true, otherwise exit code 1): the rip is the keyline plough
strip under the tree row and the plough subsoils everywhere. The water rules (p90 and maximum
gradient, direction at valley crossings) never cut or exclude: the rip is the whole tree row piece
(`_tree_row_and_rip`), there is no forbidden side towards the valley (`toward_valley_forbidden`),
the post-measurement trim does not cut the rip (`postcut_trim_fs`), and the water reasons are not
failure reasons (`to_measure`: `rip_flag`). The tree row, the bundle selection and the geometric
trim never used the water rules, so they do not change. The water rules are still measured on the
rip as flags (`common.water_flag_segments`; report `plan.tree_row_rip.water_flag`).

Input: working DEM, valley distance and slope rasters; `K/landform.gpkg` (`workable_area`,
`excluded_areas`, `valley_lines`, `ridge_lines`); `K/keypoint.gpkg` (`keypoint_candidates`,
`guide_point_candidates`); `project.excluded_layers`; keys: `bundle.*`, `pattern.row_spacing_m`,
`pattern.min_row_length_m`, `pattern.headland_multiplier`, `equipment.*`, `metrics.*`,
`block.max_offset_shift_m`, `block.target`, `guidelines.skew_pct`,
`landform.slope_class_bounds_pct`, `landform.warning_slope_pct`;
decisions: `keypoints`, `guide_points` (step 03; at least one is needed).

Output (steps 07 and 09 read it unchanged):
  `K/pattern.gpkg`: `rows` (`id` = `<bundle>-k<±k>[.n]`, `block_id` = the bundle, `mode` =
  `bundle`, `k` = row number counted from the guideline, + downslope, `d_m` = k · row spacing,
  `selected` = 1), `headlands` (`<bundle>-k-F<n>`), `remainder_patches` (the wedges, `E<n>`,
  `block_id` = `-`), `wedges` (reason, slope and class of each wedge), `trimmed_segments` (the
  dropped row stretches with reason), `guideline_lines`; `K/blocks.gpkg|blocks` (the row strip of
  each bundle, `mode` = `bundle`, with the measured numbers of its rows);
  `K/report/05-bundles.json`; status: `05-bundles` (the block path entries `05-block-*` and
  `06-pattern` are removed, because this step overwrites their output).
Exit code: 0 = every row passes the step 07 bundle-mode rules; 1 = bad input; 2 = the plan is
ready but a row does not pass (for example a tight spacing or curve radius that the trim cannot
fix); 3 = a project value or the step 03 decision is missing.

Usage (from the project root):
    bash <skill>/scripts/run.sh draw_bundles --config <project file> [--quiet]

Settings of the method:
  - The numbers come from the configuration (the `[bundle]` table and the existing keys); the
    headland is `pattern.headland_multiplier` × max(`equipment.max_width_m`,
    `equipment.min_turning_radius_m`). The curve limit target is
    `equipment.min_turning_radius_m` + `bundle.curve_margin_m`; the valley crossing check uses the
    step 07 distance (`metrics.axis_distance_m`) and deadband (`metrics.deadband_percent`).
  - Both directions (up, then down), the valley crossing trim, the wide-spacing trim within a
    bundle and the two-phase order (long rows, then filling) are always on; they are not switches.
  - The guideline starts through the chosen keypoints and guide points.
  - The `row_spacing` reason of a row comes from the step 07 bundle-mode rule
    (`common.bundle_row_spacing_row`).
  - The post-measurement trim measures a wide spacing within a bundle to the nearer neighbour;
    step 07 and the final check here measure each side (k − 1 and k + 1) separately, with the
    `metrics.row_spacing_error_max_ratio` tolerance.
  - The post-measurement trim also cuts tight spacing (`postcut_tight_spacing`): the pieces of
    one row are measured against each other too, because in a tight bend (valley head) the ends
    of the two branches beside a cut can be closer than row spacing − tolerance.
"""
import heapq
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import shapely
from scipy import sparse
from scipy.ndimage import gaussian_filter1d
from scipy.sparse.linalg import spsolve
from shapely.geometry import LineString, Point
from shapely.ops import substring

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as k  # noqa: E402

STEP = "05-bundles"
OTHER_PATH = ("05-block-straight", "05-block-curved", "06-pattern")
CONFIG_KEYS = ["bundle.*", "pattern.row_spacing_m", "pattern.min_row_length_m", "pattern.headland_multiplier",
                  "equipment.*", "metrics.*", "block.max_offset_shift_m", "block.target",
                  "guidelines.skew_pct", "landform.slope_class_bounds_pct",
                  "landform.warning_slope_pct"]
DECISION_KEYS = ["keypoints", "guide_points"]
REQUIRED = ["bundle.*", "pattern.row_spacing_m", "pattern.min_row_length_m", "pattern.headland_multiplier",
            "equipment.max_width_m", "equipment.min_turning_radius_m", "metrics.*",
            "block.max_offset_shift_m", "block.target", "guidelines.skew_pct"]
LETTER = "k"
EPS_BOUNDARY_M = 0.01     # shrink of the forbidden area (as in steps 06 and 07)

# Labels of the sample points of a row (why a stretch dropped out). Codes 10–13 only with a
# separate tree row and rip (`bundle.separate_tree_row_and_rip`): the tree row runs there, the rip
# does not (water rule).
LABEL = {1: "conflict", 2: "short_run", 3: "headland", 4: "row_line", 5: "valley_crossing",
         6: "gradient_max", 7: "gradient_p90", 8: "short_or_gap", 9: "spacing_wide",
         10: "no_rip_valley_crossing", 11: "no_rip_gradient_max",
         12: "no_rip_gradient_p90", 13: "no_rip_short"}
RIP_CODES = (10, 11, 12, 13)
# The reasons of the water rules (step 07 keys): with a separate tree row and rip they apply only
# to the rip; the other (geometric) reasons apply to the tree row.
WATER_REASONS = ("p90", "max", "correct_ratio", "valley_crossing", "ridge_crossing")
# Why a stretch of tree row has no rip (`no_rip` layer; from the tree row measurement).
NO_RIP_REASONS = ("valley_crossing", "gradient_max", "gradient_p90", "short")
CUT_CODES = (2, 3, 5, 6, 7, 8, 9)
REASON_TEXT = {
    "tight_curve": "bend too tight for the machine on the row or its approach",
    "conflict": "conflict (closer to a placed row than row spacing − tolerance, or in the headland "
               "of another bundle; the other row takes the place)",
    "short_run": "short free run (no room for two headlands and the shortest row)",
    "headland": "room for a headland, including cuts where a full approach would not fit",
    "valley_crossing": "valley crossing in the wrong direction (water would flow towards the "
                       "valley, M-E4)",
    "gradient_max": "above the maximum gradient limit",
    "gradient_p90": "above the p90 gradient limit (a window or the whole piece can be removed)",
    "short_or_gap": "passage gap, or a piece shorter than the shortest row",
    "spacing_wide": "facing spacing within the bundle wider than row spacing + tolerance",
    "postcut_valley_crossing": "post-measurement trim: wrong valley crossing",
    "postcut_spacing_wide": "post-measurement trim: wide spacing within the bundle",
    "postcut_gradient": "post-measurement trim: gradient",
    "postcut_tight_spacing": "post-measurement trim: closer to another row (or piece) than row "
                         "spacing − tolerance (two branches of a tight bend beside a cut)",
    "tight_slot": "not even an infill row fits: closer to a row of another bundle than the minimum "
                "spacing (bundle.wedge_min_spacing_m), or in a headland",
    "postcut_banned": "post-measurement trim: the infill row crosses a headland or an excluded "
                      "area",
    "postcut_base": "post-measurement trim: the infill row makes a non-infill row fail (tight or "
                     "wide spacing within the bundle)",
    "no_rip_valley_crossing": "tree row but no rip: valley crossing in the wrong direction",
    "no_rip_gradient_max": "tree row but no rip: above the maximum gradient limit",
    "no_rip_gradient_p90": "tree row but no rip: above the p90 gradient limit",
    "no_rip_short": "tree row but no rip: passage gap, or a rip piece shorter than the shortest "
                         "row",
    "postcut_rip_valley_crossing": "post-measurement trim on the rip: wrong valley crossing",
    "postcut_rip_gradient": "post-measurement trim on the rip: gradient",
}
# The reason of a wedge: each cell takes the reason of the dropped stretch whose ± row spacing/2
# strip contains it (later in the order wins); otherwise "between_bundles" (no row of any bundle
# ran here).
POSTCUT_ORDER = ("valley_crossing", "gradient", "tight_spacing", "spacing_wide", "banned", "base")
WEDGE_REASONS = ("between_bundles", "valley_crossing", "gradient_max", "gradient_p90", "short", "spacing_wide")
WEDGE_PRIORITY = [("short", ("short_run", "short_or_gap")), ("spacing_wide", ("spacing_wide",)),
            ("gradient_p90", ("gradient_p90",)), ("gradient_max", ("gradient_max",)),
            ("valley_crossing", ("valley_crossing",))]
# With wedge filling there are more reasons: an infill candidate dropped because of the minimum
# spacing or a headland (`tight_slot`), a strip beside a narrow infill headland or dropped for
# lack of approach space (`headland`), and the strip along the boundary (`boundary`, from
# the remaining `between_bundles` cells: the distance to the nearest row plus the distance to the
# boundary is below the row spacing, so the next offset would run outside).
WEDGE_REASONS_STAKEOUT = WEDGE_REASONS + ("tight_slot", "headland", "boundary")
WEDGE_PRIORITY_STAKEOUT = [("headland", ("headland",)), ("tight_slot", ("tight_slot",))] + WEDGE_PRIORITY
# Infill candidate points that the bundle build labelled conflict, short run, headland or gap: the
# looser spacing can open them (new candidate point). Points labelled for gradient, valley crossing
# or wide spacing are already counted as cuts of the bundle build.
NEW_BASE_LABELS = (1, 2, 3, 8)


# --- Parameters ----------------------------------------------------------------------------

def parameters(cfg):
    """Parameters computed from the configuration (lengths in m, gradients as ratios)."""
    def e(x):
        return float(k.value(cfg, x))
    row_spacing, tolerance = e("pattern.row_spacing_m"), e("metrics.row_spacing_tol_m")
    step = e("metrics.sampling_step_m")
    margin = e("bundle.design_margin_pct")
    return SimpleNamespace(
        row_spacing=row_spacing, tolerance=tolerance, tight=row_spacing - tolerance, wide=row_spacing + tolerance,
        turn_area=e("pattern.headland_multiplier") * max(e("equipment.max_width_m"),
                                               e("equipment.min_turning_radius_m")),
        min_row=e("pattern.min_row_length_m"),
        r_machine=e("equipment.min_turning_radius_m"),
        r_min=e("equipment.min_turning_radius_m") + e("bundle.curve_margin_m"),
        step=step, curve_k=max(1, int(round(e("bundle.curve_base_m") / step))),
        win=e("metrics.window_m"), gap=e("bundle.passage_gap_m"),
        max_offset_shift=e("block.max_offset_shift_m"), sigma=e("bundle.smoothing_sigma_m"),
        # above 10 km the equations lose numerical precision, and the line is straight anyway
        straightness=math.inf if e("bundle.straightness_m") > 1e4 else e("bundle.straightness_m"),
        extension=e("bundle.extension_m"),
        T_metrics=e("metrics.p90_max_pct"), Tm_metrics=e("metrics.max_max_pct"),
        T=(e("metrics.p90_max_pct") - margin) / 100.0,
        Tm=(e("metrics.max_max_pct") - margin) / 100.0,
        long_len=e("bundle.long_row_m"), contour_interval=e("bundle.candidate_contour_interval_m"),
        candidate_min=e("bundle.candidate_min_length_m"), trimmed=e("bundle.trimmed_m"),
        rounds=int(k.value(cfg, "bundle.post_metrics_rounds")),
        deadband=e("metrics.deadband_percent") / 100.0, axis_line=e("metrics.axis_distance_m"),
        skew=e("guidelines.skew_pct") / 100.0,
        search=k.BUNDLE_SEARCH_MULTIPLIER * row_spacing,
        steep=e("landform.warning_slope_pct"),
        slope_classes=[float(x) for x in k.value(cfg, "landform.slope_class_bounds_pct")],
        row_spacing_error_max=e("metrics.row_spacing_error_max_ratio"),
        machine_width=e("equipment.max_width_m"),
        # wedge filling: minimum spacing between an infill row and a row of another bundle (nan: none)
        wedge_min=e("bundle.wedge_min_spacing_m"),
        turn_area_half=row_spacing / 2.0,
        # switches: separate tree row and rip; no headland beside a foreign row; foreign spacing
        # in the bundle build
        fs=bool(k.value(cfg, "bundle.separate_tree_row_and_rip")),
        l1=bool(k.value(cfg, "bundle.no_headland_beside_foreign_row")),
        l3=bool(k.value(cfg, "bundle.foreign_spacing_in_bundle_build")),
        # the water rules only flag, the rip runs the whole tree row
        flag_only=bool(k.value(cfg, "bundle.water_rule_flag_only")))


# --- Geometry ------------------------------------------------------------------------------

def workable_stretch(v, workable, point=None):
    """The stretch of an open contour from its first to its last touch of the workable area
    (sampled every metre), so that bends outside the land do not turn the straight line. It is at
    least as long as the land is wide on average (√area, as far as the contour goes): a short
    touch says little about the direction. `point` (the keypoint) stays on the stretch even when
    it lies outside the area. A closed line, or one that misses the area, is returned whole."""
    if v.is_closed:
        return v
    s = np.linspace(0.0, v.length, max(int(v.length), 2) + 1)
    inside = np.flatnonzero(shapely.intersects(workable, shapely.line_interpolate_point(v, s)))
    if not len(inside):
        return v
    a, b = s[inside[0]], s[inside[-1]]
    if point is not None:
        t = v.project(Point(point))
        a, b = min(a, t), max(b, t)
    wider = max(0.0, math.sqrt(workable.area) - (b - a)) / 2.0
    return substring(v, max(0.0, a - wider), min(v.length, b + wider))


def straighten(p, closed, wave, point=None):
    """Straightening of the guideline (`bundle.straightness_m`): minimises the squared distance
    from the evenly spaced points p plus λ times the squared second differences, with
    λ = (wave / 2π)⁴ and wave in steps. A wave of that length keeps half its amplitude, one of
    half that length about 6%, and much longer ones stay. At finite values the wave of a ring is
    at most half its perimeter, otherwise the ring would shrink to a point. wave = inf: the
    straight line along the long axis of the points. The line keeps passing through `point`
    (keypoint, guide point). Input: p (n, 2), a ring without the repeated end. Output: (n, 2)."""
    n = len(p)
    if n < 5:
        return p
    if math.isinf(wave):
        centre = p.mean(axis=0)
        axis = np.linalg.svd(p - centre, full_matrices=False)[2][0]
        if (p[-1] - p[0]) @ axis < 0:    # keep the running direction of the contour
            axis = -axis
        h = (p - centre) @ axis
        if point is not None:    # shifted sideways onto the point
            d = np.asarray(point) - centre
            centre = centre + d - (d @ axis) * axis
        return np.outer(np.linspace(h.min(), h.max(), n), axis) + centre
    weight, target = np.ones(n), p.copy()
    if point is not None:
        i = int(np.argmin(np.hypot(p[:, 0] - point[0], p[:, 1] - point[1])))
        weight[i], target[i] = 1e7, point
    centre = target.mean(axis=0)    # projected coordinates are large: solve relative to the centre
    target = target - centre
    if closed:
        wave = min(wave, n / 2.0)
        D = sparse.diags([1.0, 1.0, -2.0, 1.0, 1.0], [-(n - 1), -1, 0, 1, n - 1], shape=(n, n))
    else:
        D = sparse.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(n - 2, n))
    A = (sparse.diags(weight) + (wave / (2.0 * math.pi)) ** 4 * (D.T @ D)).tocsc()
    return np.column_stack([spsolve(A, weight * target[:, j]) for j in range(2)]) + centre


def smooth_guide(v, P, workable=None, point=None):
    """Guideline: resampled at the step length, Gaussian smoothing along the line (σ =
    `bundle.smoothing_sigma_m`), straightening (`bundle.straightness_m`, 0 = off; through
    `point`), curve limit, and a straight extension of both ends (`bundle.extension_m`) so that
    the offset rows reach the workable area boundary (M-17). A fully straight line is fitted to
    the stretch on the land and extended across the whole of it."""
    extension = P.extension
    if math.isinf(P.straightness) and workable is not None:
        v = workable_stretch(v, workable, point)
        x0, y0, x1, y1 = workable.bounds
        extension = max(extension, math.hypot(x1 - x0, y1 - y0))
    closed = v.is_closed
    _, p = k.resample_again(v, P.step)
    if closed:
        p = p[:-1]
    sig = P.sigma / P.step
    p = np.column_stack([gaussian_filter1d(p[:, i], sig, mode="wrap" if closed else "nearest")
                         for i in range(2)])
    if P.straightness > 0:
        p = straighten(p, closed, P.straightness / P.step, point)
        closed = closed and math.isfinite(P.straightness)
    p = k.curve_limit(p, closed, P.r_min, P.curve_k)
    if closed:
        return LineString(np.vstack([p, p[:1]]))
    t0 = p[0] - p[min(5, len(p) - 1)]
    t1 = p[-1] - p[max(-6, -len(p))]
    t0 /= max(np.hypot(*t0), 1e-9)
    t1 /= max(np.hypot(*t1), 1e-9)
    return LineString(np.vstack([p[0] + extension * t0, p, p[-1] + extension * t1]))


def shifted(v, d, P):
    """Offset of the pieces of a row by d (d > 0: left = upslope, because the guideline is oriented
    upslope-left), with round joins; a sharp tip is rounded by the curve limit (H-23).
    Rounding noise can split the offset of a straight line into touching pieces: one row again."""
    output = []
    for g in k.pieces(shapely.line_merge(v.offset_curve(d, quad_segs=16, join_style="round"))):
        if g.length < P.min_row:
            continue
        closed = g.is_closed
        _, p = k.resample_again(g, P.step)
        if closed:
            p = p[:-1]
        p = k.curve_limit(p, closed, P.r_min, P.curve_k)
        output.append(LineString(np.vstack([p, p[:1]])) if closed else LineString(p))
    return output


class Status:
    """The placed rows (segment tree for distances) and headlands (polygon tree)."""

    def __init__(self, tight, foreign=True):
        self.tight = tight
        self.foreign = foreign      # its rows belong to other bundles (for the headland rule, L1)
        self.segments = []
        self.turn_area = []
        self._tree = self._f_tree_index = None

    def add_to(self, rows, turn_areas):
        for v in rows:
            c = shapely.get_coordinates(v)
            self.segments.append(shapely.linestrings(np.stack([c[:-1], c[1:]], axis=1)))
        self.turn_area += turn_areas
        self._tree = self._f_tree_index = None

    def trees(self):
        if self._tree is None and self.segments:
            self._tree = shapely.STRtree(np.concatenate(self.segments))
        if self._f_tree_index is None and self.turn_area:
            self._f_tree_index = shapely.STRtree(self.turn_area)
        return self._tree, self._f_tree_index

    def conflict(self, points):
        """True where the point is closer than row spacing − tolerance to a placed row, or in a headland."""
        output = np.zeros(len(points), dtype=bool)
        tree_index, f_tree_index = self.trees()
        if tree_index is not None:
            idx, d = tree_index.query_nearest(points, max_distance=self.tight, return_distance=True)
            output[idx[0][d < self.tight]] = True
        if f_tree_index is not None:
            idx = f_tree_index.query(points, predicate="intersects")
            output[idx[0]] = True
        return output

    def end_obstacle(self, approach, workable):
        """Only an accessible neighbouring row can supply the space to turn."""
        tree_index, f_tree_index = self.trees()
        if f_tree_index is not None and f_tree_index.query(approach, predicate="intersects").size:
            return "turn"
        if tree_index is not None:
            # A nearer row can be across a ditch while a second one is accessible.
            idx = tree_index.query(approach, predicate="dwithin", distance=self.tight)
            for j in idx[shapely.distance(approach, tree_index.geometries[idx]) < self.tight]:
                if not self.foreign:
                    return "turn"
                # Clearance still applies across a ditch, but that space is not available.
                link = shapely.shortest_line(approach, tree_index.geometries[j])
                if link.length == 0 or workable.covers(link):
                    return "foreign"
        return None


def gap_gradient_min(ds, P):
    """Pieces [(u, w)] (sorted): at least `bundle.passage_gap_m` between neighbours (both piece ends
    are shortened equally); pieces shorter than `pattern.min_row_length_m` are dropped."""
    ds = [list(x) for x in ds]
    for i in range(len(ds) - 1):
        rest = ds[i + 1][0] - ds[i][1]
        if rest < P.gap:
            half = (P.gap - rest) / 2.0
            ds[i][1] -= half
            ds[i + 1][0] += half
    return [(u, w) for u, w in ds if w - u >= P.min_row]


def curve_subtract(curves, trims):
    """Intervals [(a, b)] minus the cuts [(c0, c1)]; the remaining pieces, sorted."""
    output = []
    for a, b in curves:
        parts_list = [(a, b)]
        for c0, c1 in trims:
            new = []
            for x0, x1 in parts_list:
                if c1 <= x0 or c0 >= x1:
                    new.append((x0, x1))
                    continue
                if c0 > x0:
                    new.append((x0, c0))
                if c1 < x1:
                    new.append((c1, x1))
            parts_list = new
        output += parts_list
    return sorted(output)


def cut_curve(curves, u, w, P):
    """The rip intervals that fall on the tree row piece [u, w], measured from the piece start;
    those shorter than the shortest row are dropped."""
    output = []
    for a, b in curves:
        x0, x1 = max(a, u), min(b, w)
        if x1 - x0 >= P.min_row - 1e-9:
            output.append((x0 - u, x1 - u))
    return output


# --- Evaluating one row --------------------------------------------------------------------

def pieces_from_gradient(s, z, a, b, P, banned_kp=(), forbidden=None):
    """Pieces (u, v) with good windows on the inner stretch [a, b], and the centres of the dropped
    windows (max, p90). Window: centre c with c − window/2 ≥ a and c + window/2 ≤ b; gradient
    (z(c + h) − z(c − h)) / window. A piece is one run of good window centres [c1 − h, c2 + h]; if
    its p90 > T, the worst window drops out and the two sides become separate pieces."""
    h = P.win / 2.0
    reason = (s >= a + h - 1e-9) & (s <= b - h + 1e-9)
    c = s[reason]
    if c.size == 0:
        return [], np.array([]), np.array([])
    g = np.abs(np.interp(c + h, s, z) - np.interp(c - h, s, z)) / P.win
    bad_max = ~np.isfinite(g) | (g > P.Tm)
    for x in banned_kp:
        bad_max |= np.abs(c - x) <= h + P.step
    if forbidden is not None and forbidden.any():
        # a window must not cover a forbidden sample point (the piece ends before that stretch)
        cnt = np.concatenate([[0], np.cumsum(forbidden)])
        lo = np.searchsorted(s, c - h - 1e-6, side="left")
        hi = np.searchsorted(s, c + h + 1e-6, side="right")
        bad_max |= (cnt[hi] - cnt[lo]) > 0
    bad_p90 = np.zeros(c.size, dtype=bool)
    pieces = []
    stack_list = list(k.runs(~bad_max))
    while stack_list:
        i0, i1 = stack_list.pop()
        gg = g[i0:i1 + 1]
        if (c[i1] - c[i0]) + P.win < P.min_row:
            continue
        if np.percentile(gg, 90) <= P.T:
            pieces.append((c[i0] - h, c[i1] + h))
            continue
        j = i0 + int(np.argmax(gg))
        bad_p90[j] = True
        if j - 1 >= i0:
            stack_list.append((i0, j - 1))
        if j + 1 <= i1:
            stack_list.append((j + 1, i1))
    pieces.sort()
    return pieces, c[bad_max], c[bad_p90]


class Environment:
    def __init__(self, f, workable, valley, P, direction=None):
        self.direction = direction
        self.f = f
        self.workable = workable
        shapely.prepare(workable)
        self.valley = list(valley)
        self.P = P


def evaluate_row(ctx, parents, states, labels, previous=None, rips=None, ends=None):
    """Evaluate one offset row (the parent line pieces) against the placed rows.
    Returns (pieces [LineString], headlands [Polygon], cut lengths by reason). If the `rips` list
    is given, it gets one item per piece: the rip intervals measured from the piece start
    [(u, w)] (without a separate tree row and rip, the whole piece). If the `ends` list is given,
    it gets one [start, end] pair per piece: for an L1 end without a headland the line leading
    outwards (`_headland_at_ends`), otherwise None."""
    rows, turn_areas, trimmed = [], [], {}

    def mark_it(title, n):
        if n:
            trimmed[title] = trimmed.get(title, 0.0) + n * ctx.P.step

    for v in parents:
        n_row, n_turn = len(rows), len(turn_areas)
        lab = _evaluate_parent(ctx, v, states, rows, turn_areas, mark_it, previous, rips, ends)
        if lab is not None:
            labels.append((v, lab))
        # the next parent piece is evaluated against these too (sibling pieces at a tip)
        states[-1].add_to(rows[n_row:], turn_areas[n_turn:])
    return rows, turn_areas, trimmed


def _free_runs(workable, v, s, p, free):
    """Split free runs at excursions between stations, retaining collisions at both ends."""
    runs = k.runs(free)
    if not runs:
        return
    if workable.covers(v):
        yield from runs
        return
    xy = shapely.get_coordinates(v)
    at = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    for start, end in runs:
        stack = [(start, end)]
        while stack:
            a, b = stack.pop()
            if b <= a:
                continue
            # Keep the vertices. A chord can miss an excursion or cut a corner.
            i, j = np.searchsorted(at, [s[a], s[b]])
            trace = LineString(np.vstack((p[a], xy[i:j], p[b])))
            if workable.covers(trace):
                continue
            if b == a + 1:
                yield start, a
                start = b
            else:
                middle = (a + b) // 2
                stack.extend(((middle, b), (a, middle)))  # left half first
        yield start, end


def _trimmed_segments(ctx, v, lab, *, stat=None, new=None):
    """Map each cut inside the same working area used for drawing, including infill."""
    s, p = k.resample_again(v, ctx.P.step)
    codes = CUT_CODES
    if stat is not None:
        # Count surviving tree rows and rip gaps too. Only new slots count conflicts.
        codes = tuple(range(1 if new is not None else 2, 10)) + (RIP_CODES if ctx.P.fs else ())
    for code in codes:
        mask = lab == code
        if new is not None:
            mask &= new
        if not mask.any():
            continue
        reason = "tight_slot" if code == 1 else LABEL[code]
        if stat is not None:
            stat[reason] = stat.get(reason, 0.0) + float(mask.sum()) * ctx.P.step
        if code == 4 or code in RIP_CODES:
            continue
        for start, end in _free_runs(ctx.workable, v, s, p, mask):
            if end > start:
                yield reason, substring(v, float(s[start]), float(s[end]))


def _evaluate_parent(ctx, v, states, rows, turn_areas, mark_it, previous, rips=None, ends=None):
    P = ctx.P
    s, p = k.resample_again(v, P.step)
    is_inside = shapely.contains_xy(ctx.workable, p[:, 0], p[:, 1])
    if is_inside.sum() * P.step < P.min_row:
        return None
    lab = np.zeros(len(s), dtype=np.int8)
    points = shapely.points(p)
    collision = np.zeros(len(p), dtype=bool)
    idx = np.nonzero(is_inside)[0]
    for a in states:
        collision[idx] |= a.conflict(points[idx])
    n_s = len(s)

    def end_turn(i, last_free):
        """Whether the run end beyond which sample point i lies needs a headland (L1): not if a row
        of another bundle closes the run there (and no headland does); it does at the workable area
        boundary, at the end of the line, and on hitting a headland or a row of the same bundle."""
        if not P.l1 or i < 0 or i >= n_s:
            return True
        # A narrow gap can split a run even when the next station is free.
        # Only the approach up to the first field edge can affect this end.
        approach = substring(v, s[last_free], s[i])
        if is_inside[i] and ctx.workable.covers(approach):
            approach = points[i]
        else:
            outside = shapely.get_coordinates(approach.difference(ctx.workable))
            if len(outside):
                first = shapely.line_locate_point(approach, shapely.points(outside)).min()
                approach = substring(approach, 0., float(first))
        foreign = False
        for state in states:
            obstacle = state.end_obstacle(approach, ctx.workable)
            if obstacle == "turn":
                return True
            foreign |= obstacle == "foreign"
        return not foreign

    mark_it("conflict", int((is_inside & collision).sum()))
    lab[is_inside & collision] = 1
    z = ctx.f.z_xy(p[:, 0], p[:, 1])
    wide = np.zeros(len(p), dtype=bool)
    if previous:
        # within a bundle the spacing to the parent row (j ∓ 1) is at most row spacing + tolerance:
        # where the parent is farther (rounded tip, inside of a bend) there is no row
        best = np.full(len(idx), np.nan)
        for pp in previous:
            d_, is_facing_, _ = k.facing_foot(pp, points[idx])
            m_ = is_facing_ & (d_ <= P.search)
            best = np.where(m_ & ~(best <= d_), d_, best)
        wide[idx[best > P.wide - 0.05]] = True
    # with a separate rip: the side of a bad valley crossing that slopes towards the valley (over the
    # whole parent line); with `bundle.water_rule_flag_only` there is no forbidden side
    v_forbidden = toward_valley_forbidden(ctx, v, s, z) if P.fs and not P.flag_only else None
    for i0, i1 in _free_runs(ctx.workable, v, s, p, is_inside & ~collision):
        a, b = s[i0], s[i1]
        fut = (s >= a) & (s <= b)
        # a headland for each end (without L1, on both ends)
        turn_a = P.turn_area if end_turn(i0 - 1, i0) else 0.0
        turn_b = P.turn_area if end_turn(i1 + 1, i1) else 0.0
        if b - a < turn_a + turn_b + P.min_row:
            mark_it("short_run", int(fut.sum()))
            lab[fut] = 2
            continue
        lo, hi = a + turn_a, b - turn_b
        inner = (s >= lo) & (s <= hi)
        mark_it("headland", int((fut & ~inner).sum()))
        lab[fut & ~inner] = 3
        # wrong valley crossing (the row slopes towards the valley, step 07, M-E4 1.): the crossing
        # must not fall into a row piece
        rip_cut_starts = []
        for s0 in k.crossings(v, ctx.valley):
            if not (lo <= s0 <= hi):
                continue
            z0 = float(np.interp(s0, s, z))
            for s1 in (s0 - P.axis_line, s0 + P.axis_line):
                if s[0] <= s1 <= s[-1] and \
                        (z0 - float(np.interp(s1, s, z))) / P.axis_line < P.deadband:
                    rip_cut_starts.append(float(s0))
                    break
        if P.fs:
            _tree_row_and_rip(ctx, v, s, z, a, b, lo, hi, turn_a, turn_b, inner, wide, rip_cut_starts, v_forbidden, lab,
                           rows, rips, turn_areas, mark_it, ends)
            continue
        ds, rmax, rp90 = pieces_from_gradient(s, z, lo, hi, P, rip_cut_starts, wide)
        # at least the passage gap between two pieces
        ds = gap_gradient_min(ds, P)
        keep_mask = np.zeros(len(s), dtype=bool)
        n0 = len(rows)
        for u, w in ds:
            keep_mask |= (s >= u) & (s <= w)
            rows.append(substring(v, u, w))
            if rips is not None:
                rips.append([(0.0, rows[-1].length)])
        remainder = inner & ~keep_mask
        mx = np.zeros(len(s), dtype=bool)
        for c in rmax:
            mx |= np.abs(s - c) <= P.win / 2.0
        p9 = np.zeros(len(s), dtype=bool)
        for c in rp90:
            p9 |= np.abs(s - c) <= P.win / 2.0
        line_stakes = np.zeros(len(s), dtype=bool)
        for c in rip_cut_starts:
            line_stakes |= np.abs(s - c) <= P.win / 2.0 + P.step
        mark_it("valley_crossing", int((remainder & line_stakes).sum()))
        lab[keep_mask] = 4
        lab[remainder & line_stakes] = 5
        remainder &= ~line_stakes
        mark_it("spacing_wide", int((remainder & wide).sum()))
        lab[remainder & wide] = 9
        remainder &= ~wide
        lab[remainder & mx] = 6
        lab[remainder & ~mx & p9] = 7
        lab[remainder & ~mx & ~p9] = 8
        mark_it("gradient_max", int((remainder & mx).sum()))
        mark_it("gradient_p90", int((remainder & ~mx & p9).sum()))
        mark_it("short_or_gap", int((remainder & ~mx & ~p9).sum()))
        mark_it("row_line", int(keep_mask.sum()))
        if ds:
            ends_out = _headland_at_ends(v, a, b, turn_a, turn_b, ds[0][0], ds[-1][1], P, turn_areas)
            _add_ends(ends, len(rows) - n0, ends_out)
    return lab


def _line_coords(v, x0, x1):
    """Coordinates of the stretch [x0, x1] of line v (x1 ≤ x0: one point)."""
    return shapely.get_coordinates(substring(v, x0, max(x0, x1)))


def _add_ends(ends, n, ends_out):
    """The ends of the n pieces of one run into the `ends` list: the start of the first piece and the
    end of the last get the L1 data of the run end (`_headland_at_ends`); inner ends are passages
    (None)."""
    if ends is None or n <= 0:
        return
    new = [[None, None] for _ in range(n)]
    new[0][0], new[-1][1] = ends_out
    ends.extend(new)


def _headland_at_ends(v, a, b, turn_a, turn_b, u0, w1, P, turn_areas):
    """Headlands at both ends of the row (tree row), inside the run [a, b]. With L1 an end gets no
    headland if a row of another bundle closes the run there (turn_a / turn_b = 0) and the row end
    is less than one headland length from the run end; if it is farther, the row ends in open land
    and gets a headland. Returns [start, end]: for an end without a headland (L1) the line leading
    outwards, from the row end to the run end (coordinates, the first is the row end), otherwise
    None; after the post-measurement trim `l1_headland_postprocess` decides again from this."""
    ends, ends_out = [], [None, None]
    if turn_a > 0 or u0 - a >= P.turn_area - 1e-9:
        ends.append((u0 - P.turn_area, u0))
    else:
        ends_out[0] = _line_coords(v, a, u0)[::-1]
    if turn_b > 0 or b - w1 >= P.turn_area - 1e-9:
        ends.append((w1, w1 + P.turn_area))
    else:
        ends_out[1] = _line_coords(v, w1, b)
    for x0, x1 in ends:
        fs = substring(v, max(x0, a), min(x1, b))
        if fs.length > 0:
            turn_areas.append(fs.buffer(P.turn_area_half, cap_style="flat"))
    return ends_out


def toward_valley_forbidden(ctx, v, s, z):
    """With a separate rip (`bundle.separate_tree_row_and_rip`): the side of a wrong valley crossing
    that slopes towards the valley, as a mask on the sample points (s, z) of v. A side is bad if the
    line at `metrics.axis_distance_m` from the crossing is not lower by more than the deadband (the
    design rule, as for `rip_cut_starts`); on that side there is no rip for
    `metrics.axis_distance_m` + one sampling step, because from there the rip would lead water into
    the valley. Every crossing of v counts, also those outside the run (the rip end can lie beside
    the run end)."""
    P = ctx.P
    forbidden = np.zeros(len(s), dtype=bool)
    for s0 in k.crossings(v, ctx.valley):
        z0 = float(np.interp(s0, s, z))
        for s1, x0, x1 in ((s0 - P.axis_line, s0 - P.axis_line - P.step, s0),
                           (s0 + P.axis_line, s0, s0 + P.axis_line + P.step)):
            if s[0] <= s1 <= s[-1] and \
                    (z0 - float(np.interp(s1, s, z))) / P.axis_line < P.deadband:
                forbidden |= (s >= x0 - 1e-9) & (s <= x1 + 1e-9)
    return forbidden


def _tree_row_and_rip(ctx, v, s, z, a, b, lo, hi, turn_a, turn_b, inner, wide, rip_cut_starts, v_forbidden, lab, rows,
                   rips, turn_areas, mark_it, ends=None):
    """Separate tree row and rip on one free run (`bundle.separate_tree_row_and_rip`).

    Tree row: the inside of the run (without headlands) under the geometric rules: at most row
    spacing + tolerance from the parent row within the bundle (`wide`), passage gap, shortest row.
    Rip: on each tree row piece the usual trim (`pieces_from_gradient`: maximum gradient, p90, wrong
    valley crossing; passage gap, shortest row), so the rip always lies on the tree row. On the side
    of a wrong valley crossing that slopes towards the valley (`v_forbidden`,
    `toward_valley_forbidden`) there is no rip. The rip end snaps to the tree row end if it is less
    than one sampling step away (grid of the windowed evaluation). The headland is at both ends of
    the tree row; an inner break of the rip is a passage, not a headland."""
    P = ctx.P
    n = len(s)
    fd = []
    for i0, i1 in k.runs(inner & ~wide):
        u = lo if (i0 == 0 or not inner[i0 - 1]) else float(s[i0])
        w = hi if (i1 == n - 1 or not inner[i1 + 1]) else float(s[i1])
        fd.append((u, w))
    fd = gap_gradient_min(fd, P)
    tree_mask = np.zeros(n, dtype=bool)
    san = np.zeros(n, dtype=bool)
    mx = np.zeros(n, dtype=bool)
    p9 = np.zeros(n, dtype=bool)
    for u, w in fd:
        if P.flag_only:
            # the water rule only flags (`bundle.water_rule_flag_only`): the plough subsoils
            # everywhere under the tree row, the rip is the whole tree row piece
            ds, rmax, rp90 = [[u, w]], [], []
        else:
            ds, rmax, rp90 = pieces_from_gradient(s, z, u, w, P, rip_cut_starts, v_forbidden)
            ds = [list(x) for x in gap_gradient_min(ds, P)]
        if ds and ds[0][0] - u < P.step + 1e-9:
            ds[0][0] = u
        if ds and w - ds[-1][1] < P.step + 1e-9:
            ds[-1][1] = w
        tree_mask |= (s >= u) & (s <= w)
        rows.append(substring(v, u, w))
        if rips is not None:
            rips.append([(su - u, sw - u) for su, sw in ds])
        for su, sw in ds:
            san |= (s >= su) & (s <= sw)
        for c in rmax:
            mx |= np.abs(s - c) <= P.win / 2.0
        for c in rp90:
            p9 |= np.abs(s - c) <= P.win / 2.0
    line_stakes = v_forbidden.copy() if v_forbidden is not None else np.zeros(n, dtype=bool)
    for c in rip_cut_starts:
        line_stakes |= np.abs(s - c) <= P.win / 2.0 + P.step
    no_tree_row = inner & ~tree_mask
    mark_it("spacing_wide", int((no_tree_row & wide).sum()))
    lab[no_tree_row & wide] = 9
    mark_it("short_or_gap", int((no_tree_row & ~wide).sum()))
    lab[no_tree_row & ~wide] = 8
    mark_it("row_line", int((tree_mask & san).sum()))
    lab[tree_mask & san] = 4
    none = tree_mask & ~san
    for code, m in ((10, none & line_stakes), (11, none & ~line_stakes & mx), (12, none & ~line_stakes & ~mx & p9),
                   (13, none & ~line_stakes & ~mx & ~p9)):
        mark_it(LABEL[code], int(m.sum()))
        lab[m] = code
    if fd:
        ends_out = _headland_at_ends(v, a, b, turn_a, turn_b, fd[0][0], fd[-1][1], P, turn_areas)
        _add_ends(ends, len(fd), ends_out)


def build_bundle(ctx, guide, base, long_len):
    """One bundle from the guideline: j = 0, then +1, +2 … (upslope), then −1, −2 … (downslope), as
    long as the offset rows yield a piece (in the long phase: a long piece), at most up to
    `block.max_offset_shift_m` (M-18). Returns a dict (rows [(j, LineString)], headlands, cuts,
    length, length_long, labels, rips [rip intervals of the rows, `evaluate_row`], ends [L1 ends of
    the rows, `evaluate_row`])."""
    P = ctx.P
    local = Status(P.tight, foreign=False)
    empty_value = {"rows": [], "turn_areas": [], "trimmed": {}, "length": 0.0, "length_long": 0.0,
            "labels": [], "rips": [], "ends": []}
    output = {code_k: (list(v) if isinstance(v, list) else (dict(v) if isinstance(v, dict) else v))
          for code_k, v in empty_value.items()}

    def take_on(j, pieces, turn_areas, trimmed, labels, rips, ends):
        output["labels"] += [(j, v, lab) for v, lab in labels]
        output["rows"] += [(j, x) for x in pieces]
        output["rips"] += rips
        output["ends"] += ends
        output["turn_areas"] += turn_areas
        for title, h in trimmed.items():
            output["trimmed"][title] = output["trimmed"].get(title, 0.0) + h
        output["length"] += sum(x.length for x in pieces)
        output["length_long"] += sum(x.length for x in pieces if x.length > P.long_len)

    c0, s0, e0 = [], [], []
    d0, f0, v0 = evaluate_row(ctx, [guide], [base, local], c0, rips=s0, ends=e0)
    if not d0 or (long_len and max(x.length for x in d0) <= P.long_len):
        return empty_value
    take_on(0, d0, f0, v0, c0, s0, e0)
    for mark in (1, -1):
        parents, previous, j = [guide], d0, 0
        while abs(j + mark) * P.row_spacing <= P.max_offset_shift:
            j += mark
            parents = [x for v in parents for x in shifted(v, mark * P.row_spacing, P)]
            if not parents:
                break
            saving = (list(local.segments), list(local.turn_area))
            cj, rips_j, ends_j = [], [], []
            d, fsv, catchments_list = evaluate_row(ctx, parents, [base, local], cj, previous, rips=rips_j, ends=ends_j)
            if not d or (long_len and max(x.length for x in d) <= P.long_len):
                # the row does not join the bundle: restore the state
                local.segments, local.turn_area = saving
                local._tree = local._f_tree_index = None
                break
            take_on(j, d, fsv, catchments_list, cj, rips_j, ends_j)
            previous = d
    return output


def candidates(main_lns, workable, P):
    """The guideline candidates: contour pieces crossing the workable area over at least
    `bundle.candidate_min_length_m`, at levels `bundle.candidate_contour_interval_m` apart, smoothed
    and extended. Returns [(level, line)]."""
    m = k.rasterize_it(workable, main_lns) & np.isfinite(main_lns.z)
    if not m.any():
        return []
    zg = main_lns.z[m]
    sz0 = math.floor(zg.min() / P.contour_interval) * P.contour_interval + P.contour_interval
    output = []
    for sz in np.arange(sz0, zg.max(), P.contour_interval):
        for v in k.contours(main_lns, float(sz)):
            if v.intersection(workable).length >= P.candidate_min:
                output.append((float(sz), smooth_guide(v, P, workable)))
    return output


def rank(ctx, outcome, point_item="length"):
    """The original order by length, in an experiment with a bonus for direction.

    A break in the planned rip makes two separate water paths. In the first round of long rows only
    the rows counted in the length can give a bonus.
    """
    length = outcome[point_item]
    if ctx.direction is None or not length:
        return length
    for i, (_, v) in enumerate(outcome["rows"]):
        if point_item == "length_long" and v.length <= ctx.P.long_len:
            continue
        if not ctx.P.fs:
            length += ctx.direction(v)
            continue
        for left_side, right_side in outcome["rips"][i]:
            if right_side > left_side:
                piece = v if left_side == 0 and right_side >= v.length else substring(v, left_side, right_side)
                if piece.length > 0:
                    length += ctx.direction(piece)
    return length


def queue_up(ctx, mark, base, long_len=False):
    """The next guideline, taking into account the places taken meanwhile."""
    point_item = "length_long" if long_len else "length"

    def measure_it(i, ver):
        e = build_bundle(ctx, mark[i][1], base, long_len)
        return -round(rank(ctx, e, point_item), 3), i, ver, e

    if ctx.direction is not None:
        # With trimming the short measuring window can shift. The favourable length can even grow,
        # so an earlier value is not an upper bound.
        remained = set(range(len(mark)))
        while remained:
            negated, i, _, e = min(measure_it(j, 0) for j in remained)
            if -negated < ctx.P.min_row:
                return
            remained.remove(i)
            yield i, e
        return

    # The original length-based method updates a queue of earlier estimates.
    row_line = [measure_it(i, 0) for i in range(len(mark))]
    heapq.heapify(row_line)
    change_delta = 0
    while row_line:
        negated, i, ver, e = heapq.heappop(row_line)
        if -negated < ctx.P.min_row:
            return
        if ver != change_delta:
            heapq.heappush(row_line, measure_it(i, change_delta))
            continue
        yield i, e
        change_delta += 1


def design_it(ctx, main_lns, key_of, log):
    """Greedy placement of bundles. key_of: [(id, x, y)], the chosen keypoints and guide points.
    Returns a list of bundles (id, source, level, guide, rows, headlands, cuts, length, labels)."""
    P = ctx.P
    # L3 (`bundle.foreign_spacing_in_bundle_build`): `bundle.wedge_min_spacing_m` is already enough to
    # a row of another bundle; inside a bundle (`build_bundle`) it stays row spacing − tolerance
    base = Status(P.wedge_min if P.l3 else P.tight)
    bundles = []

    def deposit(source, level, guide, e):
        bundle_key = f"K{len(bundles) + 1}"
        bundles.append({"id": bundle_key, "source": source, "level": level, "guide": guide, **e})
        base.add_to([x for _, x in e["rows"]], e["turn_areas"])
        log(f"  {bundle_key} {source} (level {k.number(level, 2)} m): {len(e['rows'])} pieces, "
              f"{k.number(e['length'], 0)} m")

    # 1. the keylines (guidelines) through the chosen points; the one giving more row length first
    # (as in the long phase: a row joins a bundle only with a long piece)
    backward = []
    for pid, x, y in sorted(key_of):
        v = k.contour_through_point(main_lns, x, y)
        if v is None:
            log(f"  Warning: there is no contour through point {pid} (is it outside the DEM?)")
            continue
        guide = smooth_guide(v, P, ctx.workable, (x, y))
        off = guide.distance(Point(x, y))
        if P.straightness > 0 and off > 1.0:
            log(f"  Warning: the curve limit moved the guideline of point {pid} "
                f"{k.number(off, 1)} m away from the point")
        backward.append((pid, float(main_lns.z_xy(x, y)), guide))
    while backward:
        originates = sorted(((build_bundle(ctx, v, base, True), pid, sz, v) for pid, sz, v in backward),
                      key=lambda e: (-round(rank(ctx, e[0]), 3), e[1]))
        e, pid, sz, v = originates[0]
        if e["length"] > 0:
            deposit(f"keyline {pid}", sz, v, e)
        else:
            log(f"  Warning: no long row is left of the keyline through point {pid} (rows of other "
                  "bundles take its place, or the run is short): no bundle was made")
        backward = [x for x in backward if x[0] != pid]

    # 2. lazy greedy search over the contour candidates: phase 1 the length of long pieces (a row
    # joins a bundle only with a long piece), phase 2 the total new row length
    mark = candidates(main_lns, ctx.workable, P)
    log(f"  {len(mark)} guideline candidates (contour interval {k.number(P.contour_interval, 2)} m)")
    for hz in (True, False):
        for i, e in queue_up(ctx, mark, base, hz):
            deposit("contour" + (" (long)" if hz else ""), mark[i][0], mark[i][1], e)
    return bundles


# --- Wedge filling: infill rows ----------------------------------------------------------------

def full_pair(a, b, l3=False):
    """Whether the full row spacing rule (at least row spacing − tolerance) applies between two rows:
    same bundle, or neither is an infill row; otherwise the infill rule (at least
    `bundle.wedge_min_spacing_m`). With L3 (`bundle.foreign_spacing_in_bundle_build`) every pair from
    different bundles uses the infill rule."""
    if l3:
        return a["bundle"] == b["bundle"]
    return a["bundle"] == b["bundle"] or not (a.get("infill_row") or b.get("infill_row"))


def headland_half_width(P, infill_row):
    return min(P.row_spacing, P.wedge_min) / 2.0 if infill_row else P.turn_area_half


def wedge_fill(ctx, bundles, rows, P):
    """Infill rows that continue the pattern of the bundles. The bundles (`design_it`) and the final
    non-infill rows (`rows`, after the post-measurement trim) are given and do not change.

    Works ring by ring: in ring 0 each bundle fills what is missing in its own row slots (j in the
    range of the bundle build, by |j|, upslope first); in ring r each bundle steps one offset further
    out in both directions (j = j_max + r, j_min − r), as long as the offset yields a piece and
    |j| · row spacing ≤ `block.max_offset_shift_m`. A row is evaluated as in the bundle build
    (`evaluate_row`): rows of the own bundle conflict at row spacing − tolerance, rows of other
    bundles (their infill rows too) at `bundle.wedge_min_spacing_m`; every headland is forbidden; the
    wide spacing within a bundle is measured to row j ∓ 1, and a slot without such a parent row is
    skipped.

    Returns (infill rows [dict: bundle, k, geom, infill_row], new headlands {bundle: [Polygon]},
    length by reason at the new candidate points {reason: m}, dropped stretches
    [(bundle, k, reason, geom)])."""
    P2 = SimpleNamespace(**vars(P))
    P2.turn_area_half = headland_half_width(P, True)
    ctx2 = Environment(ctx.f, ctx.workable, ctx.valley, P2, ctx.direction)
    infill, stat, cut_list = [], {}, []
    new_turn_areas = {kt["id"]: [] for kt in bundles}
    status = {}
    for kt in bundles:
        js = [j for j, _ in kt["rows"]]
        status[kt["id"]] = {"parents": {0: [kt["guide"]]}, "lo": min(js), "hi": max(js),
                             "open": {1: True, -1: True},
                             "label": {(j, v.wkb): lab for j, v, lab in kt["labels"]}}

    def parents(bundle_key, guide, j):
        c = status[bundle_key]["parents"]
        if j not in c:
            mark = 1 if j > 0 else -1
            c[j] = [x for v in parents(bundle_key, guide, j - mark) for x in shifted(v, mark * P.row_spacing, P)]
        return c[j]

    def attempt(kt, j):
        bundle_key = kt["id"]
        sz = parents(bundle_key, kt["guide"], j)
        if not sz:
            return 0
        everything = rows + infill
        previous = None
        if j != 0:
            mark = 1 if j > 0 else -1
            previous = [s["geom"] for s in everything if s["bundle"] == bundle_key and s["k"] == -(j - mark)]
            if not previous:
                return 0
        foreign = Status(P.wedge_min)
        foreign.add_to([s["geom"] for s in everything if s["bundle"] != bundle_key],
                       [g for x in bundles for g in x["turn_areas"]]
                       + [g for code_k in sorted(new_turn_areas) for g in new_turn_areas[code_k]])
        own = Status(P.tight, foreign=False)
        own.add_to([s["geom"] for s in everything if s["bundle"] == bundle_key], [])
        labels, rip, end = [], [], []
        d, fsv, _ = evaluate_row(ctx2, sz, [foreign, own], labels, previous, rips=rip,
                                ends=end)
        infill.extend({"bundle": bundle_key, "k": -j, "geom": g, "infill_row": True, "rip": curve,
                    **({"l1_end": end_flags} if P.l1 else {})} for g, curve, end_flags in zip(d, rip, end))
        new_turn_areas[bundle_key] += fsv
        # statistics and dropped stretches at the new candidate points
        for v, lab in labels:
            base = status[bundle_key]["label"].get((j, v.wkb))
            new = np.ones(len(lab), dtype=bool) if base is None else np.isin(base, NEW_BASE_LABELS)
            for reason, piece in _trimmed_segments(ctx2, v, lab, stat=stat, new=new):
                cut_list.append((bundle_key, -j, reason, piece))
        return len(d)

    r = 0
    while True:
        for kt in bundles:
            a = status[kt["id"]]
            if r == 0:
                for j in sorted(range(a["lo"], a["hi"] + 1), key=lambda x: (abs(x), -x)):
                    attempt(kt, j)
                continue
            for mark in (1, -1):
                if not a["open"][mark]:
                    continue
                j = (a["hi"] if mark > 0 else a["lo"]) + mark * r
                if abs(j) * P.row_spacing > P.max_offset_shift or attempt(kt, j) == 0:
                    a["open"][mark] = False
        r += 1
        if not any(v for a in status.values() for v in a["open"].values()):
            break
    return infill, new_turn_areas, stat, cut_list


def infill_bundles(ctx, main_lns, bundles, rows, infill, new_turn_areas, P, log):
    """Infill bundles (wedge filling, second tool): new bundles from the contour candidates in the
    wedges left after the infill rows, with the lazy greedy choice of phase 2 of `design_it` (by
    total new row length), but only `bundle.wedge_min_spacing_m` from every existing row (infill rows
    too) and with the narrow infill headland. Every row of an infill bundle is an infill row. The new
    bundles go into the `bundles` list (`infill_bundle` = True, their headlands into
    `new_turn_areas`), the rows into the `infill` list. Returns length by reason over the evaluated
    row slots of the infill bundles (without conflict) {reason: m} and the dropped stretches
    [(bundle, k, reason, geom)]."""
    P2 = SimpleNamespace(**vars(P))
    P2.turn_area_half = headland_half_width(P, True)
    ctx2 = Environment(ctx.f, ctx.workable, ctx.valley, P2, ctx.direction)
    base = Status(P.wedge_min)
    base.add_to([s["geom"] for s in rows + infill],
                 [g for x in bundles for g in x["turn_areas"]]
                 + [g for code_k in sorted(new_turn_areas) for g in new_turn_areas[code_k]])
    stat, cut_list = {}, []
    mark = candidates(main_lns, ctx.workable, P)
    for i, e in queue_up(ctx2, mark, base):
        bundle_key = f"K{len(bundles) + 1}"
        bundles.append({"id": bundle_key, "source": "infill bundle (contour)", "level": mark[i][0],
                        "guide": mark[i][1], "rows": e["rows"], "turn_areas": [],
                        "labels": [], "trimmed": {}, "length": e["length"], "infill_bundle": True,
                        "rips": e["rips"], "ends": e["ends"]})
        new_turn_areas[bundle_key] = list(e["turn_areas"])
        infill.extend({"bundle": bundle_key, "k": -j, "geom": g, "infill_row": True, "rip": curve,
                    **({"l1_end": end_flags} if P.l1 else {})}
                   for (j, g), curve, end_flags in zip(e["rows"], e["rips"], e["ends"]))
        base.add_to([g for _, g in e["rows"]], e["turn_areas"])
        log(f"  {bundle_key} infill bundle (level {k.number(mark[i][0], 2)} m): {len(e['rows'])} pieces, "
              f"{k.number(e['length'], 0)} m")
        for j, v, lab in e["labels"]:
            for reason, piece in _trimmed_segments(ctx2, v, lab, stat=stat):
                cut_list.append((bundle_key, -int(j), reason, piece))
    return stat, cut_list


# --- Measurement and post-measurement trim --------------------------------------------------

def identify(rows):
    """Sort by (bundle, k, geometry) and assign ids: `<bundle>-k<±k>`, further pieces `.2`,
    `.3` …"""
    rows.sort(key=lambda x: (int(x["bundle"][1:]), x["k"], bool(x.get("infill_row")),
                              x["geom"].wkb))
    number = {}
    for s in rows:
        code_k = (s["bundle"], s["k"])
        number[code_k] = number.get(code_k, 0) + 1
        base = f"{s['bundle']}-{LETTER}{s['k']:+d}" if s["k"] else f"{s['bundle']}-{LETTER}0"
        s["id"] = base if number[code_k] == 1 else f"{base}.{number[code_k]}"
        for record in s.pop("new_turns", {}).values():
            record["row_id"] = s["id"]


def approach_gradient(line, surface, cfg):
    """Use the step 07 gradient limits on both the proposed line and the line as saved."""
    for part in (line, k._round_geom(line)):
        faults = k.row_metrics(surface, part, {}, cfg)["reasons"].split(";")
        if "max" in faults:
            return "gradient_max"
        if "p90" in faults:
            return "gradient_p90"
    return None


def to_measure(cfg, f, environment, rows, P, target):
    """Every row measured with the step 07 function (`row_metrics`), the facing spacing within the
    bundle to rows k − 1 and k + 1 separately (`bundle_spacings`), and the measuring points closer
    than row spacing − tolerance to another row or a piece of one (`tight`; between an infill row and
    a row of another bundle the limit is `bundle.wedge_min_spacing_m`, `full_pair`)."""
    geoms = [s["geom"] for s in rows]
    tree_index = shapely.STRtree(geoms)
    for i, s in enumerate(rows):
        L = s["geom"].length
        n = max(int(L // P.step), 1)
        points = shapely.line_interpolate_point(s["geom"], np.linspace(0.0, L, n + 1))
        sz = np.zeros(n + 1, dtype=bool)
        for j in tree_index.query(s["geom"], predicate="dwithin", distance=P.tight):
            if j != i:
                limit_dist = P.tight if full_pair(s, rows[j], P.l3) else P.wedge_min
                sz |= shapely.distance(geoms[j], points) < limit_dist - 1e-6
        s["tight"] = sz
    for s in rows:
        s["m"] = k.row_metrics(f, s["geom"], environment, cfg, target=target, ridge_side=False)
        the_rest = [(x["k"], x["geom"]) for x in rows if x["bundle"] == s["bundle"]]
        s["adj"] = k.bundle_spacings(s["geom"], s["k"], the_rest, P.step, P.search)
        s["reasons"] = [o for o in s["m"]["reasons"].split(";") if o and o != "short row"]
        if P.fs:
            # separate tree row and rip: geometric reasons on the tree row, water reasons on the rip pieces
            s["reasons"] = [o for o in s["reasons"] if o not in WATER_REASONS]
            L = s["geom"].length
            # if the water rule only flags, the rip is the whole tree row: its measurement is shared
            s["rip_metrics_list"] = [s["m"] if P.flag_only and u <= 1e-9 and w >= L - 1e-6 else
                           k.row_metrics(f, substring(s["geom"], u, w), environment, cfg, target=target,
                                       ridge_side=False) for u, w in s["rip"]]
            s["rip_reasons"] = [[o for o in m["reasons"].split(";") if o in WATER_REASONS]
                              for m in s["rip_metrics_list"]]
            if P.flag_only:
                # `bundle.water_rule_flag_only`: the water reasons are flags, not reasons (they do
                # not cut, and the row does not fail on them)
                s["rip_flag"], s["rip_reasons"] = s["rip_reasons"], [[] for _ in s["rip_metrics_list"]]


def nearer(adj):
    """Spacing within the bundle to the nearer neighbour (k − 1 or k + 1; NaN if neither faces the
    point): the post-measurement trim looks at this. Step 07 measures each side separately, with the
    `metrics.row_spacing_error_max_ratio` tolerance (see the module header)."""
    with np.errstate(invalid="ignore"):
        return np.fmin(adj[:, 0], adj[:, 1])


def base_bad(s, P):
    """The faulty measuring points of a non-infill row after wedge filling, and whether the row would
    fail by the step 07 bundle-mode rule: tight spacing anywhere, or wide spacing on either side
    (k − 1, k + 1) within the bundle over more than `metrics.row_spacing_error_max_ratio` of the
    length. A non-infill row meets this after the bundle build; if an infill row beside it breaks
    it, the infill row is cut."""
    with np.errstate(invalid="ignore"):
        bad = s["tight"] | np.any(s["adj"] > P.wide + 1e-6, axis=1)
    return bad, bool(s["tight"].any() or bad.mean() > P.row_spacing_error_max + 1e-9)


def base_error_points(rows, P):
    """The faulty measuring points of failing non-infill rows, as coordinates (`base_bad`): an infill
    row causes them (the non-infill row passed before)."""
    output = []
    for s in rows:
        if s.get("infill_row"):
            continue
        m, fails = base_bad(s, P)
        if fails:
            L = s["geom"].length
            sp = np.linspace(0.0, L, len(m))
            output.append(shapely.get_coordinates(
                shapely.line_interpolate_point(s["geom"], sp[m])))
    return np.vstack(output) if output else np.zeros((0, 2))


def _cut_ends(s, pcs, sp):
    """L1: the ends of the pieces left by the post-measurement trim (pcs: [(i0, i1)] sorted, sample
    points sp), as in the output of `_headland_at_ends`. An original row end keeps its data; a new end
    between two remaining pieces is a passage (None). A cut-off end (no remaining piece behind it):
    if the original end was an L1 end without a headland, its outward line grows by the cut stretch;
    if it had a headland, None (the headland stays where it was, as without L1). Without L1 (no
    `l1_end`) empty."""
    if "l1_end" not in s:
        return [None] * len(pcs)
    g, n = s["geom"], len(sp) - 1
    e0, e1 = s["l1_end"]
    output = []
    for j, (i0, i1) in enumerate(pcs):
        if i0 == 0:
            a = e0
        elif j > 0 or e0 is None:
            a = None
        else:
            a = np.vstack([_line_coords(g, 0.0, float(sp[i0]))[::-1], e0[1:]])
        if i1 == n:
            b = e1
        elif j < len(pcs) - 1 or e1 is None:
            b = None
        else:
            b = np.vstack([_line_coords(g, float(sp[i1]), float(sp[-1])), e1[1:]])
        output.append([a, b])
    return output


def headland_checks(rows, turn_areas, P):
    """Shared L1 clearance checks for choosing an approach and reserving the final headland."""
    tree = shapely.STRtree([s["geom"] for s in rows])
    existing = shapely.STRtree([g.buffer(-EPS_BOUNDARY_M) for g in turn_areas])
    added, centres = [], []
    distances = np.linspace(0., P.turn_area, max(int(math.ceil(P.turn_area / P.step)), 1) + 1)

    def blocked(i, middle, ignored=(), other=None):
        pt = shapely.line_interpolate_point(middle, distances)
        if existing.query(pt, predicate="intersects").size or any(shapely.intersects(f, pt).any() for f in added):
            return True
        # The export pass visits wide headlands before infill headlands, while the fitter
        # may have reserved a narrow one first. Protect both directions during fitting.
        if centres or other is not None:
            half = headland_half_width(P, rows[i].get("infill_row"))
            footprint = middle.buffer(half, cap_style="flat").buffer(-EPS_BOUNDARY_M)
            if any(shapely.intersects(footprint, c).any() for c in centres):
                return True
            if other is not None:
                opposite = other.buffer(half, cap_style="flat").buffer(-EPS_BOUNDARY_M)
                if (shapely.intersects(opposite, pt).any() or
                        shapely.intersects(footprint, shapely.line_interpolate_point(other, distances)).any()):
                    return True
        for j in tree.query(middle, predicate="dwithin", distance=P.tight):
            if j != i and j not in ignored:
                limit = P.tight if full_pair(rows[i], rows[j], P.l3) else P.wedge_min
                if (shapely.distance(rows[j]["geom"], pt) < limit - 1e-6).any():
                    return True
        return False

    def reserve(poly, middle=None):
        added.append(poly.buffer(-EPS_BOUNDARY_M))
        if middle is not None:
            centres.append(shapely.line_interpolate_point(middle, distances))

    return blocked, reserve


def l1_headland_postprocess(rows, turn_areas, P, infill_row):
    """L1 (`bundle.no_headland_beside_foreign_row`) after the final post-measurement trim: classify
    the row ends without a headland again with the design rule (`_headland_at_ends`). If an end is at
    least one headland length from the run end (from the foreign row), the row ends in open land and
    gets a headland: its centre line is the first headland length of the outward line, its width the
    row spacing (for an infill row the narrow infill headland). The headland keeps the design
    conflict rule (`Status.conflict`): every sample point of the centre line is at least row spacing −
    tolerance (for a foreign pair as `full_pair` says) from every other row, and not in another
    headland. If it would collide, no headland is made and the row gets `turn_area_conflict` (steps
    05–06 then exit with code 2). Only the rows selected by `infill_row` (non-infill rows are final
    after the bundle build trim, infill rows after the wedge filling trim).
    Returns the new headlands [(row, Polygon)]."""
    half = headland_half_width(P, infill_row)
    blocked, reserve = headland_checks(rows, turn_areas, P)
    new = []
    for i, s in enumerate(rows):
        if "l1_end" not in s or bool(s.get("infill_row")) != infill_row:
            continue
        for vi in (0, 1):
            c = s["l1_end"][vi]
            if c is None or len(c) < 2 or LineString(c).length < P.turn_area - 1e-9:
                continue
            middle = substring(LineString(c), 0.0, P.turn_area)
            if blocked(i, middle):
                s["turn_area_conflict"] = True
                continue
            poly = middle.buffer(half, cap_style="flat")
            new.append((s, poly))
            reserve(poly)
            s["l1_end"][vi] = None
    return new


def postcut_trim(rows, P, stat, infill_only=False, banned=None):
    """Post-measurement trim: cuts ± `bundle.trimmed_m` around a wrong valley crossing, a wide spacing
    within a bundle, a point closer than row spacing − tolerance to another row (or piece) and (if
    the row fails on gradient) a window above the limit; a remainder shorter than the shortest row is
    dropped too. After wedge filling (`infill_only`) only infill rows are cut: besides the above,
    their points closer than one step to the forbidden area (`banned`, headland), and their points
    within the in-bundle search distance of a faulty point of a non-infill row (`base_error_points`).
    Returns (new rows, cut stretches [(row, reason, LineString)])."""
    new, cut_out = [], []
    base_error = base_error_points(rows, P) if infill_only else np.zeros((0, 2))
    for s in rows:
        if infill_only and not s.get("infill_row"):
            new.append(s)
            continue
        g, L = s["geom"], s["geom"].length
        bad = [("valley_crossing", x["s_m"]) for x in s["m"]["crossings"]
                 if x["type_name"] == "valley" and x["bad"]]
        n = max(int(L // P.step), 1)
        sp = np.linspace(0.0, L, n + 1)
        with np.errstate(invalid="ignore"):
            bad += [("spacing_wide", float(sp[i]))
                      for i in np.nonzero(nearer(s["adj"]) > P.wide + 1e-6)[0]]
        bad += [("tight_spacing", float(sp[i])) for i in np.nonzero(s["tight"])[0]]
        if "p90" in s["reasons"] or "max" in s["reasons"]:
            bad += [("gradient", x["s_m"]) for x in s["m"]["segments"]
                      if abs(x["gradient_pct"]) > P.T_metrics]
        if infill_only:
            points = shapely.line_interpolate_point(g, sp)
            if banned is not None and "banned" in s["reasons"]:
                bad += [("banned", float(sp[i])) for i in
                          np.nonzero(shapely.distance(banned, points) < P.step)[0]]
            if len(base_error):
                d = shapely.distance(shapely.multipoints(base_error), points)
                bad += [("base", float(sp[i])) for i in np.nonzero(d < P.search)[0]]
        if not bad:
            new.append(s)
            continue
        forbidden = np.zeros(n + 1, dtype=bool)
        for _, x in bad:
            forbidden |= np.abs(sp - x) <= P.trimmed
        remained = 0.0
        good = np.zeros(n + 1, dtype=bool)
        pcs = [(i0, i1) for i0, i1 in k.runs(~forbidden) if sp[i1] - sp[i0] >= P.min_row]
        for (i0, i1), end_flags in zip(pcs, _cut_ends(s, pcs, sp)):
            u, w = sp[i0], sp[i1]
            new.append({"bundle": s["bundle"], "k": s["k"], "infill_row": s.get("infill_row", False),
                       "geom": substring(g, float(u), float(w)),
                       **({"l1_end": end_flags} if "l1_end" in s else {})})
            remained += w - u
            good[i0:i1 + 1] = True
        main_reason = sorted({o for o, _ in bad})
        for i0, i1 in k.runs(~good):
            if i1 > i0:
                # reason of a cut stretch: the first, in order, of the faults inside it
                contained = {o for o, x in bad if sp[i0] - 1e-6 <= x <= sp[i1] + 1e-6}
                reason = next((o for o in POSTCUT_ORDER if o in contained), main_reason[0])
                cut_out.append((s, "postcut_" + reason,
                                 substring(g, float(sp[i0]), float(sp[i1]))))
        stat["length_m"] += L - remained
        for o in main_reason:
            stat["reason_row_count"][o] = stat["reason_row_count"].get(o, 0) + 1
    return new, cut_out


def valley_crossing_cut(x0, x, P):
    """Post-measurement trim of the rip at a wrong valley crossing (x0: position of the crossing on
    the tree row, x: the step 07 crossing record): ± `bundle.trimmed_m`, and on the side sloping
    towards the valley at least `metrics.axis_distance_m` + one sampling step, as in the design
    (`toward_valley_forbidden`). A side is bad if its outward gradient is below the deadband or
    undefined (the rip is shorter than `metrics.axis_distance_m` from the crossing there). Returns
    (c0, c1)."""
    c0, c1 = x0 - P.trimmed, x0 + P.trimmed
    if not x["outward_backward_pct"] >= 100.0 * P.deadband:
        c0 = min(c0, x0 - P.axis_line - P.step)
    if not x["outward_forward_pct"] >= 100.0 * P.deadband:
        c1 = max(c1, x0 + P.axis_line + P.step)
    return c0, c1


def rip_end_toward_valley(m, curves, P):
    """Rip ends (curves: [(u, w)] from the tree row start) that lie on the side of a wrong valley
    crossing sloping towards the valley, closer than `metrics.axis_distance_m` to the crossing, by
    the step 07 rule on the tree row measurement (m): from there the rip would lead water into the
    valley. Returns the count."""
    hs, n_items = 100.0 * P.deadband, 0
    for x in m["crossings"]:
        if x["type_name"] != "valley" or not x["bad"]:
            continue
        for q, mark in ((x["outward_backward_pct"], -1.0), (x["outward_forward_pct"], 1.0)):
            if math.isfinite(q) and q < -hs:
                n_items += sum(1 for curve in curves for e in curve
                          if -1e-6 <= mark * (e - x["s_m"]) < P.axis_line - 1e-6)
    return n_items


def postcut_trim_fs(rows, P, stat, sstat, infill_only=False, banned=None):
    """Post-measurement trim with a separate tree row and rip (`bundle.separate_tree_row_and_rip`).

    Rip (water): a wrong valley crossing measured on its pieces (± `bundle.trimmed_m`, on the side
    sloping towards the valley at least `metrics.axis_distance_m` + one step, `valley_crossing_cut`)
    and (if the piece fails on gradient) a window above the limit ± `bundle.trimmed_m` drop out of
    the rip; the tree row stays there.
    Tree row (geometry): a wide spacing within a bundle and a point closer than row spacing −
    tolerance to another row or piece (for a foreign pair as `full_pair` says) drop out with ±
    `bundle.trimmed_m`; after wedge filling (`infill_only`) only the tree row of infill rows, with
    the two extra reasons of `postcut_trim` (headland, fault of a non-infill row). The rips of a cut
    tree row piece are cut to the piece; tree row and rip pieces shorter than the shortest row are
    dropped.
    Returns (new rows, cut tree row stretches [(row, reason, LineString)], cut rip stretches
    [(row, reason, LineString)])."""
    new, cut_out, rip_cut = [], [], []
    base_error = base_error_points(rows, P) if infill_only else np.zeros((0, 2))
    for s in rows:
        g, L = s["geom"], s["geom"].length
        # 1. the rip (water); if the water rule only flags (`bundle.water_rule_flag_only`), the rip
        # is not cut
        water = []
        for (u, _), m, reasons_k in zip(s["rip"], s["rip_metrics_list"], s["rip_reasons"]):
            if P.flag_only:
                break
            for x in m["crossings"]:
                if x["type_name"] == "valley" and x["bad"]:
                    water.append(("valley_crossing", *valley_crossing_cut(u + x["s_m"], x, P)))
            if "p90" in reasons_k or "max" in reasons_k:
                water += [("gradient", u + x["s_m"] - P.trimmed, u + x["s_m"] + P.trimmed)
                        for x in m["segments"] if abs(x["gradient_pct"]) > P.T_metrics]
        curves = list(s["rip"])
        if water:
            remained = [(a, b) for a, b in curve_subtract(curves, [(c0, c1) for _, c0, c1 in water])
                      if b - a >= P.min_row - 1e-9]
            for a, b in curve_subtract(curves, remained):
                if b - a > 1e-6:
                    contained = {o for o, c0, c1 in water if c0 <= b + 1e-6 and c1 >= a - 1e-6}
                    reason = "valley_crossing" if "valley_crossing" in contained else "gradient"
                    rip_cut.append((s, "postcut_rip_" + reason, substring(g, a, b)))
                    sstat["length_m"] += b - a
            for o in sorted({x[0] for x in water}):
                sstat["reason_row_count"][o] = sstat["reason_row_count"].get(o, 0) + 1
            curves = remained
        s["rip"] = curves
        # 2. the tree row (geometry)
        if infill_only and not s.get("infill_row"):
            new.append(s)
            continue
        n = max(int(L // P.step), 1)
        sp = np.linspace(0.0, L, n + 1)
        with np.errstate(invalid="ignore"):
            bad = [("spacing_wide", float(sp[i]))
                     for i in np.nonzero(nearer(s["adj"]) > P.wide + 1e-6)[0]]
        bad += [("tight_spacing", float(sp[i])) for i in np.nonzero(s["tight"])[0]]
        if infill_only:
            points = shapely.line_interpolate_point(g, sp)
            if banned is not None and "banned" in s["reasons"]:
                bad += [("banned", float(sp[i])) for i in
                          np.nonzero(shapely.distance(banned, points) < P.step)[0]]
            if len(base_error):
                d = shapely.distance(shapely.multipoints(base_error), points)
                bad += [("base", float(sp[i])) for i in np.nonzero(d < P.search)[0]]
        if not bad:
            new.append(s)
            continue
        forbidden = np.zeros(n + 1, dtype=bool)
        for _, x in bad:
            forbidden |= np.abs(sp - x) <= P.trimmed
        remained = 0.0
        good = np.zeros(n + 1, dtype=bool)
        pcs = [(i0, i1) for i0, i1 in k.runs(~forbidden) if sp[i1] - sp[i0] >= P.min_row]
        for (i0, i1), end_flags in zip(pcs, _cut_ends(s, pcs, sp)):
            u, w = sp[i0], sp[i1]
            new.append({"bundle": s["bundle"], "k": s["k"], "infill_row": s.get("infill_row", False),
                       "geom": substring(g, float(u), float(w)),
                       "rip": cut_curve(curves, float(u), float(w), P),
                       **({"l1_end": end_flags} if "l1_end" in s else {})})
            remained += w - u
            good[i0:i1 + 1] = True
        main_reason = sorted({o for o, _ in bad})
        for i0, i1 in k.runs(~good):
            if i1 > i0:
                contained = {o for o, x in bad if sp[i0] - 1e-6 <= x <= sp[i1] + 1e-6}
                reason = next((o for o in POSTCUT_ORDER if o in contained), main_reason[0])
                cut_out.append((s, "postcut_" + reason,
                                 substring(g, float(sp[i0]), float(sp[i1]))))
        stat["length_m"] += L - remained
        for o in main_reason:
            stat["reason_row_count"][o] = stat["reason_row_count"].get(o, 0) + 1
    return new, cut_out, rip_cut


def no_rip_segments(m, g0, g1, P):
    """The parts, with reasons [(a, b, reason)], of the stretch [g0, g1] of a tree row that has no
    rip, from the tree row measurement (`row_metrics`) and the design limits, per sample point, in
    the order of the design labels: `valley_crossing` (around a wrong-direction valley crossing,
    outward gradient below the deadband, ± window/2 + step, and on the side sloping towards the
    valley `metrics.axis_distance_m` + step, as in `toward_valley_forbidden`), `gradient_max` /
    `gradient_p90` (± window/2 around a window steeper than the design maximum / p90 limit),
    otherwise `short` (passage gap, or a rip piece shorter than the shortest row). Approximation: the
    design works on the parent line, the measurement on the tree row; the window grids can differ by
    at most one step."""
    hs, h = 100.0 * P.deadband, P.win / 2.0
    n = max(int(math.ceil((g1 - g0) / P.step)), 1)
    sp = np.linspace(g0, g1, n + 1)
    line_stakes = [x["s_m"] for x in m["crossings"] if x["type_name"] == "valley" and any(
        math.isfinite(q) and q < hs for q in (x["outward_backward_pct"],
                                              x["outward_forward_pct"]))]
    ab = [(x["s_m"], abs(x["gradient_pct"])) for x in m["segments"]
          if math.isfinite(x["gradient_pct"])]
    lab = np.full(n + 1, NO_RIP_REASONS.index("short"))
    for reason, middle, radius in (("gradient_p90", [c for c, e in ab if e > 100.0 * P.T], h),
                             ("gradient_max", [c for c, e in ab if e > 100.0 * P.Tm], h),
                             ("valley_crossing", line_stakes, h + P.step)):
        for c in middle:
            lab[np.abs(sp - c) <= radius + 1e-9] = NO_RIP_REASONS.index(reason)
    for x in m["crossings"]:
        if x["type_name"] != "valley":
            continue
        for q, mark in ((x["outward_backward_pct"], -1.0), (x["outward_forward_pct"], 1.0)):
            if math.isfinite(q) and q < hs:
                d = mark * (sp - x["s_m"])
                lab[(d >= -1e-9) & (d <= P.axis_line + P.step + 1e-9)] = \
                    NO_RIP_REASONS.index("valley_crossing")
    output = []
    limit_dist = np.nonzero(np.diff(lab))[0]
    front_end = g0
    for i in list(limit_dist) + [n]:
        finish_end = g1 if i == n else 0.5 * (sp[i] + sp[i + 1])
        output.append((front_end, finish_end, NO_RIP_REASONS[int(lab[i])]))
        front_end = finish_end
    return output


def toward_valley_segments(m, L, tt, deadband_pct):
    """The ± `metrics.axis_distance_m` stretch on the bad side of the wrong valley crossings (step
    07: outward gradient below the deadband) on the line: [(a, b)]. This is the part of the line
    that slopes towards the valley at the crossing."""
    output = []
    for x in m["crossings"]:
        if x["type_name"] != "valley" or not x["bad"]:
            continue
        for q, a, b in ((x["outward_backward_pct"], x["s_m"] - tt, x["s_m"]),
                        (x["outward_forward_pct"], x["s_m"], x["s_m"] + tt)):
            if math.isfinite(q) and q < -deadband_pct:
                a, b = max(0.0, a), min(L, b)
                if b > a:
                    output.append((a, b))
    return output


ROW_END_CLASS = {
    "headland": "the end is on a headland (within 1 m)",
    "beside_foreign_row": "no headland; a row of another bundle within row spacing − tolerance + 1.5 m",
    "passage": "no headland; another piece of the same row slot within 100 m (passage)",
    "beside_own_row": "no headland; another row of the same bundle within row spacing − tolerance "
                         "+ 1.5 m",
    "boundary": "no headland; the workable area boundary within 3 m",
    "in_open_area": "no headland; none of the above",
}


def row_ends(rows, turn_areas, workable, P):
    """The two end points of the rows (tree rows) with their class (ROW_END_CLASS, in that order):
    the report and the `row_ends` layer. Returns (records, points)."""
    from shapely.geometry import Point
    fsg = shapely.union_all(turn_areas) if turn_areas else None
    G = [s["geom"] for s in rows]
    tree_index = shapely.STRtree(G)
    boundary = workable.boundary
    recs, geo = [], []
    for i, s in enumerate(rows):
        c = shapely.get_coordinates(s["geom"])
        for vi, xy in enumerate((c[0], c[-1])):
            p = Point(xy)
            d_fs = float(p.distance(fsg)) if fsg is not None else math.inf
            near = [int(j) for j in tree_index.query(p, predicate="dwithin", distance=100.0)
                     if int(j) != i]

            def smallest_where(predicate_fn):
                return min((float(p.distance(G[j])) for j in near if predicate_fn(rows[j])),
                           default=math.inf)
            if d_fs < 1.0:
                o = "headland"
            elif smallest_where(lambda x: x["bundle"] != s["bundle"]) <= P.tight + 1.5:
                o = "beside_foreign_row"
            elif smallest_where(lambda x: x["bundle"] == s["bundle"] and x["k"] == s["k"]) < 100.0:
                o = "passage"
            elif smallest_where(lambda x: x["bundle"] == s["bundle"] and x["k"] != s["k"]) <= P.tight + 1.5:
                o = "beside_own_row"
            elif p.distance(boundary) < 3.0:
                o = "boundary"
            else:
                o = "in_open_area"
            recs.append({"row_id": s["id"], "end": vi, "class_id": o, "headland": o == "headland"})
            geo.append(p)
    return recs, geo


def minimal_spacings(rows):
    """Smallest distance (m) between two rows: in different row slots of one bundle, between two
    pieces of one row slot, and between rows of two bundles (within 40 m; None if none)."""
    G = [s["geom"] for s in rows]
    tree_index = shapely.STRtree(G)
    output = {"same_bundle": math.inf, "same_row_slot": math.inf, "foreign": math.inf}
    for i, g in enumerate(G):
        for j in tree_index.query(g, predicate="dwithin", distance=40.0):
            j = int(j)
            if j <= i:
                continue
            a, b = rows[i], rows[j]
            code_k = ("foreign" if a["bundle"] != b["bundle"] else
                  "same_row_slot" if a["k"] == b["k"] else "same_bundle")
            output[code_k] = min(output[code_k], float(g.distance(G[j])))
    return {code_k: (v if math.isfinite(v) else None) for code_k, v in output.items()}


def foreign_near_length(rows, P):
    """Row length (m) running closer to a row of another bundle than row spacing − tolerance, 18.75 m
    and 15 m (sampled every 1 m)."""
    boundaries = {"closer_than_row_spacing_tol": P.tight, "below_18.75_m": 18.75, "below_15_m": 15.0}
    output = {code_k: 0.0 for code_k in boundaries}
    for bundle_key in sorted({s["bundle"] for s in rows}):
        others = [s["geom"] for s in rows if s["bundle"] != bundle_key]
        if not others:
            continue
        other_union = shapely.union_all(others)
        for s in rows:
            if s["bundle"] != bundle_key:
                continue
            L = s["geom"].length
            n = max(int(L), 1)
            d = shapely.distance(other_union, shapely.line_interpolate_point(s["geom"],
                                                                     np.linspace(0, L, n + 1)))
            for code_k, h in boundaries.items():
                output[code_k] += float((d < h).sum()) * L / n
    return output


# --- Areas: row strip, headland, wedge -------------------------------------------------------

def class_name(slope, boundaries):
    lower = 0.0
    for h in boundaries:
        if slope < h:
            return f"{k.number(lower, 1)}–{k.number(h, 1)}%"
        lower = h
    return f"≥ {k.number(lower, 1)}%"


def areas(slope, workable, rows, turn_areas, cut_recs, cut_geoms, P, fill_mode=False):
    """Row strip, headland, wedge. Each wedge cell gets a reason (WEDGE_PRIORITY); wedge parts are
    the connected cells with the same reason; the class follows the mean slope of the part (≥
    `landform.warning_slope_pct`: dense strip, otherwise grass). With wedge filling (`fill_mode`)
    the reasons follow WEDGE_REASONS_STAKEOUT (`tight_slot`, `headland`, `boundary` too)."""
    from rasterio import features
    wedge_reasons, wedge_priority = (WEDGE_REASONS_STAKEOUT, WEDGE_PRIORITY_STAKEOUT) if fill_mode else (WEDGE_REASONS, WEDGE_PRIORITY)
    strip_zone = shapely.union_all([s["geom"].buffer(P.row_spacing / 2.0, cap_style="flat")
                             for s in rows]) if rows else shapely.Polygon()
    strip_zone = strip_zone.intersection(workable)
    fs = shapely.union_all(turn_areas).intersection(workable).difference(strip_zone) if turn_areas \
        else shapely.Polygon()
    wedge = workable.difference(strip_zone).difference(fs)
    slope_values = slope.z
    shape_hw, tr = slope_values.shape, slope.transform
    wedge_mask = features.rasterize([(wedge, 1)], out_shape=shape_hw, transform=tr, fill=0,
                             dtype="uint8").astype(bool) if not wedge.is_empty \
        else np.zeros(shape_hw, dtype=bool)
    code = np.zeros(shape_hw, dtype=np.int32)
    for title, reasons in wedge_priority:
        gg = [g.buffer(P.row_spacing / 2.0, cap_style="flat") for r, g in zip(cut_recs, cut_geoms)
              if r["reason"] in reasons]
        if gg:
            m = features.rasterize([(x, 1) for x in gg], out_shape=shape_hw, transform=tr, fill=0,
                                   dtype="uint8").astype(bool)
            code[m & wedge_mask] = wedge_reasons.index(title)
    if fill_mode and rows:
        # strip along the boundary: the distance to the nearest row plus the distance to the boundary
        # is below the row spacing (the next offset would run outside)
        ii, jj = np.nonzero(wedge_mask & (code == 0))
        if ii.size:
            xs = tr.c + tr.a * (jj + 0.5) + tr.b * (ii + 0.5)
            ys = tr.f + tr.d * (jj + 0.5) + tr.e * (ii + 0.5)
            pt = shapely.points(np.asarray(xs), np.asarray(ys))
            tree_index = shapely.STRtree([s["geom"] for s in rows])
            _, d_row = tree_index.query_nearest(pt, return_distance=True, all_matches=False)
            d_boundary = shapely.distance(workable.boundary, pt)
            h = d_row + d_boundary < P.row_spacing
            code[ii[h], jj[h]] = wedge_reasons.index("boundary")
    cell = abs(tr.a * tr.e)
    reason_cell = {o: float(((code == i) & wedge_mask).sum() * cell / 1e4) for i, o in enumerate(wedge_reasons)}
    finite_l = np.where(np.isfinite(slope_values), slope_values, -1.0)
    limit_dist = [0.0] + P.slope_classes + [math.inf]
    slope_cell = {}
    for a, b in zip(limit_dist[:-1], limit_dist[1:]):
        m = wedge_mask & (finite_l >= a) & (finite_l < b)
        slope_cell[class_name(a, P.slope_classes)] = float(m.sum() * cell / 1e4)
    slope_cell["no_data"] = float((wedge_mask & (finite_l < 0)).sum() * cell / 1e4)
    parts_list = []
    for geom, value in features.shapes(np.where(wedge_mask, code + 1, 0).astype(np.int32), mask=wedge_mask,
                                       transform=tr):
        g = shapely.geometry.shape(geom)
        if g.area >= 1.0:
            parts_list.append((g, wedge_reasons[int(value) - 1]))
    parts_list.sort(key=lambda x: (-round(x[0].area, 3), round(x[0].centroid.x, 3),
                               round(x[0].centroid.y, 3)))
    wedges = []
    if parts_list:
        lab = features.rasterize([(g, i + 1) for i, (g, _) in enumerate(parts_list)],
                                 out_shape=shape_hw, transform=tr, fill=0, dtype="int32")
        slope_mask = np.isfinite(slope_values) & (lab > 0)
        total_sum = np.bincount(lab[slope_mask], weights=slope_values[slope_mask], minlength=len(parts_list) + 1)
        n_items = np.bincount(lab[slope_mask], minlength=len(parts_list) + 1)
        for i, (g, reason) in enumerate(parts_list):
            avg_value = float(total_sum[i + 1] / n_items[i + 1]) if n_items[i + 1] else float("nan")
            wedges.append({"id": f"E{i + 1}", "geom": g, "area_m2": g.area,
                         "mean_slope_pct": avg_value,
                         "width_m": 2.0 * g.area / g.length if g.length else 0.0,
                         "class_id": "dense_strip" if avg_value >= P.steep else "grass",
                         "slope_class": class_name(avg_value, P.slope_classes)
                         if math.isfinite(avg_value) else "no_data", "reason": reason})
    return strip_zone, fs, wedge, wedges, {"by_reason_ha": reason_cell, "slope_class_ha": slope_cell,
                               "wedge_cells_ha": float(wedge_mask.sum() * cell / 1e4)}


def distribution(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return {"n_items": 0}
    return {"n_items": int(x.size), "min": float(x.min()), "p10": float(np.percentile(x, 10)),
            "p25": float(np.percentile(x, 25)), "median": float(np.median(x)),
            "p75": float(np.percentile(x, 75)), "p90": float(np.percentile(x, 90)),
            "max": float(x.max())}


def polygon_parts(g):
    return [x for x in shapely.get_parts(g) if x.geom_type == "Polygon" and x.area > 0.01] \
        if g is not None and not g.is_empty else []


def _headland_export(g):
    """The area and order are those of the original parts. Only the exported shape is simplified.

    Subtracting the row strip can leave an almost collinear middle vertex on the shared closing
    edge. Rounding to millimetres would turn it into a kink that shifts the end of a pass.
    Nearby parts must be simplified together so that they do not cut into each other.
    """
    parts_list = polygon_parts(g)
    if not parts_list:
        return []
    # With the same ring start the simplification sees the same closing edge.
    # 1 µm is a thousandth of the output grid; the noise on differing edges was at most 0.634 µm.
    base = shapely.MultiPolygon([shapely.normalize(x) for x in parts_list])
    clean = base.simplify(1e-6, preserve_topology=True)
    return [(x.area, shapely.normalize(y)) for x, y in
            zip(parts_list, shapely.get_parts(clean), strict=True)]


# --- Main program --------------------------------------------------------------------------

def main(argv=None):
    ap = k.base_cli("Steps 05–06 (main path): bundle pattern – long keyline rows in bundles, "
                           "headland, wedge, post-measurement trim.")
    arg = ap.parse_args(argv)
    return run_it(k.load_config(arg.config), arg.quiet)


def run_it(cfg, quiet=False, *, workable_edge_m=0., local=None, direction=None):
    path_of = k.file_paths(cfg)
    print_out = (lambda *a: None) if quiet else print

    def log(x):
        print_out(x)

    # 0. decision gate
    missing = k.missing_values(cfg, REQUIRED)   # bundle.wedge_min_spacing_m may also be nan
    kp_data, guide_pt_d = k.decision(cfg, "keypoints"), k.decision(cfg, "guide_points")
    if missing or (kp_data is None and guide_pt_d is None):
        message = []
        if missing:
            message.append("Decision needed: missing project value(s): " + ", ".join(missing) + ".")
        if kp_data is None and guide_pt_d is None:
            message.append("Decision needed: set decisions.keypoints or decisions.guide_points "
                          "(step 03).")
        open = ", ".join(missing) if missing else "keypoints"
        k.write_report(cfg, STEP, {"step": STEP, "code": k.CODE_DECISION_NEEDED,
                                   "open_decision": open,
                                   "config": k.config_digest(cfg, CONFIG_KEYS),
                                   "message": message})
        k.update_status(cfg, STEP, k.CODE_DECISION_NEEDED, [], CONFIG_KEYS, DECISION_KEYS,
                          [], {"message": message}, open)
        print("\n".join(message))
        return k.CODE_DECISION_NEEDED
    P = parameters(cfg)
    if P.row_spacing <= 0 or P.turn_area < 0 or P.tolerance < 0 or P.contour_interval <= 0 or P.step <= 0:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the row spacing, sampling step and candidate contour "
                                     "interval must be positive; the headland and tolerance must not be negative.")
    if P.straightness < 0:
        k.exit_with(k.CODE_BAD_INPUT, "Error: bundle.straightness_m must be 0 (off) or a positive length "
                                     f"(above 10 000 m: straight rows); it is {P.straightness}.")
    fill_mode = math.isfinite(P.wedge_min)
    if fill_mode and not (P.machine_width - 1e-9 <= P.wedge_min <= P.tight + 1e-9):
        k.exit_with(k.CODE_BAD_INPUT,
                f"Error: set bundle.wedge_min_spacing_m ({k.number(P.wedge_min, 2)} m) between the machine "
                f"width ({k.number(P.machine_width, 1)} m) and row spacing − tolerance "
                f"({k.number(P.tight, 2)} m), or to nan (no wedge filling).")
    if P.l3 and not fill_mode:
        k.exit_with(k.CODE_BAD_INPUT,
                "Error: bundle.foreign_spacing_in_bundle_build = true uses bundle.wedge_min_spacing_m "
                "as the spacing to a row of another bundle, but that is nan. Set a number or turn the "
                "key off.")
    if P.flag_only and not P.fs:
        k.exit_with(k.CODE_BAD_INPUT,
                "Error: bundle.water_rule_flag_only = true puts the rip on the whole tree row; this "
                "works only with a separate tree row and rip (bundle.separate_tree_row_and_rip = "
                "true). Turn that on too, or turn this key off.")
    # switches (any on: the report and the output get more fields)
    new_mode = P.fs or P.l1 or P.l3
    target = str(k.value(cfg, "block.target"))
    if target not in ("ridge", "valley"):
        k.exit_with(k.CODE_BAD_INPUT, f"Error: unknown block.target: {target!r}.")
    if target != "ridge":
        k.exit_with(k.CODE_BAD_INPUT,
                "Error: the bundle pattern only supports block.target = \"ridge\" (water moves from the "
                "valley towards the ridge; the valley crossing rule of the design is made for that). "
                "For \"valley\" use the block path (steps 05 and 06 with blocks).")

    # 1. inputs
    f = k.read_raster(cfg, path_of.work_dem)
    valley_dist = k.read_raster(cfg, path_of.valley_distance_raster)
    slope = k.read_raster(cfg, path_of.slope_raster)
    workable_g = k.geoms_list(k.read_layer(cfg, path_of.landform, "workable_area"))
    if not workable_g:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the {path_of.landform}|workable_area layer is empty.")
    excluded_g = k.geoms_list(k.read_layer(cfg, path_of.landform, "excluded_areas", mandatory=False))
    outer = k.read_excluded_layers(cfg)
    excluded_g += [outer] if outer is not None else []
    workable = shapely.union_all(workable_g)
    excluded = shapely.union_all(excluded_g) if excluded_g else None
    if excluded is not None and not excluded.is_empty:
        workable = workable.difference(excluded)
    valley = k.geoms_list(k.read_layer(cfg, path_of.landform, "valley_lines", mandatory=False))
    ridge = k.geoms_list(k.read_layer(cfg, path_of.landform, "ridge_lines", mandatory=False))
    key_of = []
    for decision_name, layer_name, d in (("keypoints", "keypoint_candidates", kp_data),
                           ("guide_points", "guide_point_candidates", guide_pt_d)):
        if not d:
            continue
        if not isinstance(d, list) or not all(isinstance(x, str) for x in d):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: decisions.{decision_name} must be a list of ids; "
                                         f"got: {d!r}.")
        df = k.read_layer(cfg, path_of.keypoint, layer_name)
        points = {str(r.id): r.geometry for r in df.itertuples()
                  if r.geometry is not None and not r.geometry.is_empty}
        unknown = [x for x in d if x not in points]
        if unknown:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: decisions.{decision_name} has an unknown id: "
                                         + ", ".join(unknown) + f" ({path_of.keypoint}|{layer_name}).")
        key_of += [(x, float(points[x].x), float(points[x].y)) for x in d]
    input_files = [path_of.work_dem, path_of.valley_distance_raster, path_of.slope_raster, f"{path_of.landform}|workable_area",
                 f"{path_of.landform}|excluded_areas", f"{path_of.landform}|valley_lines",
                 f"{path_of.landform}|ridge_lines", f"{path_of.keypoint}|keypoint_candidates",
                 f"{path_of.keypoint}|guide_point_candidates"]

    print_out(f"05–06. Bundle pattern: workable area {k.number(workable.area / 1e4, 2)} ha; row spacing "
         f"{k.number(P.row_spacing, 1)} m, tightest spacing {k.number(P.tight, 1)} m, headland "
         f"{k.number(P.turn_area, 1)} m, shortest row {k.number(P.min_row, 0)} m, curve limit "
         f"{k.number(P.r_min, 1)} m; design limit p90 ≤ {k.percent(100 * P.T)}, max ≤ "
         f"{k.percent(100 * P.Tm)} (the measurement uses {k.percent(P.T_metrics)} and "
         f"{k.percent(P.Tm_metrics)}).")

    # 2. design
    main_lns = k.skewed(f, valley_dist, P.skew) if P.skew > 0 else f
    # Experimental bundles must fit with the full machine width. The 2 mm margin covers storage
    # rounding. The coverage denominator stays the original workable area.
    plannable = workable
    if workable_edge_m:
        if not math.isfinite(workable_edge_m) or workable_edge_m < 0:
            k.exit_with(k.CODE_BAD_INPUT, "Error: set the machine edge to a finite, non-negative distance.")
        plannable = workable.buffer(-(workable_edge_m + .002) / math.cos(math.pi / 128), quad_segs=32)
        if plannable.is_empty:
            k.exit_with(k.CODE_CONDITION_FAILED, "Error: no plannable area is left after taking off the machine edge.")
    ctx = Environment(f, plannable if local is None else workable, valley, P, direction)
    bundles = design_it(ctx, main_lns, key_of, log)
    rows = [{"bundle": kt["id"], "k": -j, "geom": g, **({"rip": curve} if P.fs else {}),
              **({"l1_end": end_flags} if P.l1 else {})}
             for kt in bundles for (j, g), curve, end_flags in zip(kt["rows"], kt["rips"], kt["ends"])]
    if not rows:
        k.exit_with(k.CODE_CONDITION_FAILED, "No rows: not a single bundle fits in the workable area.")

    # 3. measure, cut the faulty places, measure again (at most bundle.post_metrics_rounds rounds)
    turn_areas = [g for kt in bundles for g in kt["turn_areas"]]
    banned_g = shapely.union_all(turn_areas + ([excluded] if excluded is not None else []))
    banned = banned_g.buffer(-EPS_BOUNDARY_M) if not banned_g.is_empty else None
    environment = {"valley_dist": valley_dist, "valley_lines": valley, "ridge_lines": ridge,
                 "banned": banned}
    identify(rows)
    after_cut = {"rounds": 0, "length_m": 0.0, "reason_row_count": {}}
    rip_trim = {"length_m": 0.0, "reason_row_count": {}}
    cut_out, rip_cut_out = [], []
    for round_i in range(P.rounds + 1):
        to_measure(cfg, f, environment, rows, P, target)
        with np.errstate(invalid="ignore"):
            good = all(not s["reasons"] and not (nearer(s["adj"]) > P.wide + 1e-6).any()
                     and not s["tight"].any() and not (P.fs and any(s["rip_reasons"]))
                     for s in rows)
        if round_i == P.rounds or good:
            break
        after_cut["rounds"] += 1
        if P.fs:
            rows, keyline_variants_geom, cut_rips = postcut_trim_fs(rows, P, after_cut, rip_trim)
            rip_cut_out += cut_rips
        else:
            rows, keyline_variants_geom = postcut_trim(rows, P, after_cut)
        cut_out += keyline_variants_geom
        identify(rows)
    # L1: after the trim, classify the row ends without a headland again (an end in open land gets a
    # headland; if that would collide, the row gets `turn_area_conflict`)
    postcut_fs = []
    if P.l1:
        postcut_fs = l1_headland_postprocess(rows, turn_areas, P, infill_row=False)
        bundle_num_id = {kt["id"]: kt for kt in bundles}
        for s, g in postcut_fs:
            bundle_num_id[s["bundle"]]["turn_areas"] = bundle_num_id[s["bundle"]]["turn_areas"] + [g]
        turn_areas = [g for kt in bundles for g in kt["turn_areas"]]
        banned_g = shapely.union_all(turn_areas + ([excluded] if excluded is not None else []))
        banned = banned_g.buffer(-EPS_BOUNDARY_M) if not banned_g.is_empty else None
        environment["banned"] = banned

    # 3b. wedge filling: infill rows (the other rows do not change), measure, trim the infill rows
    infill_cut, infill_stats, infill_bundle_stats, infill_cut_out = [], {}, {}, []
    extra_cut = {"rounds": 0, "length_m": 0.0, "reason_row_count": {}}
    if fill_mode:
        infill, new_turn_areas, infill_stats, infill_cut = wedge_fill(ctx, bundles, rows, P)
        log(f"  infill rows continuing the pattern of the bundles: {len(infill)} pieces, "
              f"{k.number(sum(x['geom'].length for x in infill), 0)} m")
        infill_bundle_stats, infill_bundle_cut = infill_bundles(ctx, main_lns, bundles, rows, infill, new_turn_areas, P, log)
        infill_cut += infill_bundle_cut
        for kt in bundles:
            kt["base_turn_areas"] = kt["turn_areas"]
            kt["turn_areas"] = kt["turn_areas"] + new_turn_areas[kt["id"]]
        turn_areas = [g for kt in bundles for g in kt["turn_areas"]]
        banned_g = shapely.union_all(turn_areas + ([excluded] if excluded is not None else []))
        banned = banned_g.buffer(-EPS_BOUNDARY_M) if not banned_g.is_empty else None
        environment["banned"] = banned
        log(f"  wedge filling total: {len(infill)} infill row pieces, "
              f"{k.number(sum(x['geom'].length for x in infill), 0)} m (minimum spacing to a row of "
              f"another bundle {k.number(P.wedge_min, 2)} m)")
        rows = rows + infill
        identify(rows)
        for round_i in range(P.rounds + 1):
            to_measure(cfg, f, environment, rows, P, target)
            with np.errstate(invalid="ignore"):
                good = all(not s["reasons"] and (not base_bad(s, P)[1] if not s.get("infill_row")
                                            else not (nearer(s["adj"]) > P.wide + 1e-6).any()
                                            and not s["tight"].any())
                         and not (P.fs and any(s["rip_reasons"])) for s in rows)
            if round_i == P.rounds or good:
                break
            extra_cut["rounds"] += 1
            if P.fs:
                rows, keyline_variants_geom, cut_rips = postcut_trim_fs(rows, P, extra_cut, rip_trim,
                                                   infill_only=True, banned=banned)
                rip_cut_out += cut_rips
            else:
                rows, keyline_variants_geom = postcut_trim(rows, P, extra_cut, infill_only=True,
                                           banned=banned)
            infill_cut_out += keyline_variants_geom
            identify(rows)
        if P.l1:
            new_fs = l1_headland_postprocess(rows, turn_areas, P, infill_row=True)
            for s, g in new_fs:
                new_turn_areas[s["bundle"]].append(g)
            postcut_fs += new_fs
        # the headland of a cut infill row does not stay: an infill headland is kept only if the end
        # of a remaining row lies on it
        ends = {}
        for s in rows:
            c = shapely.get_coordinates(s["geom"])
            ends.setdefault(s["bundle"], []).extend([c[0], c[-1]])
        for bundle_key in new_turn_areas:
            guide_pt = shapely.multipoints(np.array(ends[bundle_key])) if ends.get(bundle_key) else None
            new_turn_areas[bundle_key] = [g for g in new_turn_areas[bundle_key]
                             if guide_pt is not None and g.distance(guide_pt) < 0.5]
        for kt in bundles:
            kt["turn_areas"] = kt["base_turn_areas"] + new_turn_areas[kt["id"]]
        turn_areas = [g for kt in bundles for g in kt["turn_areas"]]
        banned_g = shapely.union_all(turn_areas + ([excluded] if excluded is not None else []))
        banned = banned_g.buffer(-EPS_BOUNDARY_M) if not banned_g.is_empty else None
        environment["banned"] = banned

    # The separate experiment works on the finished bundles. The original headlands are kept, and the
    # ones the trim makes necessary are checked again.
    if local is not None:
        import fix_locally
        rows, keyline_variants_geom = fix_locally.repair(rows, workable, P, _cut_ends, cut_curve, local)
        if local.get("new_turn_area") and P.turn_area > 0 and local["new_ends"]:
            rows, reserved = fix_locally.fit_approaches(
                rows, workable, P, local, headland_half_width, cut_curve, headland_checks(rows, turn_areas, P),
                lambda part: approach_gradient(part, f, cfg))
            cut_out += reserved
        if not rows:
            reasons = sorted({t["reason"] for t in local["trimming"] if t.get("reason")})
            detail = " Approach checks failed: " + ", ".join(reasons) + "." if reasons else ""
            k.exit_with(k.CODE_CONDITION_FAILED, "No tree row is left after the local repair." + detail)
        cut_out += keyline_variants_geom
        identify(rows)
        if P.l1:
            bundle_num_id = {kt["id"]: kt for kt in bundles}
            for infill_mark in (False, True):
                new_fs = l1_headland_postprocess(rows, turn_areas, P, infill_row=infill_mark)
                for s, g in new_fs:
                    kt = bundle_num_id[s["bundle"]]
                    kt["turn_areas"] = kt["turn_areas"] + [g]
                    turn_areas.append(g)
                postcut_fs += new_fs
            banned_g = shapely.union_all(turn_areas + ([excluded] if excluded is not None else []))
            banned = banned_g.buffer(-EPS_BOUNDARY_M) if not banned_g.is_empty else None
            environment["banned"] = banned
        to_measure(cfg, f, environment, rows, P, target)

    # 4. the bundle-mode row spacing rule of step 07
    geoms = [s["geom"] for s in rows]
    has_infill = any(s.get("infill_row") for s in rows) or P.l3
    if has_infill:
        complete, gentle = k.pair_filters([s["bundle"] for s in rows],
                                     [s.get("infill_row", False) for s in rows], P.l3)
        dists = k.row_spacing_points_filtered(geoms, P.row_spacing, complete, obstacle=banned)
        minimal = k.minimal_dists_filtered(geoms, P.tight + 1.0, complete)
        min_gentle = k.minimal_dists_filtered(geoms, P.wedge_min + 1.0, gentle)
    else:
        dists = k.row_spacing_points(geoms, P.row_spacing, obstacle=banned)
        minimal = k.minimal_dists(geoms, P.tight + 1.0)
        min_gentle = np.full(len(geoms), np.nan)
    for s, separation, min_spacing_val, min_gentle_val in zip(rows, dists, minimal, min_gentle):
        # with the fixed step of `row_spacing_points` (as in measure_rows), not the sampling step
        the_rest = [(x["k"], x["geom"]) for x in rows if x["bundle"] == s["bundle"]]
        spacings = k.bundle_spacings(s["geom"], s["k"], the_rest, k.ROW_SPACING_STEP_M, P.search)
        s["spacing_row"] = k.bundle_row_spacing_row(separation, spacings, P.row_spacing, P.tolerance)
        s["minimal_dist_m"] = float(min_spacing_val)
        s["minimal_gentle_m"] = float(min_gentle_val)
        if k.bundle_row_spacing_fails(s["spacing_row"], P.row_spacing_error_max, float(min_spacing_val), P.row_spacing, P.tolerance) or \
                (math.isfinite(min_gentle_val) and min_gentle_val < P.wedge_min - 1e-6):
            s["reasons"].append("row_spacing")
        if P.fs:
            # the water reasons of the rip pieces join those of the tree row (only then does it pass)
            s["reasons"] += [o for o in WATER_REASONS if any(o in x for x in s["rip_reasons"])]
        if s.get("turn_area_conflict"):
            # L1: the end that the trim moved into open land would get a headland, but it would collide
            s["reasons"].append("headland_collides")
        s["passed"] = not s["reasons"]

    # 5. dropped stretches, areas
    cut_recs, cut_geoms = [], []
    for kt in bundles:
        for j, v, lab in kt["labels"]:
            for reason, piece in _trimmed_segments(ctx, v, lab):
                cut_recs.append({"block_id": kt["id"], "k": -int(j), "reason": reason, "length_m": piece.length})
                cut_geoms.append(piece)
    for bundle_key, code_k, reason, g in infill_cut:
        cut_recs.append({"block_id": bundle_key, "k": code_k, "reason": reason, "length_m": g.length, "infill_row": True})
        cut_geoms.append(g)
    for s, reason, g in cut_out:
        cut_recs.append({"block_id": s["bundle"], "k": s["k"], "reason": reason, "length_m": g.length,
                         **({"infill_row": bool(s.get("infill_row"))} if fill_mode else {})})
        cut_geoms.append(g)
    for s, reason, g in infill_cut_out:
        cut_recs.append({"block_id": s["bundle"], "k": s["k"], "reason": reason, "length_m": g.length,
                        "infill_row": True})
        cut_geoms.append(g)
    if fill_mode:
        for r in cut_recs:
            r["infill_row"] = bool(r.get("infill_row", False))
    # The final list includes space lost when fitting a complete approach.
    strip_zone, fs, wedge, wedges, wedge_cell = areas(slope, workable, rows, turn_areas, cut_recs, cut_geoms, P,
                                                     fill_mode)

    # 6. summary
    L = np.array([s["m"]["length_m"] for s in rows])
    still_more = np.array([s["passed"] for s in rows], dtype=bool)
    summary_data = float(L.sum())
    same = k.nearly_same_rows(geoms, [s["id"] for s in rows])
    trimmed = {}
    for kt in bundles:
        for title, h in kt["trimmed"].items():
            if title != "row_line" and not title.startswith("no_rip_"):
                trimmed[title] = trimmed.get(title, 0.0) + h
    for s, reason, g in cut_out:
        trimmed[reason] = trimmed.get(reason, 0.0) + g.length
    adj = np.concatenate([s["adj"].ravel() for s in rows])
    adj = adj[np.isfinite(adj)]
    between, between_infill = [], []
    for s in rows:
        others = [x for x in rows if x["bundle"] != s["bundle"]]
        ngb_spacing = k.neighbor_spacings(s["geom"], [x["geom"] for x in others if full_pair(s, x, P.l3)],
                              P.step, 2 * P.row_spacing)
        between.append(ngb_spacing[np.isfinite(ngb_spacing)])
        gentle_g = [x["geom"] for x in others if not full_pair(s, x, P.l3)]
        if gentle_g:
            ngb_spacing = k.neighbor_spacings(s["geom"], gentle_g, P.step, 2 * P.row_spacing)
            between_infill.append(ngb_spacing[np.isfinite(ngb_spacing)])
    between = np.concatenate(between) if between else np.array([])
    between_infill = np.concatenate(between_infill) if between_infill else np.array([])
    long_len = float(L[L > P.long_len].sum())
    reason_stats_all = {}
    for s in rows:
        for o in s["reasons"]:
            st = reason_stats_all.setdefault(o, {"n_items": 0, "length_m": 0.0})
            st["n_items"] += 1
            st["length_m"] += s["m"]["length_m"]
    thresholds = [float(x) for x in (k.value(cfg, "metrics.sensitivity_thresholds_pct") or [])]
    sensitivity = k.threshold_sensitivity([{"length_m": s["m"]["length_m"], "p90_pct":
                                 s["m"]["p90_pct"], "max_pct": s["m"]["max_pct"],
                                 "reasons": s["reasons"]} for s in rows],
                               thresholds, P.T_metrics, P.Tm_metrics)
    wedge_class, wedge_reason = {}, {}
    for e in wedges:
        o = wedge_class.setdefault(e["class_id"], {"n_items": 0, "area_ha": 0.0})
        o["n_items"] += 1
        o["area_ha"] += e["area_m2"] / 1e4
        o = wedge_reason.setdefault(e["reason"], {"n_items": 0, "area_ha": 0.0, "dense_strip_ha": 0.0})
        o["n_items"] += 1
        o["area_ha"] += e["area_m2"] / 1e4
        o["dense_strip_ha"] += e["area_m2"] / 1e4 if e["class_id"] == "dense_strip" else 0.0
    bundle_mark, block_recs, block_geoms = [], [], []
    for kt in bundles:
        ss = [s for s in rows if s["bundle"] == kt["id"]]
        if not ss:
            continue
        merged_m = k.merged_metrics([s["m"] for s in ss])
        reasons_k = sorted({o for s in ss for o in s["reasons"]})
        g = shapely.union_all([s["geom"].buffer(P.row_spacing / 2, cap_style="flat")
                               for s in ss]).intersection(workable)
        x = {"id": kt["id"], "source": kt["source"], "level_m": kt["level"],
             "piece_count": len(ss), "row_slot_count": len({s["k"] for s in ss}),
             "k_min": min(s["k"] for s in ss), "k_max": max(s["k"] for s in ss),
             "row_length_m": sum(s["m"]["length_m"] for s in ss),
             "passed_length_m": sum(s["m"]["length_m"] for s in ss if s["passed"]),
             "area_ha": g.area / 1e4}
        bundle_mark.append(x)
        block_recs.append({"id": kt["id"], "guideline_id": "-", "direction": "-", "mode": k.BUNDLE_MODE,
                      "target": target, "boundary_reason": "-", "row_total": len(ss),
                      "row_length_m": x["row_length_m"], "p50_pct": merged_m["p50"],
                      "p90_pct": merged_m["p90"], "max_pct": merged_m["max"],
                      "correct_ratio": merged_m["correct_ratio"], "passed": not reasons_k,
                      "reasons": ";".join(reasons_k), "area_ha": x["area_ha"], "character_text": "-",
                      "proposal": "-"})
        block_geoms.append(g)
    min_R = [s["m"]["min_R_m"] for s in rows if math.isfinite(s["m"]["min_R_m"])]
    min_spacing_val = [s["minimal_dist_m"] for s in rows if math.isfinite(s["minimal_dist_m"])]
    dist_all = np.concatenate([np.asarray(t, dtype=float).ravel() for t in dists])
    dist_all = dist_all[np.isfinite(dist_all)]
    plan = {
        "workable_ha": workable.area / 1e4, "bundles_count": len(bundle_mark), "row_total": len(rows),
        "row_slots_count": len({(s["bundle"], s["k"]) for s in rows}),
        "row_length_m": summary_data,
        "unique_row_length_m": summary_data - sum(x["shared_length_m"] for x in same),
        "nearly_same_row_pairs": same,
        "passed_length_m": float(L[still_more].sum()),
        "passed_ratio": float(L[still_more].sum() / summary_data) if summary_data else float("nan"),
        "passed_count": int(still_more.sum()), "noncompliant_count": int((~still_more).sum()),
        "reasons": reason_stats_all,
        "row_length_distribution": distribution(L),
        "long_row_m": P.long_len, "in_long_rows_m": long_len,
        "in_long_rows_ratio": long_len / summary_data if summary_data else float("nan"),
        "length_strips_m": {f"{a}-{b}": float(L[(L >= a) & (L < b)].sum())
                          for a, b in ((0, 80), (80, 150), (150, 300), (300, 600),
                                       (600, 100000))},
        "row_strip_ha": strip_zone.area / 1e4, "headland_ha": fs.area / 1e4, "wedge_ha": wedge.area / 1e4,
        "wedge_slope_class_ha": wedge_cell["slope_class_ha"],
        "wedges_class": wedge_class, "wedges_by_reason": wedge_reason,
        "wedge_cells_by_reason_ha": wedge_cell["by_reason_ha"],
        "trimmed_length_m": trimmed, "post_metrics_cut": after_cut,
        "intra_bundle_spacing": {**distribution(adj),
                               "within_tol_ratio": float(((adj >= P.tight - 1e-6)
                                                              & (adj <= P.wide + 1e-6)).mean())
                               if adj.size else float("nan")},
        "inter_bundle_spacing": {**distribution(between),
                                "tight_count": int((between < P.tight - 1e-6).sum())},
        "all_opposite_spacings": {**distribution(dist_all),
                                 "tight_count": int((dist_all < P.tight - 1e-6).sum())},
        "minimal_dist_between_two_rows_m": float(min(min_spacing_val)) if min_spacing_val else None,
        "min_R_m": float(min(min_R)) if min_R else None,
        "threshold_sensitivity": sensitivity,
    }
    if fill_mode:
        ps = [s for s in rows if s.get("infill_row")]
        min_gentle_val = [s["minimal_gentle_m"] for s in rows if math.isfinite(s["minimal_gentle_m"])]
        infill_fs = [g for code_k in sorted(new_turn_areas) for g in new_turn_areas[code_k]]
        if_infill_fs_ha = shapely.union_all(infill_fs).intersection(workable).difference(strip_zone).area / 1e4 \
            if infill_fs else 0.0
        plan["infill_row"] = {
            "wedge_min_spacing_m": P.wedge_min, "n_items": len(ps),
            "length_m": float(sum(s["m"]["length_m"] for s in ps)),
            "row_slot_count": len({(s["bundle"], s["k"]) for s in ps}),
            "passed_count": int(sum(s["passed"] for s in ps)),
            "headland_ha": if_infill_fs_ha,
            "candidate_length_m_by_reason": {o: infill_stats[o] for o in sorted(infill_stats)},
            "infill_bundle_count": sum(1 for kt in bundles if kt.get("infill_bundle")),
            "in_infill_bundle_length_m": float(sum(s["m"]["length_m"] for s in ps if any(
                kt["id"] == s["bundle"] and kt.get("infill_bundle") for kt in bundles))),
            "infill_bundle_length_m_by_reason": {o: infill_bundle_stats[o] for o in sorted(infill_bundle_stats)},
            "post_metrics_cut": extra_cut,
            "minimal_dist_foreign_m": float(min(min_gentle_val)) if min_gentle_val else None,
            "foreign_spacing": {**distribution(between_infill),
                           "below_wedge_min_count": int((between_infill < P.wedge_min - 1e-6).sum())},
            "non_infill_length_m": float(sum(s["m"]["length_m"] for s in rows
                                            if not s.get("infill_row"))),
        }
    # 6b. the numbers of the switches (only if one is on)
    end_recs, end_geoms, rip_recs, rip_geoms, no_rip_recs, no_rip_geoms = [], [], [], [], [], []
    if new_mode:
        end_recs, end_geoms = row_ends(rows, turn_areas, workable, P)
        vo = {}
        for r in end_recs:
            vo[r["class_id"]] = vo.get(r["class_id"], 0) + 1
        plan["switches"] = {"separate_tree_row_and_rip": P.fs,
                             "no_headland_beside_foreign_row": P.l1,
                             "foreign_spacing_in_bundle_build": P.l3,
                             "water_rule_flag_only": P.flag_only}
        plan["row_ends"] = {
            "with_headland_count": sum(1 for r in end_recs if r["headland"]),
            "without_headland_count": sum(1 for r in end_recs if not r["headland"]),
            "count_by_class": {o: vo[o] for o in sorted(vo)},
            "class_meanings": dict(ROW_END_CLASS),
            # L1: headlands of row ends moved into open land by the post-measurement trim
            "post_trim_headland_count": len(postcut_fs),
            "post_trim_headland_conflicting_rows": sorted(s["id"] for s in rows
                                                        if s.get("turn_area_conflict"))}
        plan["minimal_spacing_m"] = minimal_spacings(rows)
        plan["near_foreign_row_length_m"] = foreign_near_length(rows, P)
    if P.fs:
        tree_row_L = float(sum(s["geom"].length for s in rows))
        rip_L, valley_tree_row, valley_rip_count, bad_vk, bad_window = 0.0, 0.0, 0, 0, 0.0
        rip_end_valleyward = 0
        rip_p90, rip_max = [], []
        no_rip_reason = {o: 0.0 for o in NO_RIP_REASONS}
        flag_only_length = {o: 0.0 for o in k.WATER_FLAG_REASONS}
        flag_only_count = {o: 0 for o in k.WATER_FLAG_REASONS}
        step_m = float(k.value(cfg, "metrics.sampling_step_m"))
        for s in rows:
            g, Ls = s["geom"], s["geom"].length
            for n_, ((u, w), m) in enumerate(zip(s["rip"], s["rip_metrics_list"]), 1):
                rip_recs.append({"id": f"{s['id']}-S{n_}", "row_id": s["id"],
                                 "block_id": s["bundle"], "k": s["k"], "length_m": w - u,
                                 **({"infill_row": bool(s.get("infill_row"))} if fill_mode else {})})
                rip_geoms.append(substring(g, u, w))
                rip_L += w - u
                bad_vk += int(m["valley_crossing_bad_count"])
                valley_rip_count += len(toward_valley_segments(m, w - u, P.axis_line,
                                                          100.0 * P.deadband))
                bad_window += step_m * sum(1 for x in m["segments"] if x["direction"] == "bad")
                rip_p90.append(m["p90_pct"])
                rip_max.append(m["max_pct"])
                if P.flag_only:
                    # flags of the water rules (`bundle.water_rule_flag_only`)
                    for a_, b_, o in k.water_flag_segments(m, w - u, cfg):
                        flag_only_length[o] += b_ - a_
                        flag_only_count[o] += 1
            rip_end_valleyward += rip_end_toward_valley(s["m"], s["rip"], P)
            for r0, r1 in curve_subtract([(0.0, Ls)], s["rip"]):
                if r1 - r0 <= 1e-3:
                    continue
                for g0, g1, reason in no_rip_segments(s["m"], r0, r1, P):
                    no_rip_reason[reason] += g1 - g0
                    no_rip_recs.append({"row_id": s["id"], "block_id": s["bundle"], "k": s["k"],
                                   "reason": reason, "length_m": g1 - g0,
                                   **({"infill_row": bool(s.get("infill_row"))} if fill_mode else {})})
                    no_rip_geoms.append(substring(g, g0, g1))
            # union of the overlapping stretches (complement of the complement)
            valley_lines_df = curve_subtract([(0.0, Ls)], curve_subtract([(0.0, Ls)], toward_valley_segments(
                s["m"], Ls, P.axis_line, 100.0 * P.deadband)))
            valley_tree_row += sum(b - a for a, b in valley_lines_df)
        design = {}
        for kt in bundles:
            for title, h in kt["trimmed"].items():
                if title.startswith("no_rip_"):
                    design[title] = design.get(title, 0.0) + h
        plan["tree_row_rip"] = {
            "tree_row_count": len(rows), "tree_row_length_m": tree_row_L,
            "rip_count": len(rip_recs), "rip_length_m": rip_L,
            "rip_ratio_in_tree_row": rip_L / tree_row_L if tree_row_L else float("nan"),
            "tree_row_without_rip_length_m": tree_row_L - rip_L,
            "tree_row_without_rip_length_m_by_reason": no_rip_reason,
            "tree_row_sloping_to_valley_length_m": valley_tree_row,
            "rip_sloping_to_valley_segment_count": valley_rip_count,
            "rip_end_toward_valley_count": rip_end_valleyward,
            "rip_bad_valley_crossing_count": bad_vk,
            "rip_wrong_direction_window_length_m": bad_window,
            "rip_p90_max_pct": float(np.nanmax(rip_p90)) if rip_p90 else None,
            "rip_max_max_pct": float(np.nanmax(rip_max)) if rip_max else None,
            "design_without_rip_length_m": {o: design[o] for o in sorted(design)},
            "post_metrics_cut_on_rip": dict(rip_trim),
            **({"water_flag": {
                "length_m": flag_only_length, "segment_count": flag_only_count,
                "remark": "bundle.water_rule_flag_only = true: the water rules do not cut, they only "
                              "flag stretches of the rip pieces (by the step 07 rules; toward_valley: the "
                              "metrics.axis_distance_m stretch on the bad side of a wrong valley crossing; "
                              "above_p90, above_max: measuring windows steeper than the limit, above_max "
                              "is part of above_p90)."}} if P.flag_only else {}),
            "remark": "The water rules (p90, maximum gradient, valley crossing) are measured on the "
                          "rip pieces; the gradient of the tree row is for information. The reason for "
                          "a stretch without rip comes from the tree row measurement (approximation, "
                          "no_rip layer)."}
        for x in bundle_mark:
            x["rip_length_m"] = float(sum(w - u for s in rows if s["bundle"] == x["id"]
                                          for u, w in s["rip"]))
    warnings_list = [
        "The share of passed rows here comes from the trimming: the stretches that fail the "
        "measurements were cut out and became passages or wedges. Judge the plan by row length, cut "
        "length by reason and wedge area, not by the pass rate."]
    for x in same:
        warnings_list.append(f"row pair with nearly the same geometry: {x['row_a']} and {x['row_b']}")
    code = k.CODE_DONE if still_more.all() else k.CODE_CONDITION_FAILED

    # 7. write (input of steps 07 and 09)
    crs = k.value(cfg, "project.crs")
    # with wedge filling `rows` and `trimmed_segments` also get an `infill_row` (0/1) field; without
    # it the schema is the basic one
    # with a separate tree row and rip, `rows` (the tree rows) also get a `rip_length_m` field
    row_schema = cut_schema = None
    rip_schema = no_rip_schema = None
    if fill_mode or P.fs:
        geomt, field_names = k.SCHEMA["pattern"]["rows"]
        row_schema = (geomt, {**field_names, **({"infill_row": "bool"} if fill_mode else {}),
                            **({"rip_length_m": "float"} if P.fs else {})})
    if fill_mode:
        geomt, field_names = k.SCHEMA["pattern"]["trimmed_segments"]
        cut_schema = (geomt, {**field_names, "infill_row": "bool"})
        geomt, field_names = k.SCHEMA["pattern"]["rips"]
        rip_schema = (geomt, {**field_names, "infill_row": "bool"})
        geomt, field_names = k.SCHEMA["pattern"]["no_rip"]
        no_rip_schema = (geomt, {**field_names, "infill_row": "bool"})
    k.write_gpkg(path_of.pattern, "rows",
              [{"id": s["id"], "block_id": s["bundle"], "mode": k.BUNDLE_MODE, "k": s["k"],
                "d_m": s["k"] * P.row_spacing, "length_m": s["geom"].length, "selected": True,
                **({"infill_row": bool(s.get("infill_row"))} if fill_mode else {}),
                **({"rip_length_m": sum(w - u for u, w in s["rip"])} if P.fs else {})}
               for s in rows], geoms, crs, schema=row_schema)
    # the switch layers; when switched off, a layer left by an earlier run becomes empty
    existing = set(k.gpkg_layers(path_of.pattern))
    if P.fs or "rips" in existing:
        k.write_gpkg(path_of.pattern, "rips", rip_recs, rip_geoms, crs, schema=rip_schema)
    if P.fs or "no_rip" in existing:
        k.write_gpkg(path_of.pattern, "no_rip", no_rip_recs, no_rip_geoms, crs, schema=no_rip_schema)
    if new_mode or "row_ends" in existing:
        k.write_gpkg(path_of.pattern, "row_ends", end_recs, end_geoms, crs)
    row_recs, row_geoms, occupied = [], [], shapely.Polygon()
    for kt in bundles:
        if not kt["turn_areas"]:
            continue
        g = shapely.union_all(kt["turn_areas"]).intersection(workable).difference(strip_zone) \
            .difference(occupied)
        occupied = shapely.union_all([occupied, g])
        for i, (area_val, shape_hw) in enumerate(_headland_export(g)):
            row_recs.append({"id": f"{kt['id']}-{LETTER}-F{i + 1}", "block_id": kt["id"],
                          "area_m2": area_val})
            row_geoms.append(shape_hw)
    k.write_gpkg(path_of.pattern, "headlands", row_recs, row_geoms, crs)
    k.write_gpkg(path_of.pattern, "remainder_patches",
              [{"id": e["id"], "block_id": "-", "area_m2": e["area_m2"],
                "width_m": e["width_m"]} for e in wedges], [e["geom"] for e in wedges], crs)
    k.write_gpkg(path_of.pattern, "wedges", [{code_k: e[code_k] for code_k in ("id", "reason", "class_id", "slope_class",
                                                       "mean_slope_pct", "area_m2",
                                                       "width_m")} for e in wedges],
              [e["geom"] for e in wedges], crs)
    k.write_gpkg(path_of.pattern, "trimmed_segments", cut_recs, cut_geoms, crs, schema=cut_schema)
    k.write_gpkg(path_of.pattern, "guideline_lines",
              [{"id": kt["id"], "source": kt["source"], "level_m": kt["level"]}
               for kt in bundles], [kt["guide"].intersection(workable.buffer(P.row_spacing))
                                    for kt in bundles], crs)
    k.write_gpkg(path_of.blocks, "blocks", block_recs, block_geoms, crs)
    removed = k.delete_status(cfg, OTHER_PATH)
    report = k.write_report(cfg, STEP, {
        "step": STEP, "code": code, "config": k.config_digest(cfg, CONFIG_KEYS),
        "parameters": {"headland_m": P.turn_area, "tightest_spacing_m": P.tight,
                        "intra_bundle_widest_spacing_m": P.wide, "curve_limit_m": P.r_min,
                        "design_p90_pct": 100 * P.T, "design_max_pct": 100 * P.Tm,
                        "skew_pct": 100 * P.skew,
                        "deadband_percent": 100 * P.deadband,
                        **({"wedge_min_spacing_m": P.wedge_min} if fill_mode else {})},
        "decisions": {"keypoints": kp_data, "guide_points": guide_pt_d},
        "plan": plan, "bundles": bundle_mark,
        "trim_reason_meanings": {o: REASON_TEXT.get(o, o) for o in sorted(trimmed)},
        "rows": [{"id": s["id"], "bundle": s["bundle"], "k": s["k"], "length_m": s["m"]["length_m"],
                   "p90_pct": s["m"]["p90_pct"], "max_pct": s["m"]["max_pct"],
                   "min_R_m": s["m"]["min_R_m"], "minimal_dist_m": s["minimal_dist_m"],
                   "passed": s["passed"], "reasons": s["reasons"],
                   **({"infill_row": bool(s.get("infill_row"))} if fill_mode else {}),
                   **({"rips": [{"u_m": u, "w_m": w, "p90_pct": m["p90_pct"],
                                   "max_pct": m["max_pct"],
                                   "valley_crossing_bad_count": m["valley_crossing_bad_count"],
                                   "reasons": o, **({"flags": j} if P.flag_only else {})}
                                  for (u, w), m, o, j in
                                  zip(s["rip"], s["rip_metrics_list"], s["rip_reasons"],
                                      s.get("rip_flag", s["rip_reasons"]))]}
                      if P.fs else {})} for s in rows],
        "warnings_list": warnings_list})
    k.update_status(cfg, STEP, code, input_files, CONFIG_KEYS, DECISION_KEYS,
                      [path_of.pattern, f"{path_of.blocks}|blocks", report],
                      {"bundles_count": plan["bundles_count"], "row_total": plan["row_total"],
                       "row_length_m": summary_data, "passed_ratio": plan["passed_ratio"],
                       "in_long_rows_ratio": plan["in_long_rows_ratio"],
                       "row_strip_ha": plan["row_strip_ha"], "headland_ha": plan["headland_ha"],
                       "wedge_ha": plan["wedge_ha"]}, None)

    # 8. summary for people
    print(f"Plan: {plan['bundles_count']} bundles, {plan['row_total']} rows "
          f"({plan['row_slots_count']} row slots), {k.number(summary_data, 0)} m of rows (unique "
          f"{k.number(plan['unique_row_length_m'], 0)} m); "
          f"{k.number(100 * plan['in_long_rows_ratio'], 0)}% of the row length in rows longer than "
          f"{k.number(P.long_len, 0)} m; row length p10/median/p90 {k.number(plan['row_length_distribution'].get('p10'), 0)}"
          f"/{k.number(plan['row_length_distribution'].get('median'), 0)}/"
          f"{k.number(plan['row_length_distribution'].get('p90'), 0)} m.")
    print(f"Area: row strips {k.number(plan['row_strip_ha'])} ha, headland "
          f"{k.number(plan['headland_ha'])} ha, wedge {k.number(plan['wedge_ha'])} ha (dense strip "
          f"{k.number(wedge_class.get('dense_strip', {}).get('area_ha', 0.0))} ha, grass "
          f"{k.number(wedge_class.get('grass', {}).get('area_ha', 0.0))} ha; the dense strip starts at "
          f"{k.percent(P.steep, 1)} slope, "
          f"{'/'.join(k.source(cfg, 'landform.warning_slope_pct'))}).")
    print("Wedge by slope class: " + ", ".join(
        f"{o} {k.number(v)} ha" for o, v in wedge_cell["slope_class_ha"].items() if v > 0) + ".")
    print("Cut length by reason: " + "; ".join(
        f"{REASON_TEXT.get(o, o)} {k.number(h, 0)} m" for o, h in sorted(trimmed.items(),
                                                                     key=lambda x: -x[1])) + ".")
    print(f"Post-measurement trim: {after_cut['rounds']} rounds, {k.number(after_cut['length_m'], 0)} m.")
    if fill_mode:
        x = plan["infill_row"]
        print(f"Wedge filling (minimum spacing between an infill row and a row of another bundle "
              f"{k.number(P.wedge_min, 2)} m): {x['n_items']} infill rows ({x['row_slot_count']} row slots), "
              f"{k.number(x['length_m'], 0)} m, of which {k.number(x['in_infill_bundle_length_m'], 0)} m "
              f"in {x['infill_bundle_count']} infill bundles; non-infill rows {k.number(x['non_infill_length_m'], 0)} m "
              f"(unchanged); infill headlands {k.number(x['headland_ha'])} ha; smallest "
              f"distance between an infill row and a row of another bundle "
              f"{k.number(x['minimal_dist_foreign_m'], 2) if x['minimal_dist_foreign_m'] is not None else '–'} m.")
        print("Infill candidate length at the new candidate points by reason: " + "; ".join(
            f"{'infill row' if o == 'row_line' else REASON_TEXT.get(o, o)} {k.number(h, 0)} m"
            for o, h in sorted(x["candidate_length_m_by_reason"].items(), key=lambda t: -t[1]))
              + f"; post-measurement trim {x['post_metrics_cut']['rounds']} rounds, "
              f"{k.number(x['post_metrics_cut']['length_m'], 0)} m.")
        print("Wedge by reason: " + ", ".join(
            f"{o} {k.number(v)} ha" for o, v in wedge_cell["by_reason_ha"].items() if v > 0) + ".")
    print(f"Row spacing: {k.number(plan['intra_bundle_spacing'].get('min'))}–"
          f"{k.number(plan['intra_bundle_spacing'].get('max'))} m within a bundle; between bundles at least "
          f"{k.number(plan['inter_bundle_spacing'].get('min') if not P.l3 else plan['minimal_spacing_m']['foreign'], 1)}"
          f" m (a wider gap is a wedge); smallest distance between two rows "
          f"{k.number(plan['minimal_dist_between_two_rows_m'], 2) if min_spacing_val else 'none within ' + k.number(P.tight + 1.0, 1) + ' m'}"
          f"{' m' if min_spacing_val else ''}; smallest curve radius {k.number(plan['min_R_m'], 1)} m "
          f"(machine: {k.number(P.r_machine, 1)} m).")
    if new_mode:
        sv, min_spacing_ = plan["row_ends"], plan["minimal_spacing_m"]
        print(f"Switches: separate tree row and rip {'yes' if P.fs else 'no'}; "
              f"no headland beside a foreign row {'yes' if P.l1 else 'no'}; foreign spacing in the "
              f"bundle build {'yes' if P.l3 else 'no'}"
              + (f" ({k.number(P.wedge_min, 2)} m)" if P.l3 else "")
              + f"; water rule only flags {'yes' if P.flag_only else 'no'}.")
        print(f"Row ends: {sv['with_headland_count']} with a headland, {sv['without_headland_count']} "
              "without (" + ", ".join(f"{o} {n}" for o, n in
                                               sv["count_by_class"].items()) + "). "
              f"Smallest spacing: within a bundle {k.number(min_spacing_['same_bundle'])} m, between rows of "
              f"two bundles {k.number(min_spacing_['foreign'])} m. Row length close to a row of another bundle: "
              + ", ".join(f"{code_k} {k.number(v, 0)} m" for code_k, v in
                          plan["near_foreign_row_length_m"].items()) + ".")
        if P.l1:
            print(f"Headlands after the post-measurement trim (L1, row ends moved into open land): "
                  f"{sv['post_trim_headland_count']}; would collide: "
                  + (", ".join(sv["post_trim_headland_conflicting_rows"]) or "none") + ".")
    if P.fs:
        x = plan["tree_row_rip"]
        print(f"Tree row and rip: tree row {x['tree_row_count']} pieces, {k.number(x['tree_row_length_m'], 0)} m; "
              f"rip {x['rip_count']} pieces, {k.number(x['rip_length_m'], 0)} m "
              f"({k.number(100 * x['rip_ratio_in_tree_row'], 1)}%); tree row without rip "
              f"{k.number(x['tree_row_without_rip_length_m'], 0)} m (" + ", ".join(
                  f"{o} {k.number(v, 0)} m" for o, v in
                  x["tree_row_without_rip_length_m_by_reason"].items()) + "); tree row sloping towards the valley "
              f"{k.number(x['tree_row_sloping_to_valley_length_m'], 0)} m (on the rip "
              f"{x['rip_sloping_to_valley_segment_count']} stretches, wrong valley crossings "
              f"{x['rip_bad_valley_crossing_count']}, rip ends on the side sloping towards the valley "
              f"{x['rip_end_toward_valley_count']}); highest rip p90 "
              f"{k.percent(x['rip_p90_max_pct'])}, highest rip gradient "
              f"{k.percent(x['rip_max_max_pct'])}.")
        if P.flag_only:
            j = x["water_flag"]["length_m"]
            print(f"The water rules only flag (bundle.water_rule_flag_only): the rip = the tree row; "
                  f"subsoiling sloping towards the valley {k.number(j['toward_valley'], 0)} m, above the "
                  f"p90 limit {k.number(j['above_p90'], 0)} m, above the maximum gradient limit "
                  f"{k.number(j['above_max'], 0)} m (on the rip, not cut).")
    print("Parameters (value; basis, rule): " + "; ".join(
        f"{code_k} = {k.value(cfg, code_k)} ({'/'.join(k.source(cfg, code_k))})"
        for code_k in k.expand_keys(cfg, ["bundle.*"])) + ".")
    for x in warnings_list:
        print(f"Warning: {x}")
    if removed:
        print("Status entries of the block path removed (this step overwrote their output): "
              + ", ".join(removed) + ".")
    print("====")
    print(f"Passed (step 07 bundle-mode rules): {plan['passed_count']} rows, "
          f"{k.number(100 * plan['passed_ratio'], 1)}% of row length; failed "
          f"{plan['noncompliant_count']} rows" + (": " + ", ".join(
              f"{s['id']} ({';'.join(s['reasons'])})" for s in rows if not s["passed"])
              if plan["noncompliant_count"] else "") + ".")
    print("Next: show the project owner the map (rows, wedges with class, trimmed segments) and the "
          "numbers above; then run step 07 (measure_rows).")
    print(f"Report: {report}. Code: {code}.")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
