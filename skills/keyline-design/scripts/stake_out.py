"""Stakeout plan: stake points with elevations on the guidelines and on the block baselines
(steps 04 and 09).

Input:
  K/guidelines.gpkg|start_lines; R/work-dem.tif; R/coverage.tif (an older project may lack it);
  R/valley-distance.tif (only for a skewed line and for bundle rows);
  K/landform.gpkg|valley_lines, |ridge_lines (for the crossings);
  without `--guidelines` also: K/blocks.gpkg|blocks and K/pattern.gpkg|rows (selected = 1, k = 0),
  and for bundle rows K/pattern.gpkg|guideline_lines (level_m);
  `--field <csv>`: field measurement (`line_id,seq_no,z_measured`, preferably with the issued `x,y`);
  keys: stakeout.*, guidelines.skew_pct; decisions: guideline_directions, keyline_length
  (optional; they filter the lines to stake).
Output:
  K/stakeout.gpkg: stake_points, baselines, and with a field measurement field_deviations;
  K/stakeout-stake_points.csv (`line_id,seq_no,x,y,z_plan_m`, decimal point);
  K/report/04-stakeout.json (`--guidelines`) or 09-stakeout.json; the status entry likewise.
Run (from the project root):
  bash <skill>/scripts/run.sh stake_out --config <project file> [--guidelines] [--field <csv>]
Exit code: 0 done; 1 bad input; 2 a condition failed (stake spacing, missing coverage or
  elevation, field deviation above the flag threshold).

Algorithm:
  1. Lines to stake: the decided guidelines (`common.decided_guideline_ids`: the lines in
     `guideline_directions`; before that decision, every line, but of the keylines only the
     variant chosen by `keyline_length`); without `--guidelines` also the selected k = 0
     rows: a straight or polyline row is a baseline (set out by bearing, `baselines` layer);
     a curved row is a contour, but if it lies on a staked guideline it is skipped
     (that line already has stakes, S-23).
  2. Stake positions per line: both ends and equal spacings in between, n = ⌈L / stake_spacing⌉
     segments (spacing = L / n ≤ stake_spacing); every valley and ridge crossing adds a stake,
     but if a regular stake is within MERGE_DIST_M, that stake takes the crossing type (so the
     spacing does not grow). A polyline baseline also has a stake at every kink.
     Sequence numbers start at 1. In the layer, chainage_m is the distance along the line
     from that first stake, before rounding the coordinates for the field instrument.
  3. z_dem_m comes from the working DEM (bilinear). z_plan_m: on a contour guideline the line's
     z_m; on a skewed one z_m + skew · (valley distance at the anchor − valley distance at the
     stake); on a curved k = 0 row the median of the DEM along the row (a contour); on a k = 0
     bundle row (the guideline of the bundle) the level_m of the guideline, when skewed
     level_m − skew · valley distance, and when straightened (`bundle.straightness_m` > 0)
     z_dem_m, because it is then no contour; on a baseline z_dem_m.
     Every cell with non-zero weight in the samples behind a stake's z_dem_m and behind the
     median of a curved row needs full smoothing coverage (3–4).
     If an elevation or the coverage is missing, the run stops before writing. For an older plan
     the coverage may stay unchecked, but both elevations must be finite.
  4. CSV for the field instrument.
  5. `--field`: difference = z_measured − z_dem; after subtracting the shared offset (the median
     of the differences), flag = |deviation| > stakeout.dem_deviation_flag_m; a flag gives code 2.
     When replacing an earlier measurement whose coordinate columns cannot be verified,
     give the issued x and y plan coordinates on the new, changed sheet too.
  6. With separate tree row and rip (`bundle.separate_tree_row_and_rip`; without `--guidelines`):
     the stake points still set out the tree row (the `rows` layer); the `stake_points` layer
     gets an `on_rip` field: is the stake on a rip (`pattern.gpkg|rips`) within RIP_TOL_M.
     The CSV does not change. With bundle rows and no `rips` layer the exit code is 1 (as in
     `measure_rows`). If the water rule is only a flag (`bundle.water_rule_flag_only`), the rip
     is the whole tree row, so every stake of the row is on the rip (`on_rip` = 1).

Notes:
  - Only decided lines get stakes: the keyline variant that was not chosen and the
    `below_ridge` line computed for comparison get none. Shapes: `references/steps.md`.
  - `baselines.direction_deg` is a mathematical angle (0° = east, counter-clockwise), as in the
    `blocks` layer; the `verification` field of a stake point also gives the compass bearing
    for the field instrument: (90° − direction_deg) mod 180°.
    A polyline has one direction per segment in the baselines layer. The azimuth for walking
    in increasing sequence order lies between 0 and 360°, and a kink lists both segments.
  - A curved k = 0 row lying on a staked guideline (SAME_LINE_TOL_M) gets no stakes of its
    own; the other curved k = 0 rows (for example from a new guideline) do.
  - A crossing is merged into a nearby regular stake (MERGE_DIST_M) so that the spacing does
    not exceed `stakeout.stake_spacing_m`.
  - Measurable conditions here: stake spacing, end points, presence of z_dem_m and z_plan_m,
    and the field deviation. An unknown (line_id, seq_no) pair in the field CSV is bad input
    (code 1).
"""
import csv
import hashlib
import json
import math
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import Point

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as k  # noqa: E402
import stake_clearance  # noqa: E402

MERGE_DIST_M = 0.5          # a crossing closer than this is merged into the regular stake
SAME_LINE_TOL_M = 0.5  # within this a curved k = 0 row lies on the guideline
DEM_SAMPLE_M = 1.0           # sampling step for the level of a curved k = 0 row
LEVELER = "with a level: z_plan ± 0.05 m"
COORDINATES = "by coordinates: straightened guideline, not a contour; z_plan is the ground"
RIP_TOL_M = 0.05         # within this a stake is on the rip (`on_rip`)
STAKE_HEADER = ["line_id", "seq_no", "x", "y", "z_plan_m"]
METRICS_BASE = {"line_id", "seq_no", "z_measured"}
CONFIG_KEYS = ["stakeout.*", "guidelines.skew_pct", "bundle.separate_tree_row_and_rip",
                  "bundle.water_rule_flag_only", "bundle.straightness_m"]
GAP_KEYS = ["pattern.row_spacing_m", "metrics.row_spacing_tol_m",
            "bundle.foreign_spacing_in_bundle_build", "bundle.wedge_min_spacing_m"]
DECISION_KEYS = ["keyline_length", "guideline_directions"]
CLOSING_NOTES = [
    "Stake out the keyline and every guideline with a level or a laser level "
    "(S-23, S-25); the line found in the field is the final one (S-20). A straightened bundle "
    "guideline (bundle.straightness_m > 0) is not a contour: set it out by coordinates.",
    "Only a site visit can judge the soil at a dam site and where water really runs (S-27).",
    "Row gradients and directions are calculated from the DEM; after the first rains, check the "
    "places where water collects.",
]


# --- Input -------------------------------------------------------------------------------

read_layer = k.read_layer
read_raster = k.read_raster
lines_geom = k.geoms_list


def number_or_nan(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return v


def line_to_stake(r):
    """Stake spacing is measured along one continuous line."""
    g = r.get("geometry")
    if not k.simple_open_line(g):
        k.exit_with(k.CODE_BAD_INPUT, "Error: stakeout needs a single valid, open line with "
                f"positive length and no self-intersection. Fix line {r['id']}.")
    return g


def start_lines(cfg, output):
    """The guidelines to stake: list[dict(line_id, geom, kind, z_m, anchor, below_ridge, skew)]."""
    df = read_layer(cfg, path_of(cfg).guidelines, "start_lines")
    previous = k.read_status(cfg)["steps"].get("04-guidelines")
    manifest = None if previous is None else previous["summary"].get("lines")
    decided = k.decided_guideline_ids(cfg, {str(r["id"]): (r.get("type_name"), r.get("variant"))
                                           for _, r in df.iterrows()})
    lines = []
    for _, r in df.iterrows():
        if str(r["id"]) not in decided:
            continue
        g = line_to_stake(r)
        z_m = number_or_nan(r.get("z_m"))
        if not math.isfinite(z_m):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: guideline {r['id']} has no z_m value.")
        # Step 04 sets this per line. The lowest line under a ridge, for example, is zero even
        # with a positive project setting. A missing value cannot be replaced by zero either.
        skew = r.get("skew_pct")
        if (not isinstance(skew, (float, int, np.floating, np.integer))
                or isinstance(skew, bool) or not 0 <= skew < math.inf):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: guideline {r['id']} needs a finite, "
                    "non-negative number in skew_pct.")
        # The producer rounds the percentage to four decimals. Only after checking that it
        # matches can the full-precision value be restored.
        type_name = r.get("type_name")
        if not isinstance(type_name, str) or type_name not in ("keyline", "guideline", "below_ridge"):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: missing or invalid line type ({r['id']}).")
        expected = 0. if type_name == "below_ridge" else float(k.value(cfg, "guidelines.skew_pct"))
        if skew != round(expected, 4):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: skew_pct of {r['id']} differs from the "
                    "step 04 setting. Check the guideline.")
        skew = expected
        anchor = (r.get("anchor_x"), r.get("anchor_y"))
        # Without an anchor, accept only a separately supplied contour with no step 04 record.
        if previous is None and skew == 0 and all(map(k.has_no_value, anchor)):
            anchor = None
        elif not all(isinstance(z, (float, int, np.floating, np.integer))
                     and not isinstance(z, bool) and math.isfinite(z) for z in anchor):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: guideline {r['id']} needs finite "
                    "anchor_x and anchor_y.")
        if manifest is not None:
            original = [s for s in manifest if s.get("id") == r["id"]]
            if len(original) != 1 or any(original[0].get(n) != r[n] for n in
                    ("type_name", "skew_pct", "anchor_x", "anchor_y", "z_m")):
                k.exit_with(k.CODE_BAD_INPUT, f"Error: the anchor or elevation data of {r['id']} "
                        "differs from the step 04 record.")
        lines.append({"line_id": str(r["id"]), "geom": g, "kind": "guidelines", "z_m": z_m,
                        "anchor": anchor, "below_ridge": type_name == "below_ridge",
                        "skew": float(skew),
                        "direction_deg": float("nan")})
    if not lines:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the {path_of(cfg).guidelines}|start_lines layer "
                                     "has no line that can be staked.")
    return lines


def coincides(g, kv_union):
    """The same test for skipping an already staked curved row, also used when re-measuring."""
    _, xy = k.resample_again(g, 2.0)
    return np.max(shapely.distance(shapely.points(xy), kv_union)) <= SAME_LINE_TOL_M


def stakeout_sources(cfg, paths, complete, coverage):
    """Stakeout and the status check decide the required layers from the same lines."""
    # Checking an earlier manifest must not treat a missing value as a contour either.
    skew = k.value(cfg, "guidelines.skew_pct")
    if not 0 <= skew < math.inf:
        k.exit_with(k.CODE_BAD_INPUT, "Error: guidelines.skew_pct must be a finite, non-negative number.")
    input_files = k.stakeout_base(paths, complete)
    if coverage:
        input_files.append(paths.coverage_raster)
    guideline_items = start_lines(cfg, None)
    if any(v["skew"] > 0 for v in guideline_items):
        input_files.append(paths.valley_distance_raster)
    if not complete:
        return input_files, guideline_items, []

    rows = read_layer(cfg, paths.pattern, "rows")
    if k.value(cfg, "bundle.separate_tree_row_and_rip") and (rows["mode"] == k.BUNDLE_MODE).any():
        input_files.append(f"{paths.pattern}|rips")
    selected = rows[(rows["selected"] == 1) & (rows["k"] == 0)]
    if selected.empty:
        k.exit_with(k.CODE_BAD_INPUT,
                f"Error: the {path_of(cfg).pattern}|rows layer has no selected (selected = 1) "
                "k = 0 row. Run step 06 with the block mode decision.")
    kv_union = shapely.union_all([v["geom"] for v in guideline_items])
    pattern = []
    for _, r in selected.iterrows():
        g = line_to_stake(r)
        skip_it = r["mode"] not in ("straight", "polyline") and coincides(g, kv_union)
        pattern.append((r, g, skip_it))
    # A bundle row that coincides with a guideline needs no separate bundle guideline.
    if any(r["mode"] == k.BUNDLE_MODE and not skip_it for r, _, skip_it in pattern):
        input_files.append(f"{paths.pattern}|guideline_lines")
        if skew > 0 and paths.valley_distance_raster not in input_files:
            input_files.append(paths.valley_distance_raster)
    return input_files, guideline_items, pattern


def skew_history(cfg, paths, steps, step, bundle):
    """Both stakeout branches work with the original skew."""
    key_of = "guidelines.skew_pct"
    names_list = ["04-guidelines", "04-stakeout", step]
    if bundle:
        names_list.append("05-bundles")
    for title in dict.fromkeys(names_list):
        report_it = paths.report_dir / (title+".json")
        if title not in steps:
            if report_it.exists():
                k.exit_with(k.CODE_BAD_INPUT, f"Error: the report of {title} exists but its status entry is missing.")
            continue
        e = steps[title]
        try:
            if title in ("04-guidelines", "05-bundles") and (e["status"] != "done" or e["open_decision"]):
                reason = f"needs a decision on {e['open_decision']}" if e.get("open_decision") else e["status"]
                k.exit_with(k.CODE_BAD_INPUT, f"Error: prerequisite {title} {reason}. "
                            f"Review the drawing checks in {report_it} and rerun {title} before stakeout.")
            matches = e["config_sha256"] == k.config_hash(cfg, e["config_keys"], e["decision_keys"])
            if matches and (title != step or "anchor_member_m" not in e["summary"]):
                continue
            if title in ("04-guidelines", "05-bundles"):
                raise ValueError  # The settings or decisions behind the drawing have changed.
            sheet = json.loads(report_it.read_bytes())
            if sheet["step"] != title or sheet["summary"] != e["summary"]:
                raise ValueError
            # The line selection, for example, may change between step 04 trials.
            # The rounded summary is enough only if the previous fingerprint is
            # reproduced exactly with the current skew.
            if not matches:
                values_list = {n: r["value"] for n, r in sheet["config"].items()}
                for name in GAP_KEYS:
                    item = sheet["config"].get(name, {})
                    if "exact" in item:
                        values_list[name] = float(item["exact"])
                values_list[key_of] = k.value(cfg, key_of)
                if k.values_hash(values_list, sheet["decisions"]) != e["config_sha256"]:
                    raise ValueError
        except (OSError, KeyError, ValueError, TypeError, AttributeError):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: the skew of {title} differs or cannot be verified. "
                    "Use a separate output folder for a new plan.")


def anchor_member(v, dem, valley_dist):
    """At step 04, z_m is the ground elevation at the anchor; for a bundle it is already skewed."""
    if (dem.z.shape != valley_dist.z.shape or dem.transform != valley_dist.transform
            or dem.crs != valley_dist.crs):
        k.exit_with(k.CODE_BAD_INPUT, "Error: the DEM and the valley distance grids differ.")
    if v["kind"] != "guidelines":
        return 0.
    d = valley_dist.z_xy(*v["anchor"])
    wide = v["skew"] / 100. * d
    if not 0 <= wide < math.inf:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: no valid valley distance at the anchor of {v['line_id']}.")
    return wide


def ridge_boundaries(dem, point_item):
    """The x,y of a ridge sample point is rounded too. The bounds of the possible levels come
    from the corners of the bilinear surface's grid rectangles clipped to the rounding square."""
    def axis_line(c, step, n_items):
        r = .00005 / abs(step)
        a, b = max(c-r, 0.), min(c+r, n_items-1.)
        return np.r_[a, np.arange(math.ceil(a), math.floor(b)+1), b]
    y, x = dem.pixel(*point_item)
    ny, nx = dem.z.shape
    z = k._bilinear(dem.z, axis_line(y, dem.transform.e, ny)[:, None], axis_line(x, dem.transform.a, nx))
    return float(np.nanmin(z)), float(np.nanmax(z))


def anchors(lines, dem, valley_dist, coverage):
    """Anchor terms for the four-decimal report. Compute with full precision."""
    base = [v for v in lines if v.get("anchor") is not None]
    mask_arr = ~np.isin(coverage.z, (3, 4)) if base and coverage is not None else None
    for v in base:
        point_item = v["anchor"]
        z = dem.z_xy(*point_item)
        # Step 04 gets the keypoint and guide points on a millimetre grid, and samples
        # the ridge point itself. z_m has four decimals everywhere.
        a, b = (ridge_boundaries(dem, point_item) if v.get("below_ridge") and math.isfinite(z) else (z, z))
        tolerance = .00005 + 32*math.ulp(z)
        if not math.isfinite(z) or not a-tolerance <= v["z_m"] <= b+tolerance:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: the DEM does not confirm z_m at the anchor of "
                    f"{v['line_id']}. Check step 04.")
        if mask_arr is not None and k._bilinear(mask_arr, *coverage.pixel(*point_item)) != 0:
            k.exit_with(k.CODE_CONDITION_FAILED, f"The DEM source coverage is incomplete at the anchor "
                    f"of {v['line_id']}. The stakeout is unchanged.")
    return {v["line_id"]: round(anchor_member(v, dem, valley_dist), 4) for v in base if v["skew"] > 0}


def manifest_mark(maps):
    """The map layer manifest also records absent optional layers. The field sheet has its own mark."""
    return hashlib.sha256(json.dumps(maps, sort_keys=True).encode("utf-8")).hexdigest()


ANCHOR_ERROR = "the anchor elevation term of a skewed line is missing or differs"


def matching_terms(summary_data, members):
    old = summary_data.get("anchor_member_m", {})
    return old == members and all(type(t) is float for t in old.values())


def manifest_error(cfg, paths, step, info, coverage=None, *, new=None):
    """The conditions come from the decisions and input geometry; an old manifest cannot drop them."""
    manifest = info.get("input_sha256")
    summary_data = info.get("summary")
    if not isinstance(manifest, dict) or not isinstance(summary_data, dict):
        return "the stakeout input manifest cannot be verified"
    if coverage is None:
        # A kept step 04 next to step 09. Older versions did not read the coverage grid,
        # even if preparation had written it. The active step 09 needs it now.
        stake = summary_data.get("stake_dem_coverage")
        coverage = isinstance(stake, dict) and stake.get("status") == "complete"
    try:
        base, guidelines, pattern = stakeout_sources(cfg, paths, step == "09-stakeout", coverage)
        skew_history(cfg, paths, k.read_status(cfg).get("steps", {}), step,
                            f"{paths.pattern}|guideline_lines" in base)
        members = {}
        if any(v["anchor"] is not None for v in guidelines):
            dem = read_raster(cfg, paths.work_dem)
            separation = read_raster(cfg, paths.valley_distance_raster) if paths.valley_distance_raster in base else None
            members = anchors(guidelines, dem, separation, k.read_coverage(cfg, dem, for_stakeout=True) if coverage else None)
    except (SystemExit, OSError, ValueError, KeyError, TypeError):
        return "the inputs the stakeout needs cannot be determined"
    grids = {str(paths.work_dem), str(paths.valley_distance_raster), str(paths.coverage_raster)}
    maps = {n: j for n, j in manifest.items() if n in grids or "|" in n}
    difference_value = set(map(str, base)) ^ maps.keys()
    if difference_value:
        return "the list of required stakeout inputs differs: " + ", ".join(sorted(difference_value))
    selectable = {f"{paths.landform}|valley_lines", f"{paths.landform}|ridge_lines"}
    key_of = "input_manifest_sha256"
    for n, j in maps.items():
        if not j and not (n in selectable and j is None):
            return f"a stakeout input has no fingerprint: {n}"
        # A field sheet may have been made with an older, incomplete DEM. After the DEM is
        # repaired, every stake is matched again; the original step 04 status stays stale.
        old_dem = n == str(paths.work_dem) and key_of not in summary_data
        if new is not None and not old_dem and new.get(n) != j:
            return f"an input of the kept stakeout is missing or has changed: {n}"
    # A field deleted from one copy must not turn a new entry into an old one.
    try:
        sheet = json.loads((paths.report_dir / (step + ".json")).read_text(encoding="utf-8"))
        if sheet["step"] != step or sheet["summary"] != summary_data:
            return "the stakeout report and the status differ"
        for r, g, _ in pattern:
            if r["mode"] in ("straight", "polyline") and (kinks := base_breaks(g)):
                directions = [v.get("segments") for v in sheet["lines"] if v["line_id"] == str(r["id"])]
                if len(directions) != 1 or len(directions[0] or []) != len(kinks) + 1:
                    return f"the segment directions of a polyline baseline are missing ({r['id']})"
        if key_of in summary_data:
            if summary_data[key_of] != manifest_mark(maps):
                return "the fingerprint of the stakeout map manifest differs"
        else:
            # For an old manifest, a recorded crossing proves that the layer was used.
            for layer_name, title in (("ridge_lines", "ridge_count"), ("valley_lines", "valley_count")):
                if (maps[f"{paths.landform}|{layer_name}"] is None
                        and any(v[title] for v in sheet["lines"])):
                    return f"the layer behind the old stakes has no fingerprint: {layer_name}"
    except (OSError, ValueError, TypeError, KeyError):
        return "the report of the stakeout manifest cannot be verified"
    # With an old formula, check all other inputs first.
    if not matching_terms(summary_data, members):
        return ANCHOR_ERROR
    return None


def k0_rows(cfg, dem, pattern, coverage, guide):
    """The selected k = 0 rows: baselines (straight, polyline) and curved contours.
    Returns (lines, skipped_ids, number of median samples of the curved rows)."""
    blocks = read_layer(cfg, path_of(cfg).blocks, "blocks")
    direction = {str(b["id"]): number_or_nan(b.get("direction_deg")) for _, b in blocks.iterrows()}
    guide_level, bundle_skew = {}, float(k.value(cfg, "guidelines.skew_pct"))
    if guide:
        guide_level = {str(r["id"]): float(r["level_m"]) for _, r in
                        read_layer(cfg, path_of(cfg).pattern, "guideline_lines").iterrows()}
    lines, skipped_items = [], []
    patterns = 0
    mask_arr = None if coverage is None else ~np.isin(coverage.z, (3, 4))
    for r, g, skip_it in pattern:
        row_id, block_id = str(r["id"]), str(r["block_id"])
        if block_id not in direction:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: block {block_id} of row {row_id} is not in "
                                         f"the {path_of(cfg).blocks}|blocks layer.")
        v = {"line_id": row_id, "geom": g, "block_id": block_id, "skew": 0.0,
             "direction_deg": direction[block_id]}
        if r["mode"] in ("straight", "polyline"):
            v.update(kind="baseline", z_m=float("nan"), kinks=base_breaks(g))
            if v["kinks"]:
                v["direction_deg"] = None
            elif r["mode"] == "polyline" or not math.isfinite(v["direction_deg"]):
                # Only one branch may remain after trimming. The straight variant of a
                # curved block does not necessarily have an angle stored in the block either.
                v["direction_deg"] = directions(g.coords[0], g.coords[-1])[0]
        else:
            if skip_it:
                skipped_items.append(row_id)
                continue
            if r["mode"] == k.BUNDLE_MODE:
                # A k = 0 bundle row is the guideline of the bundle: a contour of the skewed
                # surface (draw_bundles), z_plan = level_m − skew · valley distance.
                if block_id not in guide_level:
                    k.exit_with(k.CODE_BAD_INPUT, f"Error: bundle {block_id} of row {row_id} "
                                                 f"has no guideline in the {path_of(cfg).pattern}|"
                                                 "guideline_lines layer.")
                # Straightened (`bundle.straightness_m` > 0) it is no contour: the stake gets the
                # height of the ground.
                v.update(kind="bundle", z_m=guide_level[block_id], skew=bundle_skew,
                         straight=float(k.value(cfg, "bundle.straightness_m")) > 0)
                lines.append(v)
                continue
            m = k.sampling_step(dem, g, DEM_SAMPLE_M)
            patterns += len(m["s"])
            faulty = ~np.isfinite(m["z"])
            if mask_arr is not None:
                # A sample between stakes still affects the median.
                faulty |= k._bilinear(mask_arr, *coverage.pixel(m["x"], m["y"])) != 0
            weak = np.flatnonzero(faulty)
            if weak.size:
                k.exit_with(k.CODE_CONDITION_FAILED,
                        f"Stakeout stopped. For the median of row {row_id}, {weak.size} of {len(faulty)} "
                        f"samples lack elevation or source coverage. The first affected chainage is "
                        f"{k.number(m['s'][weak[0]], 2)} m. The outputs are unchanged. "
                        "Do not set out from the earlier CSV until it has been checked again.")
            v.update(kind="curved", z_m=float(np.median(m["z"])))
        lines.append(v)
    return lines, skipped_items, patterns


def field_header(names_list, route, *, old_keys=False):
    """Stakeout and the check of an old field sheet accept the same header."""
    header = [n.strip().casefold() for n in names_list or []]
    if len(set(header)) != len(header):
        raise ValueError(f"Error: duplicate column name in the field CSV ({route}).")
    missing = METRICS_BASE - set(header)
    if missing:
        raise ValueError(f"Error: the field CSV lacks the column(s): "
                         f"{', '.join(sorted(missing))} ({route})")
    if not old_keys and ("x" in header) != ("y" in header):
        raise ValueError("Error: give the issued x and y plan coordinates together.")
    # Stake IDs must still be carried over from an old sheet matched by fingerprint.
    if not old_keys and "x" not in header and len(header) != len(METRICS_BASE):
        raise ValueError("Error: with extra columns, also give the issued x,y plan "
                         "coordinates. An old sheet needs only line_id, seq_no and z_measured.")
    return header


def _field_data(route, *, old_keys=False):
    """Measured elevations and issued plan coordinates by stake ID."""
    route = Path(route)
    if not route.is_file():
        raise ValueError(f"Error: the field CSV does not exist: {route}")
    metrics, places = {}, {}
    with open(route, newline="", encoding="utf-8-sig") as fp:
        reader_obj = csv.DictReader(fp)
        header = reader_obj.fieldnames = field_header(reader_obj.fieldnames, route, old_keys=old_keys)
        for i, r in enumerate(reader_obj, start=2):
            try:
                key_of = (r["line_id"].strip(), int(r["seq_no"]))
                z = float(r["z_measured"].strip().replace(",", "."))
                if None in r or not math.isfinite(z):
                    raise ValueError
                if not old_keys and "x" in header:
                    xy = tuple(float(r[n].strip().replace(",", ".")) for n in ("x", "y"))
                    if not all(math.isfinite(x) for x in xy):
                        raise ValueError
                    places[key_of] = xy
            except (ValueError, AttributeError, TypeError):
                raise ValueError(f"Error: row {i} of the field CSV is invalid: {r}")
            if key_of in metrics:
                raise ValueError(f"Error: the field CSV lists this stake twice: {key_of}")
            metrics[key_of] = z
    if not metrics:
        raise ValueError(f"Error: the field CSV is empty: {route}")
    return metrics, places


def read_field(route, *, old_keys=False):
    try:
        return _field_data(route, old_keys=old_keys)
    except (OSError, ValueError, csv.Error) as error:
        k.exit_with(k.CODE_BAD_INPUT, str(error))


def field_sheet_path(title):
    """The field sheet fingerprint comes from the CSV bytes, not from a map layer."""
    sheet = Path(title).resolve()
    if "|" in str(title) or "|" in str(sheet):
        raise ValueError(f"the field sheet path must not contain | ({title}). Rename it.")
    if Path(title).suffix.lower() == ".gpkg" or sheet.suffix.lower() == ".gpkg":
        raise ValueError(f"give the field sheet as a CSV without the .gpkg extension ({title}).")
    return sheet


def original_field_sheet(title, mark):
    """Open an earlier sheet only inside the project and with its original content."""
    if not title or not mark:
        return None
    try:
        root_dir = Path.cwd()
        sheet = field_sheet_path(title)
        if (root_dir != root_dir.parent and sheet.is_relative_to(root_dir)
                and sheet.is_file() and k.file_hash(sheet) == mark):
            return sheet
    except (OSError, RuntimeError, ValueError):
        pass
    return None


def old_sheet_coords(previous, title, previous_mark, report, stakeout=None):
    """True: the plan location is verified. False: exactly three columns. None: neither is proven."""
    if not previous_mark:
        return None
    if "field_sha256" in previous.get("summary", {}):
        # At that time only the report recorded the match.
        try:
            mark = json.loads(report.read_text(encoding="utf-8"))
            if mark["summary"] != previous["summary"]:
                return None
            if mark["field"]["plan_coords_match"] is True:
                return True
            if mark["summary"].get("three_column_field_sheet") is True:
                return False
        except (OSError, ValueError, KeyError, TypeError):
            return None
    sheet = original_field_sheet(title, previous_mark)
    if sheet:
        try:
            _, places = _field_data(sheet)
            if not places:
                return False
            # The old reader may have ignored values under X,Y.
            if stakeout and "stake_points" in k.gpkg_layers(stakeout):
                points = k.read_gpkg(stakeout, "stake_points")
                plan = {(p.line_id, p.seq_no): (p.x, p.y) for p in points.itertuples()}
                if len(plan) == len(points) and places.items() <= plan.items():
                    return True
        except (OSError, ValueError, AttributeError, TypeError, csv.Error):
            pass
    return None


def three_column_fix(previous, title, mark, report, new_mark):
    """The x,y pair may be left out only after a history proven to have three columns."""
    matched = previous.get("summary", {}).get("plan_coords_match")
    if matched is not True:
        if mark and mark == new_mark:
            return  # The current reader has already checked a sheet with the same content.
        matched = old_sheet_coords(previous, title, mark, report)
    if matched is None:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the earlier field sheet or its report cannot be verified. "
                "Keep a copy of the earlier stakeout and measurements. "
                "Give the issued x,y plan coordinates on the new sheet, or use a separate output folder.")
    if matched:
        k.exit_with(k.CODE_BAD_INPUT, "Error: also give on the new field sheet the issued x,y "
                "plan coordinates of the earlier measurement.")


def adopt_all_metrics(old, metrics):
    if not old.keys() <= metrics.keys():
        k.exit_with(k.CODE_BAD_INPUT, "Error: at least one of the previously measured stakes is missing. "
                "Carry over every measurement from the original field sheet.")


def old_stakeout_places(cfg, paths, step, previous):
    """Check a stake table without a fingerprint against the original lines and stake spacing."""
    from check_stake_spans import produce

    complete = step == "09-stakeout"
    # Old x,y columns of a field sheet can be repaired, and a three-column sheet has no room
    # for them. Layers that agree with each other may have moved together.
    if k.config_hash(cfg, previous["config_keys"], previous["decision_keys"]) != previous["config_sha256"]:
        raise ValueError("the stake spacing or another setting of the earlier stakeout has changed")
    for title in k.stakeout_base(paths, complete):
        # Filling a formerly incomplete DEM does not change the horizontal location.
        if title != paths.work_dem and k.file_hash(title) != previous["input_sha256"][title]:
            raise ValueError(f"an input of the earlier stake locations has changed ({title})")
    try:
        # The per-line count in the report, and every stake in the CSV and the GeoPackage,
        # must match the location recalculated together with the crossings.
        produce(cfg, paths, complete)
    except SystemExit as error:
        raise ValueError("the old stake locations cannot be reproduced") from error
    # The issued table rounds to three decimals, the layer to four. This matches the two
    # copies; it does not prove that the old elevation calculation was right.
    points = k.read_gpkg(paths.stakeout, "stake_points")
    elevation = {(p.line_id, p.seq_no): number_or_nan(p.z_plan_m) for p in points.itertuples()}
    with paths.stakeout_csv.open(newline="", encoding="utf-8-sig") as f:
        for row_line in csv.DictReader(f, strict=True):
            z = elevation[row_line["line_id"], int(row_line["seq_no"])]
            if row_line["z_plan_m"] == "" and math.isnan(z):
                continue  # An early version could leave a stake without DEM.
            if not math.isfinite(z) or not math.isclose(float(row_line["z_plan_m"]), z, rel_tol=0., abs_tol=.00055+1e-9):
                raise ValueError("the planned elevation differs between the issued stake table and the layer")


def old_metrics_check(previous, report, title, mark, points, layer_name, new_sheet=None):
    """The oldest layer has no fingerprint. Take every key from the authentic sheet."""
    sheet = original_field_sheet(title, mark)
    if sheet is None and new_sheet and mark and k.file_hash(new_sheet) == mark:
        sheet = new_sheet
    if sheet is None:
        raise ValueError("the completeness of the old measurement cannot be verified, "
                         "the original field sheet is needed")
    metrics, _ = _field_data(sheet, old_keys=True)
    info = json.loads(report.read_text(encoding="utf-8"))
    old = info["field"]
    stakes = {(r.line_id, r.seq_no): r for r in points.itertuples()}
    if (len(stakes) != len(points) or not metrics.keys() <= stakes.keys()
            or info["summary"] != previous["summary"] or len(metrics) != old["metrics_count"]):
        raise ValueError("the earlier stakes, field sheet and report do not match")
    expected = {ids_taken for ids_taken in metrics if math.isfinite(number_or_nan(stakes[ids_taken].z_dem_m))}
    keys_list = {(r.line_id, r.seq_no) for r in layer_name.itertuples()}
    if (expected != keys_list or len(expected) != len(layer_name) or len(expected) != old["evaluated_count"]
            or not expected):
        raise ValueError("the earlier measurement layer is incomplete or differs from the original field sheet")
    flagged = {(j["line_id"], j["seq_no"]): j["deviation_m"] for j in old["flagged"]}
    if not flagged.keys() <= expected or len(flagged) != len(old["flagged"]):
        raise ValueError("the flags of the earlier measurement do not match the stakes")
    for r in layer_name.itertuples():
        ids_taken = r.line_id, r.seq_no
        stake = stakes[ids_taken]
        if not stake.geometry.equals(r.geometry) or not stake.geometry.equals(Point(stake.x, stake.y)):
            raise ValueError("the location differs between the earlier measurement layer and the issued stake")
        # Both terms of the layer and the shared offset in the report were rounded to four decimals.
        z = stake.z_dem_m + old["shared_offset_shift_m"] + r.deviation_m
        if not math.isclose(metrics[ids_taken], z, rel_tol=0., abs_tol=3 * 0.00005 + 1e-9):
            raise ValueError("the earlier measurement layer's elevation differs from the original field sheet")
        if r.flag != (ids_taken in flagged) or (r.flag and r.deviation_m != flagged[ids_taken]):
            raise ValueError("the earlier measurement layer's flag differs from the report")
    return metrics


def left_out_metrics(previous, report, title, mark, points, earlier_one, metrics):
    """A stake without DEM may be absent from the old deviation layer, but not from the raw sheet."""
    uncertain = {(r.line_id, r.seq_no) for r in points.itertuples()
                    if not math.isfinite(number_or_nan(r.z_dem_m))} - metrics.keys()
    if not uncertain:
        return
    try:
        info = json.loads(report.read_text(encoding="utf-8"))
        old = info["field"]
        if (info["summary"] == previous["summary"]
                and old["metrics_count"] == old["evaluated_count"] == len(earlier_one)):
            return
    except (OSError, ValueError, KeyError, TypeError):
        pass
    sheet = original_field_sheet(title, mark)
    if sheet is None:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the completeness of the old measurement cannot be verified. "
                "Restore the original field sheet, or use a separate output folder.")
    old, _ = read_field(sheet, old_keys=True)
    missing = old.keys() - metrics.keys()
    if missing:
        line, seq_no = min(missing)
        k.exit_with(k.CODE_BAD_INPUT, f"Error: a stake measured on the old sheet but left without DEM "
                f"is missing ({line}/{seq_no}). Carry over every measurement.")


def previous_stakeout(cfg, paths, a, released, metrics, metrics_mark):
    """Only a verified following stakeout may write the shared 04/09 output."""
    steps = k.read_status(cfg).get("steps", {})
    complete = "09-stakeout" in steps
    if a.guidelines and (complete or (paths.report_dir / "09-stakeout.json").exists()):
        k.exit_with(k.CODE_BAD_INPUT, "Error: step 04 would overwrite the complete stakeout of step 09. "
                "Stake the guidelines in a separate copy of the project.")
    step = "09-stakeout" if complete else "04-stakeout"
    previous = steps.get(step)
    layers = k.gpkg_layers(paths.stakeout)
    own = [r for r in layers if r.casefold() in k.SCHEMA["stakeout"]]
    if ((not previous and (own or paths.stakeout_csv.exists()))
            or any(r not in k.SCHEMA["stakeout"] for r in own)):
        k.exit_with(k.CODE_BAD_INPUT, "Error: the origin of the existing stakeout is not verified. "
                "Save it elsewhere or choose another output folder.")
    for layer_name in own:
        error = k.layer_crs_error(cfg, paths.stakeout, layer_name)
        if error:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: {error}")
    summary_data = (previous or {}).get("summary", {})
    expected = summary_data.get("stakeout_sha256")
    if expected is not None:
        now_value = k.stakeout_fingerprint(paths)
        if any(h is not None and h != expected.get(title) for title, h in now_value.items()):
            k.exit_with(k.CODE_BAD_INPUT, "Error: the stake table or layer has been modified since it was written. "
                    "Save it elsewhere or choose another output folder.")
    title, previous_mark = k.stakeout_field_sheet(previous or {}, paths)
    report = paths.report_dir / (step + ".json")
    had_metrics = (expected or {}).get("field_deviations") or summary_data.get("field_sha256") or previous_mark
    if (previous and expected is None and "field_sha256" not in summary_data
            and not had_metrics and "field_deviations" not in own):
        # In the oldest state a missing layer alone does not prove there was no measurement.
        try:
            old = json.loads(report.read_text(encoding="utf-8"))
            if old["summary"] != summary_data or old["step"] != step:
                raise ValueError
            had_metrics = old["field"] is not None
        except (OSError, ValueError, KeyError, TypeError):
            k.exit_with(k.CODE_BAD_INPUT, "Error: whether there was an earlier measurement cannot be verified. "
                    "Restore the report, or use a separate output folder.")
    if ("field_deviations" in own or had_metrics) and not a.field:
        k.exit_with(k.CODE_BAD_INPUT, "Error: there is an earlier field measurement. Give the --field "
                "file again, or use a separate output folder.")
    if had_metrics and "field_deviations" not in own:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the earlier field measurement layer is missing. "
                "Restore the stakeout, or use a separate folder.")
    earlier_one = None
    if "field_deviations" in own:
        earlier_one = read_layer(cfg, paths.stakeout, "field_deviations")
        if not released:
            three_column_fix(previous, title, previous_mark, report, metrics_mark)
    # An old step 09 sheet may already lack the coordinates of step 04.
    adopted = summary_data.get("adopted_04_field_sha256") if complete else previous_mark
    if complete and a.field and (not released or not adopted):
        first = steps.get("04-stakeout", {})
        info = first.get("summary", {})
        sheet, mark = k.stakeout_field_sheet(first, paths)
        if not released and (mark or adopted or info.get("field_sha256")
                            or (info.get("stakeout_sha256") or {}).get("field_deviations")):
            three_column_fix(first, sheet, mark, paths.report_dir / "04-stakeout.json", metrics_mark)
        if not adopted and (original := original_field_sheet(sheet, mark)):
            # Old step 09 did not record the adoption. Check every stake of the original 04 now.
            old, _ = read_field(original, old_keys=True)
            adopt_all_metrics(old, metrics)
            adopted = mark
    points = None
    if previous and a.field:
        # The first field comparison has no deviation layer yet. The stake count alone does
        # not identify the location if the line has moved since.
        points = read_layer(cfg, paths.stakeout, "stake_points")
        if points.duplicated(["line_id", "seq_no"]).any():
            k.exit_with(k.CODE_BAD_INPUT, "Error: duplicate stake in the earlier stakeout.")
        if earlier_one is not None:
            if expected is None:
                try:
                    old = old_metrics_check(previous, report, title, previous_mark, points, earlier_one, a.field)
                except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as error:
                    k.exit_with(k.CODE_BAD_INPUT, f"Error: {error}. Keep the stakeout, "
                            "restore the original measurement, or use a separate output folder.")
                adopt_all_metrics(old, metrics)
            elif not previous_mark or previous_mark != metrics_mark:
                # On the same raw sheet, stakes left without DEM are all present too.
                left_out_metrics(previous, report, title, previous_mark, points, earlier_one, metrics)
    if previous and expected is None:
        try:
            if a.guidelines or complete:  # The 04 → 09 adoption is checked with the new inputs.
                error = manifest_error(cfg, paths, step, previous)
                if error:
                    raise ValueError(error)
            old_stakeout_places(cfg, paths, step, previous)
        except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as error:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: the old stake locations cannot be verified ({error}). "
                    "Keep the issued stake table and use a separate output folder for a new plan.")
    return earlier_one, points, previous_mark, adopted


def path_of(cfg):
    return k.file_paths(cfg)


# --- Calculation -------------------------------------------------------------------------

def direction_text(direction_deg):
    """Setting-out direction of a baseline. `direction_deg` is a mathematical angle (0° = east,
    counter-clockwise, [0°; 180°)); the field instrument needs the compass bearing
    (0° = north, clockwise) = (90° − direction_deg) mod 180°."""
    if not math.isfinite(direction_deg):
        return "by bearing: no direction"
    geod = (90.0 - direction_deg) % 180.0
    return (f"by bearing: {k.number(geod, 1)}° (from north, clockwise; "
            f"direction_deg {k.number(direction_deg, 1)}°)")


def base_breaks(g):
    """Chainages of the real kinks. An intermediate point of a straight line is not a kink."""
    return [g.project(Point(p)) for p in g.simplify(0).coords[1:-1]]


def directions(a, b):
    """Mathematical angle of the axis, then the azimuth of travel a → b, clockwise from north."""
    deg = math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))
    return round(deg % 180, 4) % 180, round((90 - deg) % 360, 4) % 360


def segment_directions(s, xy, kinks):
    """Each branch includes the shared kink stake, with both directions."""
    segments, instructions = [], [[] for _ in s]
    boundary = [0, *np.searchsorted(s, kinks).tolist(), len(s) - 1]
    for i, j in pairwise(boundary):
        deg, azimuth = directions(xy[i], xy[j])
        segments.append({"first_seq_no": i + 1, "last_seq_no": j + 1,
                          "direction_deg": deg, "azimuth_deg": azimuth})
        for n in range(i, j + 1):
            instructions[n].append(f"{i + 1} → {j + 1}: {k.number(azimuth, 4)}°")
    return segments, [("kink point, " if len(u) == 2 else "") +
                       "stake numbers and azimuth (from north, clockwise): " + ", ".join(u)
                       for u in instructions]


def baseline_layer(base):
    """A polyline has one field sheet, but on the map each direction is a separate segment."""
    records_list, geoms_list = [], []
    for v in base:
        g = v["geom"]
        if v["kinks"]:
            parts_list = [(shapely.LineString([a, b]), sz["direction_deg"]) for (a, b), sz in
                      zip(pairwise(g.simplify(0).coords), v["segments"], strict=True)]
        else:
            parts_list = [(g, v["direction_deg"])]
        for part_no, deg in parts_list:
            records_list.append({"block_id": v["block_id"], "direction_deg": deg, "length_m": part_no.length})
            geoms_list.append(part_no)
    return records_list, geoms_list


def stake_places(line, stake_spacing, valleys, ridges, *, kinks=()):
    """Stake positions by arc length: list[(s, type)] (step 2)."""
    L = float(line.length)
    n = max(1, math.ceil(L / stake_spacing - 1e-9))
    s_reg = np.linspace(0.0, L, n + 1)
    if kinks:
        # A crossing may be merged; a kink must not be moved to a nearby stake.
        # Within computation noise at the same chainage, keep the exact kink position.
        s_reg = np.sort([*kinks, *(s for s in s_reg if all(abs(s - t) > 1e-9 for t in kinks))])
    places = [[float(s), "end" if i in (0, len(s_reg) - 1) else "spacing"] for i, s in enumerate(s_reg)]
    new = []
    crosses = sorted([(s, "valley") for s in k.crossings(line, valleys)]
                       + [(s, "ridge") for s in k.crossings(line, ridges)])
    for s_c, type_name in crosses:
        j = int(np.argmin(np.abs(s_reg - s_c)))
        if abs(s_reg[j] - s_c) <= MERGE_DIST_M:
            if places[j][1] == "spacing":
                places[j][1] = type_name
            continue
        new.append([s_c, type_name])
    return sorted((s, t) for s, t in places + new)


def line_stakes_of(v, stake_spacing, dem, valley_dist, valleys, ridges):
    """Stake points of one line: list[(record, Point)] (steps 2–3)."""
    places = stake_places(v["geom"], stake_spacing, valleys, ridges, kinks=v.get("kinks"))
    s = np.array([h[0] for h in places])
    xy = shapely.get_coordinates(shapely.line_interpolate_point(v["geom"], s))
    x, y = np.round(xy[:, 0], 3), np.round(xy[:, 1], 3)
    if len(set(zip(x, y))) != len(s):
        k.exit_with(k.CODE_BAD_INPUT, f"Error: several stakes of line {v['line_id']} fall on the "
                "same place in the table rounded to millimetres. Increase the stake spacing.")
    z_dem = np.atleast_1d(dem.z_xy(xy[:, 0], xy[:, 1]))
    verification = [LEVELER] * len(s)
    if v["kind"] == "baseline":
        z_plan = z_dem
        if v["kinks"]:
            v["segments"], verification = segment_directions(s, xy, v["kinks"])
        else:
            verification = [direction_text(v["direction_deg"])] * len(s)
    elif v.get("straight"):
        z_plan, verification = z_dem, [COORDINATES] * len(s)
    elif v["skew"] > 0:
        level = v["z_m"] + anchor_member(v, dem, valley_dist)
        separation = np.atleast_1d(valley_dist.z_xy(xy[:, 0], xy[:, 1]))
        if np.any(separation < 0):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: negative valley distance at a stake of {v['line_id']}.")
        z_plan = level - v["skew"] / 100.0 * separation
    else:
        z_plan = np.full(len(s), v["z_m"])
    return [({"line_id": v["line_id"], "seq_no": i + 1, "x": float(x[i]), "y": float(y[i]),
              "z_dem_m": float(z_dem[i]), "z_plan_m": float(z_plan[i]), "type_name": places[i][1],
              "verification": verification[i], "chainage_m": float(s[i])}, Point(xy[i])) for i in range(len(s))]


def issued_gaps(cfg, paths, pattern, stakes):
    """Join only rows that have their own stakes. Keep skipped rows on the drawing."""
    if not any(row["mode"] == k.BUNDLE_MODE for row, _, _ in pattern):
        return None
    rows = read_layer(cfg, paths.pattern, "rows")
    selected = rows[rows["selected"] == 1]
    places = {str(row["id"]): [] for row, _, skipped in pattern if not skipped}
    for r, _ in stakes:
        if r["line_id"] in places:
            places[r["line_id"]].append((r["x"], r["y"]))
    try:
        limits = stake_clearance.limits(cfg, selected)
        result = stake_clearance.check(selected, limits, {n: shapely.LineString(xy) for n, xy in places.items()})
        for pair in result["conflicts"]:
            if pair["planned_m"] < pair["limit_m"] - 1e-6:
                pair["on_drawing"] = True
        return result
    except ValueError as error:
        return {"unavailable": str(error)}


def line_check(v, stakes, stake_spacing):
    """The measurable step 09 conditions for one line: a dict for the report."""
    xy = np.array([[r["x"], r["y"]] for r, _ in stakes])
    s = np.array([v["geom"].project(g) for _, g in stakes])
    spacing = np.diff(s)
    z_dem = np.array([r["z_dem_m"] for r, _ in stakes])
    z_plan = np.array([r["z_plan_m"] for r, _ in stakes])
    L = float(v["geom"].length)
    ends = stakes[0][0]["type_name"] == "end" and stakes[-1][0]["type_name"] == "end" and \
        abs(s[0]) < 1e-3 and abs(s[-1] - L) < 1e-3
    return {"line_id": v["line_id"], "kind": v["kind"], "length_m": L,
            "stake_count": len(stakes), "max_spacing_m": float(spacing.max()) if spacing.size else 0.0,
            "spacing_ok": bool(spacing.size and spacing.max() <= stake_spacing + 1e-6),
            "ends_ok": bool(ends), "z_dem_missing_count": int(np.sum(~np.isfinite(z_dem))),
            "z_plan_missing_count": int(np.sum(~np.isfinite(z_plan))),
            "z_plan_min_m": float(np.nanmin(z_plan)) if np.isfinite(z_plan).any() else None,
            "z_plan_max_m": float(np.nanmax(z_plan)) if np.isfinite(z_plan).any() else None,
            "skew_pct": v["skew"], "direction_deg": v["direction_deg"],
            **({"segments": v["segments"]} if "segments" in v else {}),
            "valley_count": sum(r["type_name"] == "valley" for r, _ in stakes),
            "ridge_count": sum(r["type_name"] == "ridge" for r, _ in stakes),
            "first_stake": xy[0].tolist(), "last_stake": xy[-1].tolist()}


def stake_dem_coverage(stakes, coverage):
    """Finite stake elevations and coverage of the DEM samples, not of the stretches between."""
    if not stakes:
        k.exit_with(k.CODE_BAD_INPUT, "Error: an empty stake list cannot be checked.")
    faulty = np.array([not math.isfinite(r["z_dem_m"]) or not math.isfinite(r["z_plan_m"])
                      for r, _ in stakes])
    if coverage is not None:
        # Check the weight of weak cells both at the computed place and at the millimetre-rounded
        # place that is handed over. Averaging codes could hide a small error. Off-grid NaN ≠ 0.
        x, y = shapely.get_coordinates([g for _, g in stakes]).T
        mask_arr = ~np.isin(coverage.z, (3, 4))
        exact = k._bilinear(mask_arr, *coverage.pixel(x, y))
        saved = k._bilinear(mask_arr, *coverage.pixel(np.round(x, 3), np.round(y, 3)))
        faulty |= (exact != 0) | (saved != 0)
    weak = np.flatnonzero(faulty)
    if weak.size:
        first = [stakes[i][0] for i in weak[:10]]
        ids_list = ", ".join(f"{r['line_id']}/{r['seq_no']}" for r in first)
        k.exit_with(k.CODE_CONDITION_FAILED,
                f"Stakeout stopped. {weak.size} stakes lack DEM elevation, planned elevation or source coverage "
                f"({ids_list}{' …' if weak.size > 10 else ''}). The outputs are unchanged. "
                "Do not set out from the earlier CSV until it has been checked again.")
    if coverage is None:
        return {"status": "unchecked", "examined_count": 0, "weak_count": None}
    return {"status": "complete", "examined_count": len(stakes), "weak_count": 0}


def evaluate_field(stakes, metrics, threshold):
    """Step 5: (records, geometries, summary). An unknown stake: code 1."""
    stake = {(r["line_id"], r["seq_no"]): (r, g) for r, g in stakes}
    unknown = sorted((code_k for code_k in metrics if code_k not in stake),
                        key=lambda t: (k.natural_key(t[0]), t[1]))
    if unknown:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the field CSV has stakes that are not in the "
                                     "stake_points layer: "
                + ", ".join(f"{a}/{b}" for a, b in unknown[:10])
                + (" …" if len(unknown) > 10 else ""))
    keys_list = sorted(metrics, key=lambda t: (k.natural_key(t[0]), t[1]))
    ext_diff = {code_k: metrics[code_k] - stake[code_k][0]["z_dem_m"] for code_k in keys_list}
    valid = [code_k for code_k in keys_list if math.isfinite(ext_diff[code_k])]
    if not valid:
        k.exit_with(k.CODE_BAD_INPUT, "Error: none of the stakes in the field CSV has a DEM elevation.")
    offset = float(np.median([ext_diff[code_k] for code_k in valid]))
    recs, geom, flagged = [], [], []
    for code_k in valid:
        e = ext_diff[code_k] - offset
        mark = abs(e) > threshold
        recs.append({"line_id": code_k[0], "seq_no": code_k[1], "deviation_m": e, "flag": mark})
        geom.append(stake[code_k][1])
        if mark:
            flagged.append({"line_id": code_k[0], "seq_no": code_k[1], "deviation_m": e})
    return recs, geom, {"metrics_count": len(metrics), "evaluated_count": len(valid),
                       "shared_offset_shift_m": offset, "flagged": flagged,
                       "max_abs_deviation_m": float(max(abs(r["deviation_m"]) for r in recs))}


def write_csv(route, stakes):
    """Step 4: the CSV for the field instrument, by line (natural order) and sequence number."""
    route = Path(route)
    route.parent.mkdir(parents=True, exist_ok=True)
    sequence = sorted((r for r, _ in stakes), key=lambda r: (k.natural_key(r["line_id"]),
                                                            r["seq_no"]))
    with open(route, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(STAKE_HEADER)
        for r in sequence:
            z = r["z_plan_m"]
            w.writerow([r["line_id"], r["seq_no"], f"{r['x']:.3f}", f"{r['y']:.3f}",
                        f"{z:.3f}" if math.isfinite(z) else ""])
    return route


# --- Main program ------------------------------------------------------------------------

def main(argv=None):
    ap = k.base_cli("Stakeout plan: stake points with elevations (steps 04 and 09).")
    ap.add_argument("--guidelines", action="store_true",
                    help="only the guidelines (step 04), without blocks and rows")
    ap.add_argument("--field", metavar="CSV",
                    help="field measurement against the DEM (line_id,seq_no,z_measured, preferably with the issued x,y plan position)")
    a = ap.parse_args(argv)
    if a.field:
        try:
            field_sheet_path(a.field)
        except (OSError, RuntimeError, ValueError) as error:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: {error}")
    cfg = k.load_config(a.config)
    paths = k.file_paths(cfg, sources=(a.config, a.field))
    step = "04-stakeout" if a.guidelines else "09-stakeout"

    # Field columns added to the stake table are also preserved by a run without --field.
    if paths.stakeout_csv.exists():
        with paths.stakeout_csv.open(newline="", encoding="utf-8-sig") as f:
            rows = csv.reader(f)
            if next(rows, None) != STAKE_HEADER or any(len(s) != len(STAKE_HEADER) for s in rows):
                k.exit_with(k.CODE_BAD_INPUT, f"Error: the stake table columns have changed "
                        f"({paths.stakeout_csv}). Save your field data elsewhere.")

    metrics_mark = k.file_hash(a.field) if a.field else None
    metrics, released = read_field(a.field) if a.field else (None, {})
    earlier_metrics, earlier_stakes, previous_mark, adopted = previous_stakeout(cfg, paths, a, released, metrics, metrics_mark)

    def output(*rows):
        if not a.quiet:
            print(*rows, sep="\n")

    missing = k.missing_values(cfg, CONFIG_KEYS)
    if missing:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: missing configuration value: {', '.join(missing)}")
    stake_spacing = float(k.value(cfg, "stakeout.stake_spacing_m"))
    threshold = float(k.value(cfg, "stakeout.dem_deviation_flag_m"))
    if stake_spacing <= 0:
        k.exit_with(k.CODE_BAD_INPUT, "Error: stakeout.stake_spacing_m must be positive.")

    # Fingerprints of the decisive layers are needed before they are read.
    before = {str(f): k.file_hash(f) for f in k.stakeout_base(paths, not a.guidelines)}
    coverage_mark = k.file_hash(paths.coverage_raster)
    dem = read_raster(cfg, paths.work_dem)
    coverage = k.read_coverage(cfg, dem, for_stakeout=True)
    if not paths.landform.exists():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: file does not exist: {paths.landform}")
    valleys = lines_geom(read_layer(cfg, paths.landform, "valley_lines", mandatory=False))
    ridges = lines_geom(read_layer(cfg, paths.landform, "ridge_lines", mandatory=False))
    # 1. The lines to stake.
    input_files, lines, pattern = stakeout_sources(cfg, paths, not a.guidelines, coverage is not None)
    if coverage is not None:
        before[str(paths.coverage_raster)] = coverage_mark
    before.update((str(f), k.file_hash(f)) for f in input_files if str(f) not in before)
    skipped_items = []
    patterns = 0
    if not a.guidelines:
        # The step 09 manifest is recalculated; the step 04 entry is kept.
        old = k.read_status(cfg).get("steps", {}).get("04-stakeout")
        if old is not None:
            error = manifest_error(cfg, paths, "04-stakeout", old, new=before)
            if error:
                warn_mask = (" The identity of previously measured stakes cannot be verified."
                        if k.stakeout_field_sheet(old, paths)[1] else "")
                k.exit_with(k.CODE_BAD_INPUT, f"Error in the step 04 stakeout: {error}.{warn_mask} "
                        "Restore the history, or use a separate output folder.")
        elif adopted or (paths.report_dir / "04-stakeout.json").exists():
            k.exit_with(k.CODE_BAD_INPUT, "Error: the status entry of the earlier step 04 stakeout is missing. "
                    "Restore the history, or use a separate output folder.")
        rows, skipped_items, patterns = k0_rows(cfg, dem, pattern, coverage, f"{paths.pattern}|guideline_lines" in input_files)
        lines += rows
    valley_dist = None
    if paths.valley_distance_raster in input_files:
        valley_dist = read_raster(cfg, paths.valley_distance_raster)
    if a.field:
        input_files.append(a.field)
    lines.sort(key=lambda v: k.natural_key(v["line_id"]))
    ids_list = [v["line_id"] for v in lines]
    duplicated_ids = sorted({i for i in ids_list if ids_list.count(i) > 1})
    if duplicated_ids:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: duplicate line ID(s): {', '.join(duplicated_ids)}")

    members = anchors(lines, dem, valley_dist, coverage)
    steps = k.read_status(cfg).get("steps", {})
    skew_history(cfg, paths, steps, step, any(v["kind"] == "bundle" for v in lines))
    earlier_one = steps.get(step)
    if earlier_one and not matching_terms(earlier_one.get("summary", {}), members):
        k.exit_with(k.CODE_BAD_INPUT, "Error: the anchor elevation term is missing from or differs in the old "
                "stakeout. Keep the old one and write the corrected table to a separate output folder.")

    # 2–3. Stake points and checks.
    stakes, sum_lines = [], []
    for v in lines:
        line_stakes = line_stakes_of(v, stake_spacing, dem, valley_dist, valleys, ridges)
        stakes += line_stakes
        sum_lines.append(line_check(v, line_stakes, stake_spacing))
    gaps = issued_gaps(cfg, paths, pattern, stakes)
    coverage_inspection = stake_dem_coverage(stakes, coverage)
    median_coverage = dict(coverage_inspection, examined_count=patterns if coverage is not None else 0)
    if not patterns:
        median_coverage["status"] = "no_pattern"
    base = [v for v in lines if v["kind"] == "baseline"]
    base_data, base_geom = baseline_layer(base)
    broken = {v["line_id"] for v in base if v["kinks"]}
    if broken:
        # An old step 09 may have missed the kink. A renumbered sequence would later tie
        # the same three-column field sheet to another place.
        if "09-stakeout" in k.read_status(cfg).get("steps", {}):
            old = read_layer(cfg, paths.stakeout, "stake_points")
            new = {(r["line_id"], r["seq_no"]): (r["x"], r["y"]) for r, _ in stakes}
            for p in old.itertuples():
                if p.line_id in broken and new.get((p.line_id, p.seq_no)) != (p.x, p.y):
                    k.exit_with(k.CODE_BAD_INPUT, f"Error: a polyline stake ({p.line_id}/{p.seq_no}) "
                            "would move. Use a separate output folder for the new stakeout.")
        elif metrics and not released and any(title in broken for title, _ in metrics):
            k.exit_with(k.CODE_BAD_INPUT, "Error: to measure a polyline with no history, "
                    "also give the issued x,y plan coordinates.")
    # 6. Separate tree row and rip: is the stake on a rip (the tree row stakeout is unchanged)
    stake_schema = None
    if f"{paths.pattern}|rips" in input_files:
        if "rips" not in k.gpkg_layers(paths.pattern):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: bundle.separate_tree_row_and_rip = true, but "
                                         f"{paths.pattern} has no `rips` layer; run steps "
                                         "05–06 (draw_bundles) with this configuration.")
        rip_g = shapely.union_all(lines_geom(read_layer(cfg, paths.pattern, "rips")))
        d = shapely.distance(rip_g, [g for _, g in stakes]) if stakes else []
        for (r, _), di in zip(stakes, d):
            r["on_rip"] = bool(di < RIP_TOL_M)
        for o in sum_lines:
            o["on_rip_stake_count"] = sum(1 for r, _ in stakes
                                      if r["line_id"] == o["line_id"] and r["on_rip"])
        geomt, field_names = k.SCHEMA["stakeout"]["stake_points"]
        stake_schema = (geomt, {**field_names, "on_rip": "bool"})
    # For an unknown stake, keep the earlier stakeout and measurement table as well.
    field = None
    if metrics is not None:
        recs, geom, field = evaluate_field(stakes, metrics, threshold)
        if released:
            for r, _ in stakes:
                ident = r["line_id"], r["seq_no"]
                if ident in metrics and released[ident] != (r["x"], r["y"]):
                    if released[ident] == (r["y"], r["x"]):
                        k.exit_with(k.CODE_BAD_INPUT, f"Error: x,y plan coordinates are swapped "
                                f"({ident[0]}/{ident[1]}). Keep the axis order of the issued stake table.")
                    k.exit_with(k.CODE_BAD_INPUT,
                            f"Error: the issued plan coordinate differs from the current stake ({ident[0]}/{ident[1]}). "
                            "Use the issued x,y values. Plan another location in a separate folder.")
        field["plan_coords_match"] = True if released else None
        field["previous_field_sha256"] = previous_mark
        field["metrics_file_changed"] = None if previous_mark is None else metrics_mark != previous_mark
        if earlier_metrics is not None:
            new = {(r["line_id"], r["seq_no"]): k._round_geom(g) for r, g in zip(recs, geom)}
            for _, old in earlier_metrics.iterrows():
                ident = old["line_id"], old["seq_no"]
                place = new.get(ident)
                if place is None:
                    k.exit_with(k.CODE_BAD_INPUT, f"Error: a previously measured stake is missing ({ident[0]}/{ident[1]}). "
                            "For a partial measurement, carry over all earlier measured stakes to the new sheet too.")
                if not place.equals(old.get("geometry")):
                    k.exit_with(k.CODE_BAD_INPUT, f"Error: a previously measured stake has moved "
                            f"({ident[0]}/{ident[1]}). Plan another location in a separate folder.")
        if earlier_stakes is not None:
            old = {(r.line_id, r.seq_no): r.geometry for r in earlier_stakes.itertuples()}
            for r, g in stakes:
                ident = r["line_id"], r["seq_no"]
                if ident in metrics and not k._round_geom(g).equals(old.get(ident)):
                    k.exit_with(k.CODE_BAD_INPUT,
                            f"Error: the earlier location of measured stake ({ident[0]}/{ident[1]}) differs or is missing. "
                            "Check the field ID. Plan another location in a separate folder.")
        if k.file_hash(a.field) != metrics_mark:
            k.exit_with(k.CODE_BAD_INPUT, "Error: the field measurement file changed while it was being checked.")
    for title, mark in before.items():
        if k.file_hash(title) != mark:
            k.exit_with(k.CODE_BAD_INPUT, f"Error: a stakeout input changed while it was being read: {title}")
    k.write_gpkg(paths.stakeout, "stake_points", [r for r, _ in stakes], [g for _, g in stakes],
              k.value(cfg, "project.crs"), schema=stake_schema)
    k.write_gpkg(paths.stakeout, "baselines", base_data, base_geom, k.value(cfg, "project.crs"))
    # 4. CSV.
    write_csv(paths.stakeout_csv, stakes)
    output_files = [paths.stakeout, paths.stakeout_csv]

    # 5. Field deviation.
    if field is not None:
        k.write_gpkg(paths.stakeout, "field_deviations", recs, geom, k.value(cfg, "project.crs"))

    # Conditions and exit code.
    failed = []
    for o in sum_lines:
        if not o["spacing_ok"]:
            failed.append(f"{o['line_id']}: the largest stake spacing {k.number(o['max_spacing_m'])} m "
                          f"> {k.number(stake_spacing)} m")
        if not o["ends_ok"]:
            failed.append(f"{o['line_id']}: an end stake is missing")
        if o["z_dem_missing_count"]:
            failed.append(f"{o['line_id']}: no DEM elevation at {o['z_dem_missing_count']} stakes")
        if o["z_plan_missing_count"]:
            failed.append(f"{o['line_id']}: no planned elevation at {o['z_plan_missing_count']} "
                          "stakes (with a skew, is the valley distance missing?)")
    if field and field["flagged"]:
        failed.append(f"at {len(field['flagged'])} stakes the field deviation after the shared offset is "
                      f"above {k.number(threshold)} m")
    code = k.CODE_CONDITION_FAILED if failed else k.CODE_DONE

    # Summary for the reader.
    output(f"Stakeout plan ({step}), stake spacing at most {k.number(stake_spacing, 1)} m "
       f"({'/'.join(k.source(cfg, 'stakeout.stake_spacing_m'))}).")
    for o in sum_lines:
        if "segments" in o:
            z = "azimuth by stake number " + ", ".join(
                f"{s['first_seq_no']} → {s['last_seq_no']}: {k.number(s['azimuth_deg'], 4)}°"
                for s in o["segments"])
        elif o["kind"] == "baseline":
            z = f"direction angle {k.number(o['direction_deg'], 1)}°"
        else:
            z = f"z_plan {k.number(o['z_plan_min_m'], 3)}–{k.number(o['z_plan_max_m'], 3)} m"
        output(f"  {o['line_id']} ({o['kind']}): {o['stake_count']} stakes, {k.number(o['length_m'], 1)} m, "
           f"largest spacing {k.number(o['max_spacing_m'])} m, valley {o['valley_count']}, "
           f"ridge {o['ridge_count']}; {z}"
           + (f"; {o['on_rip_stake_count']} stakes on a rip" if "on_rip_stake_count" in o else ""))
    if skipped_items:
        output(f"  Curved k = 0 rows lying on a guideline (no stakes of their own): {', '.join(skipped_items)}")
    if field:
        output(f"Field measurement: {field['evaluated_count']} stakes, shared offset "
           f"{k.number(field['shared_offset_shift_m'], 3)} m, flag threshold {k.number(threshold)} m "
           f"({'/'.join(k.source(cfg, 'stakeout.dem_deviation_flag_m'))}).")
        for j in field["flagged"]:
            output(f"  FLAG: {j['line_id']}/{j['seq_no']}: deviation {k.number(j['deviation_m'], 3)} m")
        if field["flagged"]:
            output("  The map plan is not valid at the flagged places (S-20, H-41). Options: fit the "
               "guideline to the ground (the line found in the field is final); correct the DEM "
               "and run the steps again from 01.")
    coverage_text = ("The source coverage of the stakes' DEM elevations is unchecked. "
                    "To check it, repeat the preparation in a separate folder." if coverage is None else
                    "The cells used for the stakes' DEM elevations have full smoothing neighbourhoods.")
    if n_items := sum(v.get("anchor") is not None for v in lines):
        coverage_text += (f" Source coverage of the {n_items} anchors used: "
                         + ("unchecked." if coverage is None else "full."))
    if patterns:
        coverage_text += (f" Source coverage of the {patterns} median samples of the curved rows: "
                         + ("unchecked." if coverage is None else "full."))
    remarks = [coverage_text, "The coverage check does not judge the whole stretches in between or whether "
                    "the plan is suitable on the ground. Check the levels of the guideline and of the bundle "
                    "guideline, and the source of the valley distance, separately.", *CLOSING_NOTES]
    report_keys = CONFIG_KEYS
    if gaps is not None:
        remarks.append(stake_clearance.note(gaps))
        report_keys = CONFIG_KEYS + GAP_KEYS
    if field:
        remarks.append("The issued plan coordinates match. Check the actual measuring location separately."
                            if released else "No issued plan coordinates, so the measurement location is not verified.")
        if field["metrics_file_changed"]:
            remarks.append("The content of the measurement file has changed. Keep both original readings.")
    output("Notes:", *(f"  - {m}" for m in remarks))
    print(f"Summary ({step}): {len(lines)} lines, {len(stakes)} stakes, "
          f"{len(base)} baselines; code {code}"
          + ("." if not failed else ". Not met:\n  - " + "\n  - ".join(failed)))

    summary = {"line_count": len(lines), "stake_count": len(stakes), "baseline_count": len(base),
                 "curved_line_count": sum(v["kind"] == "curved" for v in lines),
                 "stake_dem_coverage": coverage_inspection, "median_coverage": median_coverage, "median_sample_count": patterns,
                 "field_sha256": metrics_mark, "input_manifest_sha256": manifest_mark(before),
                 "plan_coords_match": field and field["plan_coords_match"],
                 "code": code, "failed": failed, "stakeout_sha256": k.stakeout_fingerprint(paths)}
    if members:
        summary["anchor_member_m"] = members
    if metrics_mark and not released:
        summary["three_column_field_sheet"] = True
    if not a.guidelines and adopted:
        summary["adopted_04_field_sha256"] = adopted
    settings = k.config_digest(cfg, report_keys)
    # The writer rounds floats and maps NaN to null. Keep the exact text where
    # a later field check would otherwise fail to reproduce the config hash.
    for name in GAP_KEYS:
        if name in settings:
            value = settings[name]["value"]
            if isinstance(value, float) and (not math.isfinite(value) or round(value, 4) != value):
                settings[name]["exact"] = repr(value)
    k.write_report(cfg, step, {
        "step": step, "code": code, "guidelines_only": bool(a.guidelines),
        "config": settings,
        **({"row_clearance": gaps} if gaps is not None else {}),
        "decisions": {d: k.decision(cfg, d) for d in DECISION_KEYS},
        "lines": sum_lines, "skipped_curved_k0": skipped_items, "field": field,
        "failed": failed, "remarks": remarks,
        "summary": summary})
    k.update_status(cfg, step, code, input_files, report_keys, DECISION_KEYS, output_files,
                      summary)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
