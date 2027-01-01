"""A bundle pattern measured or redrawn in a separate folder, for the water simulation."""
from functools import lru_cache
import hashlib
import json
import math
import shutil
from pathlib import Path

import numpy as np
import pyogrio
import shapely
from pyproj.exceptions import CRSError

import project_status
import draw_guidelines
import check_curves
import draw_bundles
import common as k
import draw_passes
import measure_rows

STEPS = draw_passes.STEPS


def precheck(cfg, metrics_only):
    k.check_project_crs(cfg)
    mandatory = ["01-prepare", "02-landform", "03-keypoints", "04-guidelines"]
    if metrics_only:
        mandatory.append("05-bundles")
    steps = {x["step"]: x for x in project_status.check(cfg)}
    for title in mandatory:
        e = steps.get(title)
        if not e or e["status"] != "done" or e["stale"] or e["open_decision"]:
            reason = ", ".join(e["reasons"]) if e else "missing"
            raise ValueError(f"Step {title} is not done or is stale ({reason}). Run it again.")
    path_of = k.file_paths(cfg)
    workable = shapely.union_all(k.geoms_list(k.read_layer(cfg, path_of.landform, "workable_area")))
    excluded = shapely.union_all(k.geoms_list(k.read_layer(cfg, path_of.landform, "excluded_areas")))
    boundary = k.read_boundary(cfg)
    outer = k.read_excluded_layers(cfg)
    # Step 02 rounds the vertices of the workable area to millimetres.
    if (workable.is_empty or not workable.is_valid or not boundary.buffer(0.001).covers(workable)
            or not shapely.union_all([workable, excluded]).buffer(0.001).covers(boundary)
            or workable.buffer(-0.001).intersects(excluded)
            or (outer is not None and workable.buffer(-0.001).intersects(outer))):
        raise ValueError("The workable area does not match the boundary or the exclusions. Repeat step 02.")
    return workable, outer, boundary


def elevation_check(dem, lines, step):
    for row_line in lines.itertuples():
        m = k.sampling_step(dem, row_line.geometry, step)
        faulty = np.flatnonzero(~np.isfinite(m["z"]))
        if faulty.size:
            i = faulty[0]
            raise ValueError(f"Line {row_line.id} has missing elevation data "
                             f"({k.number(m['x'][i])}, {k.number(m['y'][i])}).")


def too_short(lines, minimum):
    """Measure the saved lines, allowing up to 1.5 mm of rounding difference."""
    if not math.isfinite(minimum) or minimum <= 0:
        raise ValueError("The shortest allowed line length must be a positive, finite number.")
    return lines.id[lines.length < minimum-.0015].tolist()


def curves(lines, radius):
    """From several tight curves of one row, keep the tightest station of each curve."""
    outcome = []
    for step in STEPS:
        places = []
        minimum = math.inf
        for row_line in lines.itertuples():
            g = row_line.geometry
            r = k.curvature_radii(g, step)
            minimum = min(minimum, float(r.min()))
            for a, b in k.runs(r < radius):
                i = a + int(np.argmin(r[a:b + 1]))
                s = (i + 1) * g.length / (len(r) + 1)
                p = g.interpolate(s)
                places.append({"id": row_line.id, "s_m": s, "x": p.x, "y": p.y, "radius_m": r[i]})
        outcome.append({"step_m": step, "min_radius_m": minimum,
                         "tight_row_count": len({p["id"] for p in places}), "tight_curves": places})
    return outcome


def valleys(rows, id_field="row_id"):
    """An incomplete crossing can still raise a flag on the measured side."""
    points = [{id_field: s[id_field], **x} for s in rows
              for x in s["crossings"] if x["type_name"] == "valley"]
    backward, forward = "outward_backward_pct", "outward_forward_pct"
    # A missing side is NaN in a fresh measurement and null in the step 07 JSON.
    for x in points:
        for side in (backward, forward):
            if x[side] is not None and not math.isfinite(x[side]):
                x[side] = None
    incomplete = [x for x in points if x[backward] is None or x[forward] is None]
    return {"n_items": len(points), "flagged_count": sum(x["bad"] for x in points),
            "incomplete_flagged_count": sum(x["bad"] for x in incomplete),
            "two_sided_flagged_count": sum(x["bad"] for x in points
                                        if x[backward] is not None and x[forward] is not None),
            "two_sided_metrics_count": len(points) - len(incomplete),
            "neither_side_measurable_count": sum(x[backward] is None and x[forward] is None for x in incomplete),
            "incomplete": incomplete}


def distance_val(dem, workable, lines, file_path):
    """Write the actual distances used by the gap search."""
    i, j, d = k.line_dist(dem, workable, lines)
    t = np.full_like(dem.z, np.nan, dtype=float)
    t[i, j] = d
    dem.write_grid(file_path, t)
    return dict(area_m2=len(d)*dem.cell**2, p50_m=float(np.median(d)),
                p90_m=float(np.quantile(d, .9)), max_m=float(d.max()),
                farther_m2={str(h): int((d > h).sum())*dem.cell**2 for h in (2.5, 5, 10, 20)})


def pass_metrics(cfg, dem, passes):
    """Measure with the step 07 windows and valley directions, without any water rating."""
    path_of = k.file_paths(cfg)
    environment = {"valley_dist": k.read_raster(cfg, path_of.valley_distance_raster),
                 "valley_lines": k.geoms_list(k.read_layer(cfg, path_of.landform, "valley_lines"))}
    metrics_items, details = [], []
    length = {o: 0.0 for o in k.WATER_FLAG_REASONS}
    n_items = {o: 0 for o in k.WATER_FLAG_REASONS}
    for r in passes.itertuples():
        m = k.row_metrics(dem, r.geometry, environment, cfg, target=k.value(cfg, "block.target"))
        metrics_items.append(m)
        segments = k.water_flag_segments(m, m["length_m"], cfg)
        for a, b, reason in segments:
            length[reason] += b - a
            n_items[reason] += 1
        details.append({
            "pass_id": r.id, "length_m": m["length_m"], "crossings": m["crossings"],
            "p50_pct": m["p50_pct"], "p90_pct": m["p90_pct"],
            "max_pct": m["max_pct"], "correct_ratio": m["correct_ratio"],
            "neutral_ratio": m["neutral_ratio"], "bad_ratio": m["bad_ratio"],
            "flags": [{"from_m": a, "to_m": b, "reason": reason} for a, b, reason in segments]})
    all_items = k.merged_metrics(metrics_items)
    outcome = {
        "gradient": {"window_m": k.value(cfg, "metrics.window_m"), "window_count": all_items["window_count"],
                 "p50_pct": all_items["p50"], "p90_pct": all_items["p90"],
                 "max_pct": all_items["max"], "correct_ratio": all_items["correct_ratio"]},
        "valley": valleys(details, "pass_id"),
        "water_flag": {"length_m": length, "segment_count": n_items,
                       "flagged_pass_count": sum(bool(r["flags"]) for r in details)}}
    k.write_json(path_of.report_dir / "passes.json", {**outcome, "passes": details})
    return outcome


def direction_metric(cfg, weight, strip_zone):
    """Only length that flows outward on one hillside in both windows earns a bonus."""
    import check_ridge_flow
    if k.value(cfg, "block.target") != "ridge":
        raise ValueError("Choosing by direction only makes sense for a pattern directed towards the ridge.")
    t, data_items, _, _ = check_ridge_flow.read_in(cfg, strip_zone)
    p = check_ridge_flow.numbers_list(cfg)
    sides = np.unique(t.code[t.o.reason == "verified"])
    if not len(sides):
        raise ValueError("No identified valley–ridge pair. Drop the --direction-weight option.")

    @lru_cache(maxsize=4096)
    def surplus(g):
        m, _ = check_ridge_flow.measure_it(t, g, p)
        return weight * max(0., m["outward_m"] - m["outward_above_p90_m"])

    return surplus, dict(weight=weight, strip_m=strip_zone, metrics=vars(p),
                         input_sha256=data_items["input_sha256"], side_count=len(sides))


def saved_approaches(ends, headland, p):
    """A turn can lose part of its footprint to the boundary or a strip during export."""
    tolerance = draw_bundles.EPS_BOUNDARY_M
    available = headland.buffer(tolerance)
    for end in ends:
        point = shapely.Point(end["x"], end["y"])
        end["turn_area_dist_m"] = None if headland.is_empty else headland.distance(point)
        fits = not headland.is_empty and end["turn_area_dist_m"] <= tolerance
        if "approach" in end:
            approach = shapely.LineString(end["approach"])
            half = draw_bundles.headland_half_width(p, end["infill_row"])
            footprint = approach.buffer(half, cap_style="flat")
            fits = (fits and approach.length >= p.turn_area - 1e-9 and half >= p.machine_width / 2
                    and available.covers(footprint))
        end["turn_area_ok"] = fits
    return all(e["turn_area_ok"] for e in ends)


def variant(a):
    cfg = k.load_config(a.config)
    for x in [a.tree_spacing, a.row_spacing, a.smoothing, a.curve_base, a.pass_spacing, a.gap]:
        if x is not None and (not math.isfinite(x) or x <= 0):
            raise ValueError("Distances, pass spacing, smoothing and curve base must be positive and finite.")
    if a.tree_spacing < .001 or a.tree_spacing != round(a.tree_spacing, 4):
        raise ValueError("The tree spacing must be at least 0.001 m, with at most four decimals in metres.")
    if a.curve_margin is not None and (not math.isfinite(a.curve_margin) or a.curve_margin < 0):
        raise ValueError("The curve margin must be a non-negative, finite number.")
    if a.straightness is not None and (not math.isfinite(a.straightness) or a.straightness < 0):
        raise ValueError("The straightness must be 0 (off) or a positive, finite length in metres.")
    parameters = {"pattern.row_spacing_m": a.row_spacing, "bundle.smoothing_sigma_m": a.smoothing,
                   "bundle.straightness_m": a.straightness,
                   "bundle.curve_base_m": a.curve_base, "bundle.curve_margin_m": a.curve_margin}
    if a.skew is not None:
        maximum = float(k.value(cfg, "guidelines.skew_margin_max_pct"))
        if not math.isfinite(maximum) or maximum < 0:
            raise ValueError("The project's upper limit for the skew must be a non-negative, finite number.")
        if not math.isfinite(a.skew) or not 0 <= a.skew <= maximum:
            raise ValueError(f"The skew must be between 0 and {k.number(maximum)} percent.")
        parameters["guidelines.skew_pct"] = a.skew
    if not math.isfinite(a.direction_weight) or a.direction_weight < 0:
        raise ValueError("The direction bonus weight must be a non-negative, finite number.")
    if a.direction_band is not None and not a.direction_weight:
        raise ValueError("With --direction-band, also give --direction-weight.")
    if a.metrics_only and (a.local or a.direction_weight or any(v is not None for v in parameters.values())):
        raise ValueError("With --metrics-only the tree row geometry cannot change.")
    if (not math.isfinite(a.pass_row_setback) or a.pass_row_setback < 0
            or a.pass_row_setback and (a.metrics_only or a.pass_spacing is None)):
        raise ValueError("--pass-row-setback needs a non-negative length, a new variant and --pass-spacing.")
    if a.pass_curve_cut and (a.metrics_only or a.pass_spacing is None):
        raise ValueError("--pass-curve-cut needs a new variant and --pass-spacing.")
    if a.pass_smoothing and (a.point_pattern or a.metrics_only or a.pass_spacing is None):
        raise ValueError("Pass smoothing needs a new variant, a pass spacing and the continuous curve test.")
    if (not math.isfinite(a.pass_end_stub) or a.pass_end_stub < 0
            or a.pass_end_stub and (a.point_pattern or a.metrics_only or a.pass_spacing is None)):
        raise ValueError("--pass-end-stub is a non-negative, finite length for new, continuously measured passes.")
    if (a.rim_offset_shift or a.new_turn_area) and not a.local:
        raise ValueError("The rim offset shift and the new turn area belong to the --local variant.")
    if a.trim_end_bends and (not a.new_turn_area or a.point_pattern):
        raise ValueError("--trim-end-bends needs --new-turn-area and the continuous curve test.")
    if a.gap is not None and (a.metrics_only or a.pass_spacing is None or a.gap < a.pass_spacing):
        raise ValueError("--gap needs a new variant and a value of at least the given --pass-spacing.")
    if a.denser is not None or a.denser_pass_spacing is not None:
        if (a.denser is None or a.denser_pass_spacing is None or a.pass_spacing is None
                or not 0 < a.denser_pass_spacing < a.pass_spacing or a.metrics_only or a.point_pattern or a.gap is not None):
            raise ValueError("--denser and --denser-pass-spacing need two different, increasing pass spacings "
                             "and a new pattern with the continuous curve test, without gap filling.")
    if a.target.exists():
        raise ValueError(f"The target already exists. Give a new folder: {a.target}")
    workable, outer, boundary = precheck(cfg, a.metrics_only)
    original = k.file_paths(cfg)
    # Existing decisions and files are only read. A new row ID can equal that of an earlier
    # accepted deviation while its geometry differs.
    cfg["project"]["output_dir"] = str(a.target)
    cfg["decisions"].pop("deviations_accepted", None)
    for key_of, value in parameters.items():
        if value is not None:
            section, title = key_of.split(".")
            cfg[section][title] = {"value": value, "basis": "Experiment", "rule": "draw_variant"}
    if k.missing_values(cfg, ["equipment.*", "pattern.row_spacing_m", "metrics.sampling_step_m",
                              "bundle.curve_margin_m", "bundle.curve_base_m"]):
        raise ValueError("The equipment data and sampling values are required for measuring.")
    p = draw_bundles.parameters(cfg)
    if a.new_turn_area and (not p.l1 or not math.isfinite(p.turn_area) or p.turn_area <= 0):
        raise ValueError("A new turn area needs a positive length and the post-check of the bundle headlands.")
    if (not all(math.isfinite(x) and x > 0 for x in (p.row_spacing, p.r_machine, p.machine_width, p.step))
            or not math.isfinite(p.tolerance) or p.tolerance < 0 or p.tight < p.machine_width - 1e-9):
        raise ValueError("The row spacing minus the tolerance must reach the machine width. Check the equipment data.")
    path_of = k.file_paths(cfg)
    a.target.mkdir(parents=True)
    copy_of = [original.landform, original.keypoint]
    new_guidelines = a.row_spacing is not None or a.skew is not None
    if not new_guidelines:
        copy_of.append(original.guidelines)
    if a.metrics_only:
        copy_of.extend([original.pattern, original.blocks])
    for file_path in copy_of:
        if Path(str(file_path) + "-wal").exists() or Path(str(file_path) + "-journal").exists():
            raise ValueError(f"The GeoPackage may be open for writing, close it first: {file_path}")
        shutil.copyfile(file_path, a.target / file_path.name)
    if new_guidelines:
        # Step 04 computes a new contour from the skew and a new block depth from the row spacing.
        code = draw_guidelines.run_it(cfg, a.quiet)
        if code:
            return code
    local = ({"smoothing": [], "continuous": not a.point_pattern, "offset": a.rim_offset_shift,
              "new_turn_area": a.new_turn_area, "trim_end_bends": a.trim_end_bends} if a.local else None)
    direction, direction_data = None, None
    if a.direction_weight:
        direction, direction_data = direction_metric(cfg, a.direction_weight, 10. if a.direction_band is None else a.direction_band)
    bundle_code = None if a.metrics_only else draw_bundles.run_it(
        cfg, a.quiet, workable_edge_m=p.machine_width/2, local=local, direction=direction)
    if bundle_code not in (None, 0, 2):
        return bundle_code
    draw_passes.identification(k.read_layer(cfg, path_of.pattern, "rows"))
    metrics_code = measure_rows.run_it(cfg, a.quiet)
    if metrics_code not in (0, 2):
        return metrics_code

    # Measure the stored geometry. The curve radius counts after trimming and rounding too.
    mark = json.loads((path_of.report_dir / "07-measure.json").read_text(encoding="utf-8"))
    plan = mark["plan"]
    rows = k.read_layer(cfg, path_of.pattern, "rows")
    if (rows.empty or not (rows.selected == 1).all() or not (rows["mode"] == k.BUNDLE_MODE).all()
            or not rows.is_simple.all() or rows.is_closed.any() or not (rows.geom_type == "LineString").all()
            or rows.id.isna().any() or not rows.id.is_unique or not rows.is_valid.all()):
        raise ValueError("Only selected bundle rows with unique IDs can be measured.")
    if not plan["covering"] or not plan["bundle_row_spacing"] or len(rows) != len(mark["rows"]):
        raise ValueError("The step 07 coverage, row spacing or row measurement is incomplete.")
    dem = k.read_raster(cfg, path_of.work_dem)
    elevation_check(dem, rows, p.step)
    banned = ~rows.covered_by(workable)
    if outer is not None:
        banned |= rows.intersects(outer)
    place = workable if outer is None else workable.difference(outer)
    side_offset = rows.distance(place.boundary)
    tight_strip = side_offset < p.machine_width/2 - 1e-7
    # The faulty length is measured with the buffer. The direct distance makes the decision.
    faulty_length = {}
    if tight_strip.any():
        free_area = place.buffer(-p.machine_width/2, quad_segs=128)
        faulty_length = {str(s.id): s.geometry.difference(free_area).length
                       for s in rows[tight_strip].itertuples()}
    curve = curves(rows, p.r_machine)
    verification = {"version": 2, "crs": rows.crs.to_string(), "metrics_only": a.metrics_only,
                  "point_pattern": a.point_pattern, "continuous_curve": {"rows": check_curves.measure_it(rows, p.r_machine, STEPS)},
                  "bundle_code": bundle_code, "metrics_code": metrics_code,
                  "adjustment": {x: k.value(cfg, x) for x in (*parameters, "guidelines.skew_pct")},
                  "curve_base_nominal_m": p.curve_k * p.step,
                  "tree_spacing_m": a.tree_spacing, "row_count": len(rows), "row_length_m": rows.length.sum(),
                  "tree_count": sum(math.floor(h / a.tree_spacing) + 1 for h in rows.length),
                  "coverage_share": plan["covering"], "row_spacing": plan["bundle_row_spacing"],
                  "valley": valleys(mark["rows"]), "water_flag": plan.get("tree_row_rip", {}).get("water_flag"),
                  "min_turning_radius_m": p.r_machine, "machine_width_m": p.machine_width, "curve": curve,
                  "workable_edge_m": 0. if a.metrics_only else p.machine_width/2,
                  "local": local,
                  "min_side_offset_m": float(side_offset.min()),
                  "tight_side_offset_rows": rows.id[tight_strip].tolist(),
                  "tight_side_offset_m": faulty_length, "tight_side_offset_total_m": sum(faulty_length.values()),
                  "boundary_sha256": hashlib.sha256(shapely.normalize(boundary).wkb).hexdigest(),
                  "exclude_sha256": hashlib.sha256(shapely.normalize(outer).wkb).hexdigest()
                                   if outer is not None else None,
                  "thresholds": {x: k.value(cfg, f"metrics.{x}") for x in (
                      "window_m", "p90_max_pct", "max_max_pct", "deadband_percent", "axis_distance_m")},
                  "banned_rows": rows.id[banned].tolist(), "passes": None}
    if direction_data:
        verification["direction_choice"] = direction_data
    inputs = {"config": k.file_hash(a.config), "work-dem.tif": k.file_hash(path_of.work_dem),
               "landform.gpkg": k.file_hash(path_of.landform), "pattern.gpkg": k.file_hash(path_of.pattern)}
    verification["short_rows"] = too_short(rows, p.min_row)
    reason = (not verification["short_rows"] and not bundle_code and not metrics_code
          and not banned.any() and not tight_strip.any() and
          all(s["passed"] for s in mark["rows"]) and not any(x["tight_row_count"] for x in curve))
    if local is not None and local["new_ends"]:
        headland = shapely.union_all(k.geoms_list(k.read_layer(cfg, path_of.pattern, "headlands")))
        if not saved_approaches(local["new_ends"], headland, p):
            reason = False
    if a.pass_spacing is not None:
        turn_area = k.geoms_list(k.read_layer(cfg, path_of.pattern, "headlands"))
        forbidden = shapely.union_all(turn_area + ([outer] if outer is not None else []))
        # The original control passes are kept. They get the same curve test as the candidates.
        skip = {}
        passes = draw_passes.design_it(rows, workable, forbidden, a.pass_spacing, cfg,
                                    (10,) if a.metrics_only else STEPS,
                                    skip=skip, curve_cut=a.pass_curve_cut,
                                    original_buffer=a.metrics_only, smoothing=a.pass_smoothing,
                                    end_stub=a.pass_end_stub, row_setback=a.pass_row_setback,
                                    continuous=not a.metrics_only and not a.point_pattern)
        if a.denser is not None:
            import divide_passes
            denser_skipped = {}
            dense = draw_passes.design_it(rows, workable, forbidden, a.denser_pass_spacing, cfg, STEPS,
                                     skip=denser_skipped, curve_cut=a.pass_curve_cut,
                                     smoothing=a.pass_smoothing, end_stub=a.pass_end_stub,
                                     row_setback=a.pass_row_setback, continuous=True)
            passes, info = divide_passes.bisect(dem, cfg, boundary, workable.difference(forbidden), passes, dense, a.denser)
            verification["pass_spacing_pair"] = dict(info, denser_skipped=denser_skipped)
        if a.gap is not None:
            if a.pass_row_setback and a.gap < p.machine_width / 2 + a.pass_row_setback - 1e-9:
                raise ValueError("--gap must leave room for half the machine and --pass-row-setback.")
            import fill_gaps
            passes, verification["gap"] = fill_gaps.fill_gaps(
                rows, passes, workable, forbidden, dem, cfg, a.pass_spacing, gap_m=a.gap,
                continuous=not a.point_pattern)
        file_path = a.target / "passes.gpkg"
        pyogrio.write_dataframe(passes, file_path, layer="passes")
        passes = k.read_layer(cfg, file_path, "passes")
        elevation_check(dem, passes, p.step)
        if not passes.within(workable).all() or passes.intersects(forbidden).any():
            raise ValueError("A pass leaves the workable area, or crosses an exclusion or a headland.")
        if a.pass_row_setback:
            clearance = p.machine_width / 2 + a.pass_row_setback
            if shapely.STRtree(rows.geometry).query(passes.geometry, predicate="dwithin", distance=clearance-1e-6).size:
                raise ValueError("A pass leaves too little room beside a protected row.")
        pass_curves = curves(passes, p.r_machine)
        verification["continuous_curve"]["passes"] = check_curves.measure_it(passes, p.r_machine, STEPS)
        breadth = float(passes.distance(workable.difference(forbidden).boundary).min())
        verification["short_passes"] = too_short(passes, p.min_row)
        reason = (reason and not verification["short_passes"] and not any(x["tight_row_count"] for x in pass_curves)
              and breadth >= p.machine_width / 2 - 1e-7)
        verification["passes"] = {"pass_spacing_m": a.pass_spacing, "n_items": len(passes),
                                 "min_side_offset_m": breadth, "half_machine_width_m": p.machine_width / 2,
                                 "length_m": passes.length.sum(), "curve": pass_curves,
                                 "end_stub_max_m": a.pass_end_stub,
                                 "curve_cut": a.pass_curve_cut, "smoothing": a.pass_smoothing, "skip": skip,
                                 **pass_metrics(cfg, dem, passes)}
        if a.pass_row_setback:
            verification["passes"]["row_setback_m"] = a.pass_row_setback
        inputs["passes.gpkg"] = k.file_hash(file_path)
        verification["pass_report_sha256"] = hashlib.sha256(
            (path_of.report_dir / "passes.json").read_bytes()).hexdigest()
        verification["distance_val"] = distance_val(dem, workable, [*rows.geometry, *passes.geometry],
                                           a.target / "route-distance.tif")
    # A separate fingerprint identifies the layer content and the file passed to the simulation.
    files_list = [path_of.pattern, path_of.landform] + ([a.target / "passes.gpkg"] if a.pass_spacing is not None else [])
    file_sha256 = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files_list}
    verification["sample_point_reasons"] = reason
    reason = reason and all(m["faulty_line_count"] == 0 for m in verification["continuous_curve"].values())
    verification.update(geometry_ok=reason, sha256=inputs, file_sha256=file_sha256)
    k.write_json(a.target / "summary.json", verification)
    print(f"{len(rows)} tree rows, {k.number(rows.length.sum())} m, {verification['tree_count']} tree sites. "
          f"Geometry: {'passed' if reason else 'not met'}. Result: {a.target / 'summary.json'}")
    return k.CODE_DONE if reason else k.CODE_CONDITION_FAILED


def main(argv=None):
    ap = k.base_cli(__doc__)
    ap.add_argument("--target", type=Path, required=True, help="new folder that does not exist yet")
    ap.add_argument("--tree-spacing", type=float, required=True, help="tree spacing of the tree sites in metres")
    ap.add_argument("--metrics-only", action="store_true", help="re-measure the existing bundle rows")
    ap.add_argument("--local", action="store_true",
                    help="trim the machine edge and smooth tight curves in place on the finished bundles")
    ap.add_argument("--rim-offset-shift", action="store_true",
                    help="move a row near the edge by at most the row spacing tolerance")
    ap.add_argument("--new-turn-area", action="store_true",
                    help="leave room for a headland behind the new end of shortened rows")
    ap.add_argument("--trim-end-bends", action="store_true",
                    help="with --new-turn-area, try cutting one tight bend near a row end")
    ap.add_argument("--pass-spacing", type=float, help="spacing of the inter-row passes in metres")
    ap.add_argument("--pass-row-setback", type=float, default=0.,
                    help="extra metres between each row centre and the edge of the machine on inter-row passes")
    ap.add_argument("--denser", choices=("upper", "lower"),
                    help="subsoil more densely where the upslope path is shorter (upper) or longer (lower)")
    ap.add_argument("--denser-pass-spacing", type=float, help="smaller pass spacing for the chosen row spacings, metres")
    ap.add_argument("--gap", type=float, help="minimum distance of separate contour passes in metres")
    ap.add_argument("--pass-curve-cut", action="store_true",
                    help="cut out tight pass curves and re-measure the parts of at least 40 m")
    ap.add_argument("--pass-smoothing", action="store_true",
                    help="smooth tight pass curves locally within the row spacing tolerance")
    ap.add_argument("--pass-end-stub", type=float, default=0.,
                    help="length that may be cut at an end kink of a pass, per end, in metres; no cut by default")
    ap.add_argument("--point-pattern", action="store_true",
                    help="draw with the earlier point-sampled method; the final curve test is still continuous")
    ap.add_argument("--row-spacing", type=float, help="experimental row spacing in metres")
    ap.add_argument("--direction-weight", type=float, default=0.,
                    help="extra weight of low-gradient rip length falling from the valley towards the ridge")
    ap.add_argument("--direction-band", type=float,
                    help="width of the valley and ridge strip when ranking bundles, in metres (default 10)")
    ap.add_argument("--skew", type=float, help="skew of the start line in percent")
    ap.add_argument("--smoothing", type=float, help="standard deviation of guideline smoothing in metres")
    ap.add_argument("--straightness", type=float,
                    help="halve guideline waves of this length in metres and smooth away shorter ones; "
                         "0 = off, above 10 000 = straight rows")
    ap.add_argument("--curve-base", type=float, help="measuring distance of the three-point curve limit in metres")
    ap.add_argument("--curve-margin", type=float, help="margin added to the machine radius in metres")
    try:
        return variant(ap.parse_args(argv))
    except (OSError, ValueError, CRSError, OverflowError) as error:
        k.exit_with(k.CODE_BAD_INPUT, f"Error: {error}")


if __name__ == "__main__":
    raise SystemExit(main())
