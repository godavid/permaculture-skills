"""Measures how far the drawn rows of a finished plan depart from level.

    bash <skill>/scripts/run.sh measure_level <folder> [--plan <family or id>] [--out <dir>]
        [--tolerance <m>] [--dem <file>] [--step <m>]

The drawn guide row is a smoothed, straightened and extended contour. This tool samples the FINAL
rows of `plans/<id>/pattern.gpkg|rows` on a terrain model, at the chainages 0, step, 2·step, …
(`--step`, default 2 m) and at the end of the row, and reports the departure of each row, so that it
can be seen before the rows are staked out.

Surface: `<folder>/raster/work-dem.tif`, the surface the guides were traced on. `--dem` measures
another raster instead (for example `data/dem.tif`): heights in metres, in the projection of the
plan, on any grid.

Two kinds of row, never mixed:
  guide   a bundle row with k = 0. Departure = ground height − planned level, positive where the
          row lies above its level. The planned level is `level_m` of the
          `pattern.gpkg|guideline_lines` record whose `id` is the row's `block_id`. With a skew
          above 0 the intended line falls: planned height = level_m − skew · valley distance
          (`raster/valley-distance.tif`), so the row is compared on the skewed surface. The skew
          is the one the plan was drawn with (`plan_io.Plan.setting`): `skew_pct` of the plan in
          `result/plan.json`, because the planner does not write the skew of its own graded trial
          (`<family>-graded`) into the plan's configuration file. Both rasters are read at the
          sampling points. With
          `bundle.straightness_m` above 0 no contour is intended: the rows are measured anyway and
          labelled "straightened on purpose".
  offset  every other row. It is not level by design. Departure = ground height − the row's own
          median height, as context only; an offset row is never counted as beyond the tolerance.

Tolerance: `guidelines.contour_tol_m` of the plan's configuration, or `--tolerance`. The default
0.05 m is an inference of this repository (M-E1, S-23), not a sourced limit.

Output: `<out>/<name>-level.csv` (`row_no,row,kind,length_m,planned_level_m,max_dev_m,p90_dev_m,
mean_abs_dev_m,within_tol_share,worst_at_m`; `max_dev_m` is the signed departure of the largest
size, at the chainage `worst_at_m` from the row's first vertex; `p90_dev_m` and `mean_abs_dev_m`
are of the absolute departure; `within_tol_share` is empty for an offset row, and null for the
offset group in the JSON) and `<out>/<name>-level.json` (tolerance, surface, one summary for
the guide rows and one for the offset rows, the samples and the samples without a height of every
row, assumptions). `<out>` is `<folder>/result` unless `--out` is given. No other file is changed.

What it cannot say. The raw contour is not stored, so this is the departure from the planned
level on a surface, not the distance from the original contour. A height in the terrain model is
not a level in the field: the vertical error of the model adds to every number.

A plan that failed its checks is read too and marked DRAFT (`--draft` changes nothing here).
Exit codes: 0 done, also when rows exceed the tolerance (the tool is informational only);
1 bad input (an unreadable folder, plan or raster, a raster in another projection or not in metres,
a guide row without a level, a missing valley distance for a skewed plan, a `--step` that is not above
0, a `--tolerance` below 0) or an output that cannot be written; 2 there is no plan to use (see
plan_io), and also a `--tolerance` or `--step` that is not a number.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
import rasterio
import shapely

import common
import plan_io
from plan_io import PlanError

STEP_M = 2.0
MAX_SAMPLES = 10_000_000      # more is a slip in --step (own convention)
CSV_FIELDS = ["row_no", "row", "kind", "length_m", "planned_level_m", "max_dev_m", "p90_dev_m", "mean_abs_dev_m",
              "within_tol_share", "worst_at_m"]
FIELD_NOTE = ("A height in the terrain model is not a level in the field: the vertical error of the model adds to "
              "every number here. Check the level on site with an instrument before you stake a row.")


def open_surface(path, config):
    """A raster in metres in the projection of the plan's configuration, as common.Surface."""
    if not path.is_file():
        raise PlanError(f"No raster here: {path}.")
    try:
        surface = plan_io.open_raster(path)
        with rasterio.open(path) as source:
            unit = source.units[0]
    except plan_io.UNREADABLE as error:
        raise PlanError(f"{path} cannot be read: {error}") from None
    problem = common.crs_error(config, surface.crs, str(path))
    if problem:
        raise PlanError(problem)
    if not common.metric_or_unmarked(unit):
        raise PlanError(f"{path}: the unit of the heights is {unit!r}. Convert them to metres.")
    return surface


def shown_path(path, folder):
    """The raster as the report names it: inside the run folder, else the file name alone. The report goes to
    other people, and a full path would tell them about this computer."""
    try:
        return path.resolve().relative_to(folder.resolve()).as_posix()
    except ValueError:
        return path.name


def guide_levels(plan):
    """{bundle id: level_m} of the plan's `guideline_lines`."""
    path = plan.folder / "plans" / plan.id / "pattern.gpkg"
    try:
        guides = common.read_gpkg(path, "guideline_lines")
        return dict(zip(guides["id"].astype(str), guides["level_m"]))
    except plan_io.UNREADABLE as error:
        raise PlanError(f"{path}|guideline_lines cannot be read: {error}") from None


def sample(surface, line, step):
    """Heights at the chainages 0, step, 2·step, … and at the end of the line. Output: dict(s, x, y,
    z, L), as common.sampling_step, which stretches the step and so can pass over a departure."""
    L = float(line.length)
    s = np.arange(0.0, L, step)
    s = np.append(s[s < L - 1e-9], L)
    p = shapely.get_coordinates(shapely.line_interpolate_point(line, s))
    return {"s": s, "x": p[:, 0], "y": p[:, 1], "z": surface.z_xy(p[:, 0], p[:, 1]), "L": L}


def statistics(s, dev, tolerance):
    """The figures of one row or of one group. Input: s (chainage, m), dev (signed departure, m;
    NaN where the sample has no height), tolerance (m; None where none applies: no share within it).
    Statistics use the samples with a height."""
    has = np.isfinite(dev)
    out = {"samples": int(dev.size), "missing_samples": int(dev.size - has.sum()), "max_dev_m": math.nan,
           "p90_dev_m": math.nan, "mean_abs_dev_m": math.nan, "within_tol_share": math.nan, "worst": None,
           "worst_at_m": math.nan}
    if has.any():
        size = np.abs(dev[has])
        worst = int(np.flatnonzero(has)[np.argmax(size)])
        out.update(max_dev_m=float(dev[worst]), p90_dev_m=float(np.percentile(size, 90)),
                   mean_abs_dev_m=float(size.mean()), worst=worst, worst_at_m=float(s[worst]))
        if tolerance is not None:
            out["within_tol_share"] = float(np.mean(size <= tolerance))
    return out


def rounded(v, digits=4):
    return round(float(v), digits) if math.isfinite(v) else None


def text(v, digits):
    return "" if v is None or not math.isfinite(v) else f"{v:.{digits}f}"


def measure(a):
    """Measure the plan named by the arguments. Output: (Plan, the report as a dict, the CSV rows
    as a list of dicts). Raises PlanError."""
    step = a.step
    if not (math.isfinite(step) and step > 0):
        raise PlanError("--step must be a length above 0 m.")
    plan = plan_io.load(a.folder, a.plan, draft=True)
    if plan.rows.geometry.length.sum() / step > MAX_SAMPLES:
        raise PlanError(f"--step {step:g} gives more than {MAX_SAMPLES} samples. Use a longer step.")
    tolerance = a.tolerance if a.tolerance is not None else float(common.value(plan.config, "guidelines.contour_tol_m"))
    if not (math.isfinite(tolerance) and tolerance >= 0):
        raise PlanError("The tolerance must be a length of 0 m or more.")
    skew_pct = float(plan.setting("guidelines.skew_pct"))    # not plan.config: see plan_io.DRAWN_WITH
    straightness = float(common.value(plan.config, "bundle.straightness_m"))

    raster = plan.folder / "raster"
    surface_path = Path(a.dem) if a.dem else raster / "work-dem.tif"
    surface = open_surface(surface_path, plan.config)
    is_guide = ((plan.rows["mode"] == common.BUNDLE_MODE) & (plan.rows["k"] == 0)).to_numpy()
    levels, distance = {}, None
    if is_guide.any():
        levels = guide_levels(plan)
        if skew_pct > 0:
            distance_path = raster / "valley-distance.tif"
            if not distance_path.is_file():
                raise PlanError(f"The plan has a skew of {skew_pct:g} %, and the intended "
                                f"fall needs the valley distance: {distance_path} does not exist.")
            distance = open_surface(distance_path, plan.config)
            if not np.isfinite(distance.z).any():
                raise PlanError(f"The plan has a skew of {skew_pct:g} %, but {distance_path} "
                                "holds no valley distance.")

    table, rows, groups = [], [], {"guide": [], "offset": []}
    for r, guide in zip(plan.rows.itertuples(), is_guide):
        kind = "guide" if guide else "offset"
        m = sample(surface, r.geometry, step)
        z = m["z"]
        if guide:
            planned = levels.get(str(r.block_id))
            if common.has_no_value(planned):
                raise PlanError(f"The guide row {r.id} (row {r.row_no}) has no level: bundle {r.block_id} has no "
                                "level_m in the guideline_lines layer of the plan.")
            reference = float(planned)
            if distance is not None:    # read at the points: the two rasters need not share one grid
                z = z + skew_pct / 100.0 * distance.z_xy(m["x"], m["y"])
        else:
            planned = None
            reference = float(np.nanmedian(z)) if np.isfinite(z).any() else math.nan
        dev = z - reference
        f = statistics(m["s"], dev, tolerance if guide else None)
        groups[kind].append((r, m["L"], m["s"], dev, f))
        table.append({"row_no": r.row_no, "row": r.id, "kind": kind, "length_m": text(m["L"], 2),
                      "planned_level_m": text(planned, 3), "max_dev_m": text(f["max_dev_m"], 4),
                      "p90_dev_m": text(f["p90_dev_m"], 4), "mean_abs_dev_m": text(f["mean_abs_dev_m"], 4),
                      "within_tol_share": text(f["within_tol_share"], 4), "worst_at_m": text(f["worst_at_m"], 2)})
        rows.append({"row_no": int(r.row_no), "row": r.id, "kind": kind, "samples": f["samples"],
                     "missing_samples": f["missing_samples"]})

    summaries = {}
    for kind, members in groups.items():
        f = statistics(np.concatenate([s for *_, s, _, _ in members] or [np.empty(0)]),
                       np.concatenate([dev for *_, dev, _ in members] or [np.empty(0)]),
                       tolerance if kind == "guide" else None)
        summary = {"rows": len(members), "length_m": rounded(sum(L for _, L, *_ in members), 2),
                   "samples": f["samples"], "missing_samples": f["missing_samples"],
                   **{key: rounded(f[key]) for key in ("max_dev_m", "p90_dev_m", "mean_abs_dev_m", "within_tol_share")},
                   "worst_row_no": None, "worst_at_m": rounded(f["worst_at_m"], 2)}
        if f["worst"] is not None:
            ends = np.cumsum([dev.size for *_, dev, _ in members])
            summary["worst_row_no"] = int(members[int(np.searchsorted(ends, f["worst"], side="right"))][0].row_no)
        summaries[kind] = summary
    # Only the guide rows follow a level, so only they are compared with the tolerance.
    summaries["guide"]["rows_beyond_tolerance"] = sum(
        1 for *_, f in groups["guide"] if f["worst"] is not None and abs(f["max_dev_m"]) > tolerance)
    summaries["guide"]["straightened_on_purpose"] = straightness > 0

    report = {
        "plan": plan.label, "plan_id": plan.id, "draft": plan.draft, "drawing": plan.fingerprint,
        "surface": shown_path(surface_path, plan.folder),
        "surface_note": ("another raster, given with --dem" if a.dem
                         else "the working DEM, the surface the guides were traced on"),
        "step_m": step, "tolerance_m": tolerance,
        "tolerance_source": "--tolerance" if a.tolerance is not None else "guidelines.contour_tol_m",
        "skew_pct": skew_pct, "straightness_m": straightness,
        "guide": summaries["guide"], "offset": summaries["offset"], "rows": rows,
        "assumptions": [
            FIELD_NOTE,
            "The raw contour is not stored anywhere: the figures are the departure from the planned level on the "
            "measured surface, not the distance from the original contour.",
            "Guide rows are the bundle rows with k = 0. Their departure is the ground height minus the planned "
            "level (level_m of the bundle's guideline), positive where the row lies above its level."
            + (f" With the skew of {skew_pct:g} % the planned height is level_m minus the skew times the valley "
               "distance; a sample without a valley distance counts as a sample without a height."
               if skew_pct > 0 else ""),
            *([f"The guide rows were straightened on purpose (bundle.straightness_m = {straightness:g}): no contour "
               "is intended, and their departure is the price of the straighter row, not a drawing error."]
              if straightness > 0 else []),
            "Offset rows are not level by design. Their departure is from the row's own median height, it is "
            "context only, and it is never counted as beyond the tolerance.",
            "The tolerance default (guidelines.contour_tol_m, 0.05 m) is an inference of this repository "
            "(M-E1, S-23), not a sourced limit.",
            "Rows are sampled at the chainages 0, step, 2·step, … and at their end, so the last interval of a "
            "row can be shorter than the step.",
            "The share within the tolerance is given for guide rows only. It is the share of the samples that "
            "have a height, the end sample counting like any other; it stands for the share of the length "
            "(inference). Samples without a height (outside the raster or no data) are counted and are left out "
            "of the figures.",
            "Informational only: this report changes no verdict of the plan.",
        ],
    }
    return plan, report, table


def print_group(title, summary, members, tolerance, guide):
    print(title)
    if not summary["rows"]:
        print("  none")
        return
    print(f"  {'no':>4}  {'row':<14} {'length m':>9} {'level m':>9} {'largest m':>10} {'p90 m':>8} {'mean m':>8} "
          f"{'within':>7} {'worst at m':>11} {'no height':>10}")
    for t, r in members:
        share = f"{100 * float(t['within_tol_share']):.0f} %" if t["within_tol_share"] else "-"
        print(f"  {t['row_no']:>4}  {t['row']:<14} {t['length_m']:>9} {t['planned_level_m'] or '-':>9} "
              f"{t['max_dev_m'] or '-':>10} {t['p90_dev_m'] or '-':>8} {t['mean_abs_dev_m'] or '-':>8} {share:>7} "
              f"{t['worst_at_m'] or '-':>11} {r['missing_samples']:>10}")
    line = f"  Summary: {summary['rows']} row(s), {summary['length_m']:.0f} m"
    if summary["max_dev_m"] is None:
        line += "; no sample has a height"
    else:
        line += (f"; largest departure {summary['max_dev_m']:+.3f} m (row {summary['worst_row_no']} at "
                 f"{summary['worst_at_m']:.0f} m), p90 {summary['p90_dev_m']:.3f} m, mean {summary['mean_abs_dev_m']:.3f} m")
        if guide:
            line += f"; {100 * summary['within_tol_share']:.0f} % of the samples within {tolerance:g} m"
    if guide:
        line += f"; {summary['rows_beyond_tolerance']} row(s) beyond the tolerance"
    print(line + ".")
    if summary["missing_samples"]:
        print(f"  {summary['missing_samples']} of {summary['samples']} samples have no height (outside the raster "
              "or no data): they are not in the figures.")


def main(argv=None):
    ap = plan_io.parser("Measure how far the drawn rows of a finished plan depart from level. Informational only.")
    ap.add_argument("--tolerance", type=float, metavar="M",
                    help="tolerance in metres (default: guidelines.contour_tol_m of the plan)")
    ap.add_argument("--dem", metavar="FILE", help="measure this raster (default: <folder>/raster/work-dem.tif)")
    ap.add_argument("--step", type=float, default=STEP_M, metavar="M", help="sampling step in metres (default 2)")
    a = ap.parse_args(argv)
    try:
        plan, report, table = measure(a)
        out, name = plan.out_folder(a.out), plan.name
        plan_io.write_files(out, {
            f"{name}-level.csv": plan_io.csv_text([CSV_FIELDS, *([t[key] for key in CSV_FIELDS] for t in table)]),
            f"{name}-level.json": json.dumps(report, indent=1)})
    except PlanError as error:
        return plan_io.fail(error)

    tolerance, guide = report["tolerance_m"], report["guide"]
    print(f"{report['plan']} (drawing {report['drawing']})")
    if report["draft"]:
        print("DRAFT: this plan failed its checks. A draft is not for marking out.")
    print(f"Surface: {report['surface']} ({report['surface_note']}), sampled every {report['step_m']:g} m.")
    print(f"Tolerance: {tolerance:g} m ({report['tolerance_source']}"
          + ("; an inference of this repository (M-E1, S-23), not a sourced limit)."
             if report["tolerance_source"] != "--tolerance" else ")."))
    title = "Guide rows (bundle rows with k = 0): ground height minus the planned level"
    if report["skew_pct"] > 0:
        title += f", on the skewed surface (skew {report['skew_pct']:g} %)"
    if guide["straightened_on_purpose"]:
        title += f"; straightened on purpose (bundle.straightness_m = {report['straightness_m']:g}), no contour is intended"
    for kind, heading in (("guide", title), ("offset", "Offset rows: not level by design; departure from the row's "
                                                       "own median height, context only, never counted as "
                                                       "beyond the tolerance")):
        members = [(t, r) for t, r in zip(table, report["rows"]) if r["kind"] == kind]
        print_group(heading, report[kind], members, tolerance, kind == "guide")
    print("The raw contour is not stored: this is the departure from the planned level on the surface, not the "
          "distance from the original contour.")
    print(FIELD_NOTE)
    print(f"Informational only, no verdict is changed. Tables: {out / f'{name}-level.csv'}, "
          f"{out / f'{name}-level.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
