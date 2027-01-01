"""Shows what a stated vertical accuracy of the terrain model can and cannot resolve in a plan.

    bash <skill>/scripts/run.sh terrain_accuracy <folder> --vertical-accuracy <m> --basis "<source of the figure>"
        [--relative-accuracy <m>] [--plan <family or id>] [--out <dir>]

`<folder>` is the `--out` of a finished make_plan run. The accuracy is a standard error (RMSE) in
metres, and it must come from you, with its basis: the survey report, the data sheet of the
provider, your own check points. There is no default value. Writes `<out>/<name>-accuracy.json`
and `<out>/<name>-accuracy.md` (default `<folder>/result`) and changes no other file.

What it computes. None of these formulas has a published source in this repository: they are
inference, with the assumptions written into the report.
  1. Sideways uncertainty of a level line = accuracy / slope, along the rows on the working DEM:
     median, 10th and 90th percentile by length, and the share of length where it is more than
     the row spacing, for the guide rows (k = 0) and for all rows. Where the ground is flatter than
     SLOPE_FLOOR_PCT the value is reported as undefined, with the share of length.
  2. Gradient noise over the window W = metrics.window_m: the error of the height difference
     between the two ends of the window / W, in percent. From the accuracy (a per-cell error) that
     difference error is sqrt(2) * accuracy, assuming independent errors at the two ends; an
     absolute accuracy is usually worse than the error between nearby cells, so this is an upper
     estimate. `--relative-accuracy` is defined as the difference error itself (RMSE of the height
     difference between two cells one window apart): it is used without sqrt(2), and here only.
  3. Every gradient threshold of the plan's configuration against that noise: the ratio, "within
     noise" when the ratio is below NOISE_FACTOR, and the window at which it would leave the noise.
     For the p90 and maximum limits also the effective design limits, the configured limit minus
     bundle.design_margin_pct, which draw_bundles cuts by.
  4. guidelines.contour_tol_m against the accuracy.
  5. Context, when the files exist: the terrain source and the roughness that step 01 measured.

The tool is informational: it gives no verdict and a plan that failed its checks is read as a
DRAFT. Exit codes: 0 the report is written; 1 bad input (no or bad accuracy, no basis, a folder or
file that cannot be read or written); 2 the folder holds no plan to read (as plan_io).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import shapely

import common
import plan_io

LEVEL_PCT = 0.3            # restated from make_plan.LEVEL_PCT; a test keeps the two equal
SLOPE_FLOOR_PCT = 0.5      # flatter ground: the sideways position of a level line is undefined (own convention)
NOISE_FACTOR = 2.0         # a threshold below this many times the noise is "within noise" (own convention)
SAMPLE_STEP_M = 2.0        # distance between the sampling points along a row
THRESHOLD_KEYS = ("metrics.deadband_percent", "metrics.p90_max_pct", "metrics.max_max_pct",
                  "metrics.sensitivity_thresholds_pct", "bundle.design_margin_pct",
                  "guidelines.skew_margin_max_pct", "guidelines.skew_pct")
DESIGN_LIMIT_KEYS = ("metrics.p90_max_pct", "metrics.max_max_pct")   # draw_bundles cuts at these minus the margin
ASSUMPTIONS = (
    "The stated vertical accuracy is read as a standard error (RMSE, one sigma) in metres. It is quoted as given "
    "and is not checked here.",
    "Sideways uncertainty of a level line = accuracy / slope: a height error moves the line across the slope by "
    "that distance. It is a one-sigma figure, like the accuracy.",
    f"Where the ground is flatter than {SLOPE_FLOOR_PCT:g} % the sideways position is reported as undefined: the "
    "division would give a very large number that means nothing. The floor is our own convention.",
    "Gradient noise = error of the height difference between the two ends of the window / window. From an absolute "
    "accuracy (a per-cell error) that difference error is sqrt(2) * accuracy, assuming independent errors at the "
    "two ends.",
    "An RMSE is usually an absolute accuracy. The error between nearby cells is usually smaller, so the gradient "
    "noise from an absolute figure is an upper estimate. A relative accuracy, when given, is read as the standard "
    "error (RMSE) of the height difference between two cells one window apart: it is used as it is, without "
    "sqrt(2), and in the gradient noise only.",
    "The window at which a threshold would leave the noise assumes that the height-difference error stays the same "
    "over a longer window.",
    f"A threshold is called within noise when it is less than {NOISE_FACTOR:g} times the gradient noise. The "
    f"factor {NOISE_FACTOR:g} is our own convention, not a standard.",
    "All formulas here are inference: this repository has no published source for them. The report says what the "
    "stated figure can and cannot resolve. It does not say that the plan is wrong.",
)


def positive(text):
    """The text as a finite number above 0, or None."""
    try:
        number = float(text)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) and number > 0 else None


def quantile(values, weights, q):
    """Weighted quantile: the smallest value at which the share of weight reaches q."""
    order = np.argsort(values)
    share = np.cumsum(weights[order]) / weights.sum()
    return float(values[order][min(np.searchsorted(share, q), len(values) - 1)])


def sideways(surface, lines, accuracy, spacing):
    """Sideways uncertainty (m) along the lines, weighted by length.

    Input: surface (common.Surface of the working DEM), lines (row geometries), accuracy (m),
    spacing (row spacing, m). Output: dict; the percentiles are None when no length has a slope
    above the floor, and the shares are None when there is no line.
    """
    at, weights = [], []
    for g in lines:
        n = max(1, math.ceil(g.length / SAMPLE_STEP_M))
        at.extend(shapely.line_interpolate_point(g, (np.arange(n) + 0.5) * g.length / n))
        weights.extend([g.length / n] * n)
    weights = np.array(weights)
    total = float(weights.sum())
    out = {"length_m": round(total, 2), "median_m": None, "p10_m": None, "p90_m": None,
           "share_above_row_spacing": None, "share_undefined": None, "share_without_terrain": None}
    if total == 0:
        return out
    xy = shapely.get_coordinates(at)
    slope = np.atleast_1d(surface.slope_xy(xy[:, 0], xy[:, 1]))      # a ratio: 0.05 = 5 %
    known = np.isfinite(slope)
    flat = known & (slope < SLOPE_FLOOR_PCT / 100.0)
    defined = known & ~flat
    offset, w = accuracy / slope[defined], weights[defined]
    if len(offset):
        out.update(median_m=round(quantile(offset, w, 0.5), 3), p10_m=round(quantile(offset, w, 0.1), 3),
                   p90_m=round(quantile(offset, w, 0.9), 3))
    out.update(share_above_row_spacing=round(float(w[offset > spacing].sum()) / total, 4),
               share_undefined=round(float(weights[flat].sum()) / total, 4),
               share_without_terrain=round(float(weights[~known].sum()) / total, 4))
    return out


def difference_error(accuracy, relative):
    """Standard error (m) of the height difference between the two ends of a gradient window.

    `accuracy` is a per-cell error, so two independent ends give sqrt(2) times it; `relative`, when
    given, already is the error of a height difference.
    """
    return math.sqrt(2) * accuracy if relative is None else relative


def thresholds(config, noise_pct, difference_m):
    """Every gradient threshold of the plan against the gradient noise. Output: list of dict."""
    found = []
    for key in THRESHOLD_KEYS:
        value = common.value(config, key)
        if isinstance(value, list):
            found.extend((f"{key}[{i}]", v) for i, v in enumerate(value))
        elif key != "guidelines.skew_pct" or value > 0:
            found.append((key, value))
            if key in DESIGN_LIMIT_KEYS:
                margin = common.value(config, "bundle.design_margin_pct")
                found.append((f"{key} - bundle.design_margin_pct", round(value - margin, 6)))
    found.append(("LEVEL_PCT", LEVEL_PCT))
    return [{"key": key, "value_pct": value, "ratio": round(value / noise_pct, 6),
             "within_noise": value < NOISE_FACTOR * noise_pct,
             # The window at which the threshold is exactly NOISE_FACTOR times the noise.
             "window_to_leave_noise_m": (round(NOISE_FACTOR * difference_m * 100.0 / value, 3)
                                         if value > 0 else None)}
            for key, value in found]


def read_object(file):
    content = json.loads(file.read_text(encoding="utf-8"))
    if not isinstance(content, dict):
        raise ValueError(f"{file} does not hold a JSON object")
    return content


def context(folder):
    """The terrain source and the roughness of step 01, when the files exist."""
    found = {"terrain": None, "roughness_noise_std_m": None}
    terrain, prepared = folder / "data" / "terrain.json", folder / "base" / "report" / "01-prepare.json"
    if terrain.is_file():
        info = read_object(terrain)
        found["terrain"] = {key: info[key] for key in ("source_id", "name", "native_cell_m") if key in info}
    if prepared.is_file():
        found["roughness_noise_std_m"] = read_object(prepared).get("noise_std_m")
    return found


def inert(value):
    """A text from a file or the command line for the Markdown report: shown as it is, never as HTML, a link
    or a picture."""
    return re.sub(r"[\\`<\[\]|]", r"\\\g<0>", plan_io.CONTROL.sub(" ", str(value)))


def metres(value):
    return "undefined" if value is None else f"{value:.2f} m"


def share(value):
    return "–" if value is None else f"{100 * value:.1f} %"


def markdown(r):
    s, n, tol, c = r["sideways"], r["gradient_noise"], r["contour_tolerance"], r["context"]
    relative = r["relative_accuracy_m"]
    lines = [
        f"# {inert(r['plan'])}: what the terrain accuracy can resolve",
        "",
        "This report is for information. It gives no verdict and does not say that the plan is wrong: it says which "
        "judgements of the plan are finer than the stated accuracy of the terrain model. The formulas are inference "
        "(no published source in this repository); the assumptions are listed at the end.",
        "",
        "## The stated accuracy",
        "",
        f"- Vertical accuracy (standard error, RMSE): {r['vertical_accuracy_m']:g} m",
        f"- Basis, as given: {inert(r['basis'])}",
        "- Relative accuracy: " + ("not given" if relative is None else
                                    f"{relative:g} m (standard error of the height difference between two cells one "
                                    "window apart; used for the gradient noise only)"),
        "",
        "## Sideways uncertainty of a level line",
        "",
        f"Accuracy ÷ slope, sampled every {SAMPLE_STEP_M:g} m along the rows on the working terrain model and weighted "
        f"by length. Row spacing: {r['row_spacing_m']:g} m. Slope floor: {s['slope_floor_pct']:g} %; on flatter ground "
        "the value is undefined.",
        "",
        "| Rows | Length | Median | 10th percentile | 90th percentile | Above the row spacing | Undefined (flat) "
        "| No terrain data |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for title, key in (("Guide rows (k = 0)", "guide_rows"), ("All rows", "all_rows")):
        g = s[key]
        lines.append(f"| {title} | {g['length_m']:.0f} m | {metres(g['median_m'])} | {metres(g['p10_m'])} | "
                     f"{metres(g['p90_m'])} | {share(g['share_above_row_spacing'])} | {share(g['share_undefined'])} | "
                     f"{share(g['share_without_terrain'])} |")
    lines += [
        "",
        "The shares are shares of the row length. The percentiles cover only the length with a defined value.",
        "",
        "## Gradient noise",
        "",
        f"{'√2 · ' if relative is None else ''}{n['accuracy_used_m']:g} m ÷ {n['window_m']:g} m = "
        f"**{n['noise_pct']:.3f} %** over the window of `metrics.window_m`. The figure used is the "
        f"{n['accuracy_kind']} accuracy. "
        + ("It is a per-cell error, and the two ends of the window are assumed independent, hence √2. An RMSE is an "
           "absolute accuracy and the error between nearby cells is usually smaller, so this is an upper estimate; "
           "give `--relative-accuracy` when the source states one."
           if relative is None else
           "It is the standard error of the height difference between the two ends of the window, so no √2 applies. "
           "The absolute accuracy is not used here: the error between nearby cells is what tilts a window."),
        "",
        "## Thresholds of the plan against the noise",
        "",
        f"A threshold is marked within noise when it is less than {NOISE_FACTOR:g} times the gradient noise (our own "
        "convention). The last column is the window at which it would be exactly that many times the noise.",
        "",
        "| Threshold | Value | Value ÷ noise | | Window to leave the noise |",
        "|---|---|---|---|---|",
    ]
    for t in r["thresholds"]:
        window = "–" if t["window_to_leave_noise_m"] is None else f"{t['window_to_leave_noise_m']:.0f} m"
        lines.append(f"| `{t['key']}` | {t['value_pct']:g} % | {t['ratio']:.2f} | "
                     f"{'within noise' if t['within_noise'] else 'above the noise'} | {window} |")
    lines += [
        "",
        "`LEVEL_PCT` is a constant of make_plan: a ripped line flatter than this is treated as level.",
        "",
        "Step 07 judges a row by `metrics.p90_max_pct` and `metrics.max_max_pct`. The design of the bundle rows "
        "(draw_bundles) works to stricter limits, each of them minus `bundle.design_margin_pct`: the two lines "
        "named with that subtraction are the numbers the design cuts by.",
        "",
        "## Contour tolerance",
        "",
        f"`{tol['key']}` = {tol['value_m']:g} m is {tol['ratio']:.2f} times the stated vertical accuracy"
        + (f": within noise (below {NOISE_FACTOR:g} times the accuracy). The tolerance says how closely the drawn line "
           "follows the terrain model, not how closely the model follows the ground."
           if tol["within_noise"] else f": at least {NOISE_FACTOR:g} times the accuracy."),
        "",
        "## Context",
        "",
    ]
    terrain, roughness = c["terrain"], c["roughness_noise_std_m"]
    lines.append("- Terrain source: " + ("no `data/terrain.json` in this folder." if terrain is None else ", ".join(
        f"{key} = {inert(value)}" for key, value in terrain.items()) + "."))
    lines.append("- Roughness of the terrain model: "
                 + ("no `base/report/01-prepare.json` with `noise_std_m` in this folder." if roughness is None else
                    f"`noise_std_m` = {roughness:g} m. This is the roughness that smoothing removes, not an accuracy "
                    "bound: a smooth model can still be wrong by more."))
    lines += ["", "## Assumptions", "", *(f"- {a}" for a in r["assumptions"]), ""]
    return "\n".join(lines)


def main(argv=None):
    ap = plan_io.parser("Show what a stated vertical accuracy of the terrain model can resolve in a plan. "
                        "A plan that failed its checks is always read, as a DRAFT.")
    # nargs="?": an option without its value reaches the check below (exit 1) instead of argparse's own exit 2.
    ap.add_argument("--vertical-accuracy", nargs="?", metavar="M",
                    help="vertical accuracy of the terrain model as a standard error (RMSE), m; required, no default")
    ap.add_argument("--basis", nargs="?", help="where the accuracy figure comes from; required")
    ap.add_argument("--relative-accuracy", nargs="?", const="", metavar="M",
                    help="standard error (RMSE) of the height difference between two cells one gradient window "
                         "apart, m; used without sqrt(2), and in the gradient noise only")
    a = ap.parse_args(argv)
    accuracy = positive(a.vertical_accuracy)
    relative = None if a.relative_accuracy is None else positive(a.relative_accuracy)
    basis = (a.basis or "").strip()
    problem = ("Give --vertical-accuracy as a number of metres above 0. There is no default: the figure must come "
               "from the survey or the data provider." if accuracy is None else
               "Give --basis: where the accuracy figure comes from. A figure without a basis is not used."
               if not basis else
               "Give --relative-accuracy as a number of metres above 0, or leave it out."
               if a.relative_accuracy is not None and relative is None else None)
    if problem:
        print(f"Error: {problem}", file=sys.stderr)
        return 1
    try:
        plan = plan_io.load(a.folder, a.plan, draft=True)
        config = plan.config
        surface = plan_io.open_raster(plan.folder / "raster" / "work-dem.tif")
        window, spacing = common.value(config, "metrics.window_m"), plan.info["spacing_m"]
        difference_m = difference_error(accuracy, relative)
        noise_pct = difference_m / window * 100.0
        tolerance = common.value(config, "guidelines.contour_tol_m")
        report = {
            "plan": plan.label, "plan_id": plan.id, "draft": plan.draft,
            "vertical_accuracy_m": accuracy, "basis": a.basis, "relative_accuracy_m": relative,
            "row_spacing_m": spacing,
            "sideways": {"formula": "vertical_accuracy_m / slope (slope as a ratio)",
                         "slope_floor_pct": SLOPE_FLOOR_PCT, "sample_step_m": SAMPLE_STEP_M,
                         "guide_rows": sideways(surface, plan.rows.geometry[plan.rows.k == 0], accuracy, spacing),
                         "all_rows": sideways(surface, plan.rows.geometry, accuracy, spacing)},
            "gradient_noise": {"formula": ("sqrt(2) * " if relative is None else "")
                                          + "accuracy_used_m / window_m * 100",
                               "window_m": window,
                               "accuracy_used_m": accuracy if relative is None else relative,
                               "accuracy_kind": "absolute" if relative is None else "relative",
                               "noise_pct": round(noise_pct, 5), "upper_estimate": relative is None},
            "noise_factor": NOISE_FACTOR,
            "thresholds": thresholds(config, noise_pct, difference_m),
            "contour_tolerance": {"key": "guidelines.contour_tol_m", "value_m": tolerance,
                                  "ratio": round(tolerance / accuracy, 4),
                                  "within_noise": tolerance < NOISE_FACTOR * accuracy},
            "context": context(plan.folder),
            "formulas_are": "inference",
            "assumptions": list(ASSUMPTIONS),
        }
        out = Path(a.out) if a.out else plan.folder / "result"
        plan_io.write_files(out, {
            f"{plan.name}-accuracy.json": json.dumps(report, indent=1, ensure_ascii=False, allow_nan=False) + "\n",
            f"{plan.name}-accuracy.md": markdown(report)})
    except plan_io.PlanError as error:
        print(f"Error: {error}", file=sys.stderr)
        return error.code
    except plan_io.UNREADABLE as error:
        print(f"Error: the report cannot be made from this folder: {error}", file=sys.stderr)
        return 1
    every = report["sideways"]["all_rows"]
    within = [t["key"] for t in report["thresholds"] if t["within_noise"]]
    print(plan.label)
    print(f"Level line, sideways: median {metres(every['median_m'])}, 90th percentile {metres(every['p90_m'])}; "
          f"above the row spacing on {share(every['share_above_row_spacing'])} of the length, undefined (flat) on "
          f"{share(every['share_undefined'])}.")
    print(f"Gradient noise over {window:g} m: {noise_pct:.3f} %. Within noise: {', '.join(within) or 'none'}.")
    print(f"Report: {out / f'{plan.name}-accuracy.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
