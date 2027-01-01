# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#   "numpy==2.5.5", "scipy==1.18.1", "rasterio==1.5.2", "pyogrio==0.13.0",
#   "shapely==2.2.0", "geopandas==1.2.0", "pandas==3.1.2", "pyproj==3.8.0", "affine==3.0.1",
# ]
# ///
"""Let one storm fall on the finished plans of a keyline-design run and compare them.

    uv run --script compare_plans.py keyline-plan --soil loam --rain 40 --minutes 60 --out rain

The folder is the output of make_plan. Every plan is compared with the same land without any
ripping, on moist and on wet soil. Soil values are averages per texture class from Rawls,
Brakensiek and Miller (1983), Table 2; a field differs from them by a factor of several.
Writes rain.md, task.json and the simulator's own results.
"""
import argparse
from contextlib import redirect_stdout
import io
import json
import math
import os
from pathlib import Path
import sys

import pyogrio
import rasterio
import shapely

import simulate
from metrics import new_strips
from plan import check_survey, read_file, sha, survey, title

# Conductivity in cm/h, suction head in cm, effective porosity (Rawls et al. 1983, Table 2).
SOILS = {
    "sand": (11.78, 4.95, 0.417), "loamy-sand": (2.99, 6.13, 0.401), "sandy-loam": (1.09, 11.01, 0.412),
    "loam": (0.34, 8.89, 0.434), "silt-loam": (0.65, 16.68, 0.486), "sandy-clay-loam": (0.15, 21.85, 0.330),
    "clay-loam": (0.10, 20.88, 0.309), "silty-clay-loam": (0.10, 27.30, 0.432), "sandy-clay": (0.06, 23.90, 0.321),
    "silty-clay": (0.05, 29.22, 0.423), "clay": (0.03, 31.63, 0.385)}
EMPTY_PORES = {"moist": 0.5, "wet": 0.1}    # share of the pores that can still take water
MAX_CELLS = 30_000


def measured_files(folder, p, item):
    """Check each file once, including reports that predate the planner's checksum list."""
    files = folder / "plans" / p["id"]
    checks = p.get("file_sha256", {})
    if not isinstance(checks, dict):
        raise ValueError(f"{files}: invalid file_sha256 in result/plan.json.")
    report = files / "summary.json"
    if "summary.json" in checks and (not report.is_file() or sha(report) != checks["summary.json"]):
        raise ValueError(f"{report} differs from result/plan.json. Copy the run again.")
    m = None
    if report.is_file():
        m = read_file(report)
        if not isinstance(m, dict) or not isinstance(m.get("file_sha256"), dict):
            raise ValueError(f"Invalid measurement in {report}.")
    for key, name in (("rows", "pattern.gpkg"), ("passes", "passes.gpkg"), ("skip", "no-rip.gpkg")):
        sources = [("result/plan.json", checks)] if "file_sha256" in p else []
        if m is not None and key != "skip":
            sources.append(("summary.json", m["file_sha256"]))
        actual = sha(files / name) if sources and key in item else None
        for label, expected in sources:
            if (key in item) != (name in expected) or (key in item and actual != expected[name]):
                raise ValueError(f"{files / name} differs from {label}. Copy the run again.")
    return m


def task(folder, soil, rain_mm, minutes, *, sensitivity=False, rip_budget_m=None, fewest_rip_pieces=False):
    """The simulator's task for one design folder. Paths are relative to that folder."""
    plan = json.loads((folder / "result" / "plan.json").read_text(encoding="utf-8"))
    if plan["sketch"] or not plan["plans"]:
        raise ValueError("The folder holds only a sketch. Rain can only be compared on finished plans.")
    k, suction, porosity = SOILS[soil]
    with rasterio.open(folder / "raster" / "work-dem.tif") as dem:
        cell, crs = dem.res[0], dem.crs
        external_mask = any(f.lower().endswith(".msk") for f in dem.files)
    merging = max(1, math.ceil(math.sqrt(plan["area_ha"] * 1e4 / cell ** 2 / MAX_CELLS)))
    terrain = {"dem": "raster/work-dem.tif", "boundary": "data/boundary.gpkg|boundary",
               "window_m": max(10.0, 2 * cell * merging), "merging": merging}
    avoid = folder / "data" / "avoid.gpkg"
    if avoid.exists():
        terrain["exclude"] = [f"data/avoid.gpkg|{name}" for name, _ in pyogrio.list_layers(avoid)]
    if "avoided" in plan and (not isinstance(plan["avoided"], list)
                              or len(plan["avoided"]) != len(terrain.get("exclude", []))):
        raise ValueError("The number of layers in data/avoid.gpkg differs from result/plan.json. Copy the run again.")
    states = {name: {
        "k_mm_h": k * 10, "suction_mm": round(suction * 10 * porosity * share, 2), "outer_fraction": 0,
        "dt_s": 5, "after_rain_s": 3600, "microrelief_mm": 2, "manning": 0.24, "width_m": 0.4,
        "cross_section_m2": 0.01, "multiplier": 2, "conducts": True, "strip_n": 0.12} for name, share in EMPTY_PORES.items()}
    if sensitivity:
        for name in EMPTY_PORES:
            states[name + "-slot"] = dict(states[name], multiplier=1.)
            states[name + "-none"] = dict(states[name], multiplier=1., cross_section_m2=0., conducts=False)
    third = minutes * 20
    rains = {"storm": {"role": "search", "starts": "2000-01-01T00:00:00Z", "source": "design storm, invented",
                       "rain": [[third, rain_mm / 6], [third, rain_mm * 2 / 3], [third, rain_mm / 6]]}}
    if type(fewest_rip_pieces) is not bool or (fewest_rip_pieces and rip_budget_m is None):
        raise ValueError("--fewest-rip-pieces needs --rip-budget-m.")
    if rip_budget_m is not None:
        simulate.number(rip_budget_m, "rip_budget_m", .001)
    plans = [{"id": "untreated", "subsoiling": "none"}]
    site = None
    for p in plan["plans"]:
        title(p["id"])
        files = f"plans/{p['id']}"
        item = {"id": p["id"], "subsoiling": "tree_row", "rows": f"{files}/pattern.gpkg|rows",
                "tree_spacing_m": p["tree_spacing_m"]}
        if p["passes_m"]:
            item |= {"subsoiling": "everything", "passes": f"{files}/passes.gpkg|passes"}
        if (folder / files / "no-rip.gpkg").is_file():    # the stretches that the plan says not to rip
            item["skip"] = f"{files}/no-rip.gpkg|do_not_rip_area"
        elif any(simulate.number(p.get(key, 0), key) > 0 for key in ("risk_share", "steep_m", "to_valley_m")):
            raise ValueError(f"{files}/no-rip.gpkg is missing for a plan with risky stretches. Copy the run again.")
        m = measured_files(folder, p, item)
        if m is not None:
            if site is None:
                if external_mask:
                    raise ValueError("The design's work-dem.tif must not depend on an external mask.")
                land = simulate.layer_name(str(folder / terrain["boundary"]), crs)
                excluded = shapely.union_all([simulate.layer_name(str(folder / path), crs)
                                              for path in terrain.get("exclude", [])])
                site = survey(land, excluded, folder / terrain["dem"])
            # draw_variant writes measurements to four decimals. Keep the full spacing for the trees.
            spacing = simulate.number(item["tree_spacing_m"], "tree_spacing_m", .001)
            check_survey(m, site, round(spacing, 4))
        else:
            print(f"Warning: no {files}/summary.json to verify the site against the older drawing.", file=sys.stderr)
        if rip_budget_m is not None:
            item["rip_budget_m"] = rip_budget_m
            if fewest_rip_pieces:
                item["fewest_rip_pieces"] = True
        plans.append(item)
    titles = {p["id"]: p["title"] + ("" if p["ok"] else " (draft)") for p in plan["plans"]}
    return {"version": 1, "terrain": terrain, "states": states, "rains": rains, "plans": plans,
            "limits": {"min_mm": 0.0001, "min_cv": 0.000001, "worsening_pct": 1, "earth_m3": 0}}, titles


def _ranking(plans, titles, runs, control_ok):
    if not control_ok:
        return ["Check the runs with both effects off before ranking the plans."]
    if len(plans) < 2:
        return ["Only one plan was drawn. Compare its gains with untreated land above."]

    leaders = {}
    for label, case in runs.items():
        totals = {p["id"]: p["cases"][case]["infiltration_m3"] for p in plans}
        best = max(totals.values())
        # Compare raw totals before rounding. The sensitivity table shows 0.001 m³ steps.
        leaders[label] = [name for name, total in totals.items() if total + 0.001 > best]
    first = next(iter(leaders.values()))
    if len(first) == 1 and all(group == first for group in leaders.values()):
        name = titles.get(first[0], first[0])
        return [f"{name} leads in both main runs and both runs with the slot alone."]

    tied = any(len(group) > 1 for group in leaders.values())
    lines = ["No plan leads outright in all four runs. Differences below 0.001 m³ count as ties."
             if tied else "The lead changes.", ""]
    for label, group in leaders.items():
        names = ", ".join(titles.get(name, name) for name in group)
        lines.append(f"- {label} — " + (f"tie ({names})" if len(group) > 1 else names))
    return lines


def _area(m2):
    return "<0.1 m²" if 0 < m2 < .1 else f"{m2:,.1f} m²"


def _rip_pieces(plans, base, titles):
    if any("nominal_piece_count" not in p for p in plans):
        return []  # Earlier results have only the total length.

    def metres(value):
        if 0 < value < .001:
            return "<0.001 m"
        return f"{value:,.3f}".rstrip("0").rstrip(".") + " m"

    lines = ["## Modelled rip pieces", "",
             "Each piece follows a row or a pass between rows after breaks, skips and any length limit. "
             "These are centreline lengths before the model fits strips to the grid. "
             "The ends of pieces do not tell you where the machine turns, how many passes it makes "
             "or how long the work takes.", "",
             "| Plan | Nominal total | Pieces | Shortest | Median |", "|---|---:|---:|---:|---:|"]
    for p in plans:
        name = "No ripping" if p is base else titles.get(p["id"], p["id"])
        count = p["nominal_piece_count"]
        if type(count) is not int or count < 0:
            raise ValueError("Invalid nominal_piece_count.")
        total = simulate.number(p["nominal_subsoiling_m"], "nominal_subsoiling_m")
        shortest = middle = "–"
        if count:
            shortest = metres(simulate.number(p["nominal_shortest_piece_m"], "nominal_shortest_piece_m"))
            middle = metres(simulate.number(p["nominal_median_piece_m"], "nominal_median_piece_m"))
        lines.append(f"| {name} | {metres(total)} | {count:,} | {shortest} | {middle} |")
    return lines + [""]


def _treated(case, state, area):
    length = simulate.number(case["subsoiling_m"], "subsoiling_m")
    if state is None:
        return "–" if length else "0 m² (0.0%)"
    width = simulate.number(state["width_m"], "width_m", 1e-6)
    if not length or (state["multiplier"] == 1 and state["cross_section_m2"] == 0):
        return "0 m² (0.0%)"
    # strip_area returns the fitted cell intersections divided by width. The
    # case sums those lengths, unlike the plan summary (maximum across widths).
    covered = length * width
    if covered > area and not math.isclose(covered, area, rel_tol=1e-12):
        raise ValueError("The treated area exceeds the modelled land.")
    covered = min(covered, area)
    share = covered / area
    percent = "<0.1%" if share < .001 else f"{share:.1%}"
    return f"{_area(covered)} ({percent})"


def _outflows(plans, base, titles, runs, states, area):
    lines = ["| Run | Plan | Treated area | Left the land | Change vs no ripping | Highest 5-minute average outflow |",
             "|---|---|---:|---:|---:|---:|"]
    for key, label in runs:
        state = states[key.split(".")[0]] if states is not None else None
        reference = simulate.number(base["cases"][key]["outflow_m3"], "outflow_m3")
        for plan in plans:
            case = plan["cases"][key]
            name = "No ripping" if plan is base else titles.get(plan["id"], plan["id"])
            volume = simulate.number(case["outflow_m3"], "outflow_m3")
            amount = "<1 m³" if volume and not round(volume) else f"{volume:,.0f} m³"
            change = "–"
            if plan is not base and round(reference) > 0:
                delta = (volume - reference) / reference
                if math.isfinite(100 * delta):
                    change = f"{delta:+.1%}" if abs(delta) >= .0005 else "0.0%"
            lines.append(f"| {label.capitalize()} | {name} | {_treated(case, state, area)} | "
                         f"{amount} | {change} | {case['peak_l_s']:.0f} l/s |")
    return lines


def table(outcome, titles, soil, rain_mm, minutes, *, rip_budget_m=None, states=None):
    def metres(value):
        if rip_budget_m is None:
            return f"{value:,.0f}"
        return f"{value:,.3f}".rstrip("0").rstrip(".")

    area = simulate.number(outcome["area_m2"], "area_m2")
    if not area:
        raise ValueError("The modelled area must be positive.")
    base = next(p for p in outcome["plans"] if p["id"] == "untreated")
    loads = {(p, rain) for source, p, rain in new_strips(outcome.get("log", [])) if source == base["id"]}
    lines = [f"# {rain_mm:g} mm of rain in {minutes:g} minutes on {soil}", "",
             "A comparison between plans on a computer model. It is not a forecast of the water on this land.", "",
             f"The grid covers {_area(area)} of land."]
    if "outer_m2" in outcome:
        outer = simulate.number(outcome["outer_m2"], "outer_m2")
        lines.append(f"The model also includes {_area(outer)} of outside catchments. Only the assumed share "
                     "of rain on those catchments enters the land." if outer else
                     "The model assumes no inflow from outside. Actual runoff from upslope is unknown.")
    lines.append("")
    rules = {p.get("fewest_rip_pieces", False) for p in outcome["plans"] if p is not base}
    if len(rules) > 1:
        raise ValueError("Use the same ripping rule on every treated plan in this comparison.")
    if True in rules:
        if rip_budget_m is None:
            raise ValueError("Fewest pieces needs a fixed length.")
        lines += [f"**Fixed length:** each treated plan uses {metres(rip_budget_m)} m of ripping. "
                  "Tree positions stay fixed. Turns, travel time and the number of passes can differ.", "",
                  "**Fewest pieces.** After breaks and skips the model takes the longest pieces first "
                  "until they can cover the budget. It keeps the same fraction around the centre of each "
                  "selected piece. This can concentrate ripping in one part of the field. "
                  "The choice uses length alone, before fitting and water tests.", ""]
    elif rip_budget_m is not None:
        lines += [f"**Fixed length:** each treated plan uses {metres(rip_budget_m)} m of ripping. "
                  "After breaks and skips, the model keeps the same fraction around the centre of each "
                  "eligible stretch of that plan. Tree positions stay fixed. This compares length only. "
                  "Turns, travel time and the number of passes can differ.", ""]
    lines += _rip_pieces(outcome["plans"], base, titles)
    ranking_cases, control_ok = {}, True
    for state in EMPTY_PORES:
        case = f"{state}.storm"
        lines += [f"## {state.capitalize()} soil at the start", ""]
        if states is not None:
            lines += [f"The main run uses strips {states[state]['width_m']:g} m wide.", ""]
        lines += ["| Plan | Soaked in | More than without ripping | Ripped length | Gain per km | Driest quarter | Unevenness |",
                  "|---|---:|---:|---:|---:|---:|---:|"]
        for p in outcome["plans"]:
            c, b = p["cases"][case], base["cases"][case]
            more = c["infiltration_m3"] - b["infiltration_m3"]
            length = c["subsoiling_m"]
            gain = "–" if p is base else f"{more:+.1f} m³"
            if p is not base and b["infiltration_m3"] > 0:
                gain += f" ({more / b['infiltration_m3']:+.1%})"
            per_km = f"{more * 1000 / length:+.2f} m³/km" if length > 0 else "–"
            name = "No ripping" if p is base else titles.get(p["id"], p["id"])
            lines.append(f"| {name} | {c['infiltration_m3'] / area * 1000:.1f} mm | "
                         f"{gain} | {metres(length)} m | {per_km} | {c['lower_quarter_mm']:.1f} mm | {c['cv']:.3f} |")
        lines.append("")
        slot, off = f"{state}-slot.storm", f"{state}-none.storm"
        controls = all(slot in p["cases"] and off in p["cases"] for p in outcome["plans"])
        runs = [(case, "main run"), (slot, "slot alone"), (off, "both effects off")]
        lines += _outflows(outcome["plans"], base, titles, runs if controls else runs[:1], states, area) + [""]
        if controls:
            ranking_cases[f"{state.capitalize()} soil, main run"] = case
            ranking_cases[f"{state.capitalize()} soil, slot alone"] = slot
            reversed_gain, failed_control = [], []
            lines += ["### Does the gain depend on faster infiltration?", "",
                      "Extra water soaked in relative to untreated land in each run. With the slot alone, water can "
                      "still collect and move along the slot. With both effects off, the gain should be zero.", "",
                      "| Plan | Slot and faster infiltration | Slot alone | Both effects off |",
                      "|---|---:|---:|---:|"]
            for p in outcome["plans"]:
                if p is base:
                    continue
                gains = [p["cases"][key]["infiltration_m3"] - base["cases"][key]["infiltration_m3"]
                         for key in (case, slot, off)]
                name = titles.get(p["id"], p["id"])
                lines.append(f"| {name} | " + " | ".join(f"{g:+.3f} m³" for g in gains) + " |")
                # Flag changes visible at the precision printed in this table.
                main_gain, slot_gain, residual = (round(g, 3) for g in gains)
                if main_gain * slot_gain < 0:
                    reversed_gain.append(name)
                if residual:
                    failed_control.append(name)
            lines += ["", "If the advantage disappears or reverses with the slot alone, check the effect of ripping "
                      "on infiltration in the field before relying on it.", ""]
            if reversed_gain:
                lines += [f"The gain changes sign with the slot alone for {', '.join(reversed_gain)}.", ""]
            if failed_control:
                control_ok = False
                lines += [f"The run with both effects off differs from untreated land for {', '.join(failed_control)}. "
                          "Check this comparison before using it.", ""]
        notes = []
        for p in outcome["plans"]:
            affected = [label for key, label in runs if (p["id"], key) in loads]
            if affected:
                notes.append(f"- {titles.get(p['id'], p['id'])} ({', '.join(affected)})")
        if notes:
            lines += ["### New flow along a ripped strip", "",
                      "Compared with untreated land, the model found flow in a strip where there was none before. "
                      "Check where this water goes and inspect the receiving ground on site. "
                      "The model cannot tell whether it will do harm.", "", *notes, ""]
    if len(ranking_cases) == 2 * len(EMPTY_PORES):
        drawn = [p for p in outcome["plans"] if p is not base]
        lines += ["## Total infiltration among drawn plans", "", *_ranking(drawn, titles, ranking_cases, control_ok), ""]
    return "\n".join(lines + [
        f"Computed on {outcome['cell_m']:g} m cells. **Soaked in** is the average over the whole land. **Driest quarter** is the average of the quarter of the land "
        "that got the least. **Unevenness** is the relative scatter between squares: lower is more even.", "",
        "**Gain per km** divides the change in water soaked in across the whole site by the kilometres actually "
        "ripped in the model. A plan with more ripping can gain more water in total but less per kilometre. "
        "A dash marks a missing comparison or a zero denominator.", "",
        "**Treated area** shows how much of the grid the active strips cover after skips and any length limit. "
        "The slot alone still counts. With both effects off the model treats no land.", "",
        "**Change vs no ripping** compares the volume leaving the land with untreated land in the same run. "
        "A negative value means less water left. A dash also applies when untreated outflow rounds to 0 m³.", "",
        "In the main comparison, soil values are averages for the texture class. A ripped strip takes in "
        "water twice as fast and carries it along its slot. Trees use no water. "
        "The stretches that the plan marks as \"do not rip\" are left unripped.", "",
        "A difference of a few percent between plans is within what these assumptions can move."]) + "\n"


def fit_grid(task):
    """Choose once, before testing any plan. Keep the original grid whenever it fits."""
    terrain = task["terrain"]
    n = terrain["merging"]
    # Bound both the native raster check and the number of candidate grids.
    if n not in (2, 3, 4) or "offset" in terrain:
        return ""
    try:
        simulate.water_grid(task)
        return ""
    except ValueError as original:
        # A coarser block can extend beyond the surveyed strip. Never use a shift
        # to hide a hole in the land or its drainage rim on the source grid.
        try:
            simulate.water_grid({"terrain": dict(terrain, merging=1)})
        except ValueError:
            raise original from None
        placement_error, too_large = None, False
        for size in (n, n - 1):
            for y in range(size):
                for x in range(size):
                    if (size, x, y) == (n, 0, 0):
                        continue
                    candidate = dict(terrain, merging=size, offset=[x, y])
                    try:
                        grid = simulate.water_grid({"terrain": candidate})
                    except ValueError:
                        continue
                    if grid.is_inside.sum() > 2 * MAX_CELLS:
                        too_large = True
                        continue
                    # A complete rim is not enough. A tree near the edge can land
                    # in a block whose centre is outside the field after a shift.
                    forbidden = shapely.union_all([simulate.layer_name(v, grid.crs) for v in terrain.get("exclude", [])])
                    try:
                        for p in task["plans"]:
                            for width in sorted({s["width_m"] for s in task["states"].values()}):
                                simulate.pattern(grid, p, forbidden, None, width)
                    except ValueError as exc:
                        placement_error = exc
                        continue
                    task["terrain"] = candidate
                    return (f"The original {n} × {n} grid blocks did not fit the elevation data. All plans use "
                            f"{size} × {size} blocks with the offset (columns, rows) set to ({x}, {y}). "
                            "The original elevation cells and their drainage rim passed the coverage check. "
                            "A different grid can change the result.")
        if placement_error is not None:
            raise placement_error from None
        if too_large:
            raise ValueError(f"The alternative grids with a complete rim exceed the comparison limit "
                             f"of {2 * MAX_CELLS:,} cells inside the field.") from None
        raise


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path, help="output folder of make_plan")
    ap.add_argument("--soil", required=True, choices=SOILS, help="texture class of the topsoil")
    ap.add_argument("--rain", type=float, default=40, help="depth of the storm in mm (default 40)")
    ap.add_argument("--minutes", type=float, default=60, help="length of the storm (default 60)")
    ap.add_argument("--maps", action="store_true", help="also write GeoTIFF maps per plan")
    ap.add_argument("--rip-budget-m", type=float,
                    help="compare a fixed total length of ripping in metres on each treated plan")
    ap.add_argument("--fewest-rip-pieces", action="store_true",
                    help="allocate --rip-budget-m to as few eligible pieces as possible, longest first")
    ap.add_argument("--sensitivity", action="store_true",
                    help="also test the slot alone and both ripping effects off (three times as many cases)")
    ap.add_argument("--out", type=Path, required=True, help="new folder for the results")
    a = ap.parse_args(argv)
    out = a.out.resolve()
    try:
        if not 1 <= a.rain <= 500 or not 5 <= a.minutes <= 2880:
            raise ValueError("Rain must be 1 to 500 mm and the storm 5 to 2880 minutes.")
        if not (a.folder / "result" / "plan.json").is_file():
            raise ValueError(f"{a.folder} is not an output folder of make_plan (result/plan.json is missing).")
        if out.exists():
            raise FileExistsError(f"The target already exists, give a new folder: {out}")
        k, titles = task(a.folder, a.soil, a.rain, a.minutes, sensitivity=a.sensitivity,
                         rip_budget_m=a.rip_budget_m, fewest_rip_pieces=a.fewest_rip_pieces)
        os.chdir(a.folder)    # the task's paths are relative to the design folder
        note = fit_grid(k)
        with redirect_stdout(io.StringIO()):    # its search verdict does not apply to this comparison
            simulate.run_it(k, out, maps=a.maps)
        outcome = json.loads((out / "outcome.json").read_text(encoding="utf-8"))
        text = table(outcome, titles, a.soil, a.rain, a.minutes, rip_budget_m=a.rip_budget_m, states=k["states"])
        if note:
            text += "\n" + note + "\n"
        (out / "rain.md").write_text(text, encoding="utf-8")
    except (OSError, ValueError, RuntimeError, ArithmeticError, KeyError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    print("\n" + text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
