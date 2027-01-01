# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#   "numpy==2.5.5", "scipy==1.18.1", "rasterio==1.5.2", "pyogrio==0.13.0",
#   "shapely==2.2.0", "geopandas==1.2.0", "pandas==3.1.2", "pyproj==3.8.0", "affine==3.0.1",
# ]
# ///
"""Let several storms fall on several soils and table, case by case, what every plan gained.

    uv run --script rain_matrix.py keyline-plan --soil loam --rain 40 60 --out rain-matrix
    uv run --script rain_matrix.py --outcome runs/first/outcome.json --out cases

The folder is the output of make_plan. Every plan runs on the soil class and its neighbours by
conductivity, on moist and on wet soil, under every storm, with and without faster infiltration
in the ripped strip. One soil and one storm cannot show how much those assumptions move the
result. Writes cases.md, cases.json, task.json and the simulator's own results. The table names
no winner: references/rain-matrix.md says why.
"""
import argparse
from contextlib import redirect_stdout
from datetime import datetime, timedelta, timezone
import io
import json
import math
import os
from pathlib import Path
import sys

import shapely

import compare_plans
import simulate

STATES = ("moist", "wet", "moist-slot", "wet-slot")
LANDFORM = "base/report/02-landform.json"


def neighbours(soil):
    """The next coarser class, the class and the next finer one. The end of the scale has one neighbour."""
    rate = compare_plans.SOILS[soil][0]
    order = sorted(compare_plans.SOILS, key=lambda name: -compare_plans.SOILS[name][0])
    # Two classes can share a conductivity. Such a pair is not coarser or finer than each other.
    coarser = [name for name in order if compare_plans.SOILS[name][0] > rate]
    finer = [name for name in order if compare_plans.SOILS[name][0] < rate]
    return coarser[-1:] + [soil] + finer[:1]


def matrix(folder, soil, depths, minutes, *, geometry_only=False):
    """One simulator task for the whole matrix. Paths are relative to the design folder."""
    if not depths or not all(1 <= mm <= 500 for mm in depths) or not 5 <= minutes <= 2880:
        raise ValueError("Rain must be 1 to 500 mm and the storm 5 to 2880 minutes.")
    names = ["storm-" + f"{mm:g}".replace(".", "-") for mm in depths]
    if len(set(names)) != len(names):
        raise ValueError("The same rain depth is given twice.")
    states = {}
    for name in neighbours(soil):
        one, _ = compare_plans.task(folder, name, depths[0], minutes, sensitivity=True)
        states |= {f"{name}-{state}": one["states"][state] for state in STATES}
    # Two storms of one task may not overlap: each starts on its own day, after the longest one has ended.
    gap = timedelta(days=minutes // 1440 + 1)
    rains = {}
    for i, (name, mm) in enumerate(zip(names, depths)):
        task, titles = compare_plans.task(folder, soil, mm, minutes)
        start = datetime(2000, 1, 1, tzinfo=timezone.utc) + i * gap
        rains[name] = dict(task["rains"]["storm"], starts=start.strftime("%Y-%m-%dT%H:%M:%SZ"))
    task |= {"states": states, "rains": rains}
    if geometry_only:
        for p in task["plans"]:
            p.pop("skip", None)
    return task, titles


def rippable(task):
    """Metres that the model can rip on each treated plan. Run it in the design folder, on the fitted grid."""
    grid = simulate.water_grid(task)
    terrain = task["terrain"]
    forbidden = shapely.union_all([simulate.layer_name(v, grid.crs) for v in terrain.get("exclude", [])])
    width = next(iter(task["states"].values()))["width_m"]
    return {p["id"]: simulate.pattern(grid, {k: v for k, v in p.items() if k != "rip_budget_m"}, forbidden,
                                      terrain.get("strip_spacing_m"), width,
                                      terrain.get("half_spacing", False))[3]["subsoiling_m"]
            for p in task["plans"][1:]}


def metres(value):
    """Rounded down, so that a printed length is always a budget that the plan can give."""
    return f"{math.floor(value * 10) / 10:,.1f} m"


def equal_length(task, lengths, budget):
    """Give every plan that is long enough the same ripping length. Returns the shorter plans, left out."""
    simulate.number(budget, "rip_budget_m", .001)
    short = [(p["id"], lengths[p["id"]]) for p in task["plans"][1:] if lengths[p["id"]] < budget]
    if len(short) == len(task["plans"]) - 1:
        raise ValueError(f"No plan has {budget:g} m to rip. The longest has {metres(max(lengths.values()))}.")
    names = {name for name, _ in short}
    task["plans"] = [p for p in task["plans"] if p["id"] not in names]
    for p in task["plans"][1:]:
        p["rip_budget_m"] = budget
    return short


def _range(values):
    low, high = min(values, key=values.get), max(values, key=values.get)
    return {"min": values[low], "min_case": low, "max": values[high], "max_case": high}


def states_beside(outcome, task_file):
    """The states of the run, from the task.json beside the outcome. Empty without that file."""
    if not task_file.is_file():
        return {}
    task = simulate.read_file(task_file)
    rest = {key: value for key, value in task.items() if key != "plans"}
    if simulate.ids_taken([outcome["program"], outcome["source"], rest]) != outcome["shared"]:
        raise ValueError(f"{task_file} belongs to another run than the outcome.")
    return task["states"]


def ripping(state, values):
    """What ripping does in one state. Without its values, only the names of compare_plans tell it."""
    if values is None:
        return ("slot alone" if state.endswith("-slot") else
                "both effects off" if state.endswith("-none") else "not known")
    slot = values["cross_section_m2"] > 0    # without it the strip holds and carries nothing
    if values["multiplier"] == 1:
        return "slot alone" if slot else "both effects off"
    speed = "faster" if values["multiplier"] > 1 else "slower"
    return f"slot and {speed} infiltration" if slot else f"{speed} infiltration alone"


def case_table(outcome, states=None):
    """The water that every plan gained over the first plan, m³, case by case. Nothing is judged."""
    base, *treated = outcome["plans"]
    if not base["cases"] or any(p["cases"].keys() != base["cases"].keys() for p in treated):
        raise ValueError("All plans need the same cases for one table.")
    gains = {p["id"]: {case: p["cases"][case]["infiltration_m3"] - base["cases"][case]["infiltration_m3"]
                       for case in base["cases"]} for p in treated}
    rows = []
    for case in base["cases"]:
        state, _, storm = case.rpartition(".")
        soil, _, moisture = state.removesuffix("-slot").removesuffix("-none").rpartition("-")
        if moisture not in compare_plans.EMPTY_PORES:    # a state of another task: its name stands for the soil
            soil, moisture = state, ""
        rows.append({"case": case, "soil": soil or None, "moisture": moisture or None, "storm": storm,
                     "ripping": ripping(state, (states or {}).get(state)),
                     "influx_m3": max(p["cases"][case]["influx_m3"] for p in outcome["plans"]),
                     "gain_m3": {plan: own[case] for plan, own in gains.items()}})
    return {"base": base["id"], "cases": rows,
            "plans": {name: {"gain_m3": _range(own)} for name, own in gains.items()}}


def inflow(folder):
    """Valley segments that may bring water from outside, or None when the landform report is missing."""
    path = folder / LANDFORM
    if not path.is_file():
        return None
    return list(simulate.read_file(path)["catchments"]["possible_inflow_segments"])


def report(result, titles, *, setup=(), segments=None, checked=True, geometry_only=False, rip_budget_m=None,
           lengths=None, too_short=(), note=""):
    def name(plan):
        return titles.get(plan, plan)

    against = "untreated land" if result["base"] == "untreated" else result["base"]

    def gain(value):
        shown = round(value, 3) + 0.    # no "-0.000"
        return f"{shown:+.3f} m³" + (f" (less than {against})" if shown < 0 else "")

    n = len(result["cases"])
    lines = ["# The plans on other soils and storms", "",
             "A comparison between plans on a computer model. It is not a forecast of the water on this land.", "",
             "This table names no winner, because a rule for naming one failed two tests. "
             "On the benchmark terrain one_valley it did not put a plan above its own copy with every second row "
             "removed. On a tilted plane and an invented valley it did put a plan above its own copy that was only "
             "moved sideways by 0.5 m.", "",
             *setup]
    if geometry_only:
        lines += ["**This is a model comparison, not a ripping plan.** The stretches marked \"do not rip\" are "
                  "ripped here on every plan, so that the drawings alone are compared. "
                  "Do not rip by this run.", ""]
    if rip_budget_m is not None:
        lines += [f"**Fixed length:** each treated plan uses {rip_budget_m:g} m of ripping. Length that the model "
                  "can rip on each plan: " + ", ".join(f"{p}: {metres(m)}" for p, m in lengths.items()) + ".", ""]
        if too_short:
            lines += ["Left out, because they are shorter than that: "
                      + ", ".join(f"{p}: {metres(m)}" for p, m in too_short) + ".", ""]
    lines += [f"## Water gained over {against}", "",
              f"{n} case{'s' if n != 1 else ''}. A case is one soil state under one storm. A gain marked "
              f"\"less than {against}\" means that in this case the plan took in less water than {against}.", "",
              "| Soil | Moisture | Storm | Ripping | " + "".join(f"{name(p)} | " for p in result["plans"]),
              "|---|---|---|---|" + "---:|" * len(result["plans"])]
    for row in result["cases"]:
        lines.append(f"| {row['soil'] or '–'} | {row['moisture'] or '–'} | {row['storm']} | {row['ripping']} | "
                     + "".join(f"{gain(g)} | " for g in row["gain_m3"].values()))
    lines += ["", "## Smallest and largest gain of each plan", "",
              "| Plan | Smallest gain | in case | Largest gain | in case |", "|---|---:|---|---:|---|"]
    for plan, own in result["plans"].items():
        g = own["gain_m3"]
        lines.append(f"| {name(plan)} | {gain(g['min'])} | {g['min_case']} | {gain(g['max'])} | {g['max_case']} |")
    wet = [row["case"] for row in result["cases"] if row["influx_m3"] > 0]
    lines += ["", "## Outside water" if wet else "## Outside water left out", ""]
    if wet:
        others = ""
        if len(wet) < n:
            others = " In all other cases the model let none in."
            if checked and segments:
                others += " Whether this covers the segments below was not checked."
        lines += [f"The model let water in from outside the area (`terrain.outer`) in these cases: {', '.join(wet)}. "
                  f"Their gains include it.{others}", ""]
    left_out = " The model lets no water in from the land above."
    if not checked:
        text = ("No design folder was given, so the valley segments that may bring water in from outside were not "
                "checked.")
    elif segments is None:
        text = f"{LANDFORM} is missing, so the valley segments that may bring water in from outside are not known."
    elif segments:
        text = (f"Runoff from outside may enter the catchments of valley segments {', '.join(segments)} "
                f"({LANDFORM}).")
        left_out = (" This water is left out: the model lets none in from the land above. "
                    "The gains can differ where it arrives.")
    else:
        text = f"{LANDFORM} lists no valley segment with possible inflow."
        left_out += " This does not rule out runoff from outside."
    lines.append(text if wet else text + left_out)
    if note:
        lines += ["", note]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path, nargs="?", help="output folder of make_plan")
    ap.add_argument("--soil", choices=compare_plans.SOILS, help="texture class of the topsoil")
    ap.add_argument("--rain", type=float, nargs="+", help="depths of the storms in mm (default 40)")
    ap.add_argument("--minutes", type=float, help="length of every storm (default 60)")
    ap.add_argument("--rip-budget-m", type=float,
                    help="compare a fixed total length of ripping in metres; shorter plans are left out")
    ap.add_argument("--geometry-only", action="store_true",
                    help="ignore the do-not-rip stretches, to compare the drawings alone")
    ap.add_argument("--outcome", type=Path, help="table a finished simulate run (outcome.json) instead of running")
    ap.add_argument("--out", type=Path, required=True, help="new folder for the results")
    a = ap.parse_args(argv)
    out = a.out.resolve()
    extra = {"geometry_only": False, "rip_budget_m": None, "rippable_m": None, "too_short": [],
             "titles": {}, "note": "",
             "outside_water": {"file": LANDFORM, "checked": False, "segments": None}}
    setup = []
    try:
        if out.exists():
            raise FileExistsError(f"The target already exists, give a new folder: {out}")
        segments = None if a.folder is None else inflow(a.folder)    # before the run changes the folder
        if a.outcome is not None:
            given = [name for name, value in (("--soil", a.soil), ("--rain", a.rain), ("--minutes", a.minutes),
                                              ("--rip-budget-m", a.rip_budget_m),
                                              ("--geometry-only", a.geometry_only)) if value not in (None, False)]
            if given:
                raise ValueError(f"{', '.join(given)} cannot be used with --outcome: nothing is simulated.")
            outcome = simulate.read_file(a.outcome)
            run_id = outcome.pop("id_value", None)
            if run_id != simulate.ids_taken(outcome):
                raise ValueError(f"{a.outcome} is incomplete or was changed after the run.")
            if a.folder is not None and not a.folder.is_dir():
                raise ValueError(f"No such design folder: {a.folder}")
            result = case_table(outcome, states_beside(outcome, a.outcome.with_name("task.json")))
            earlier = a.outcome.with_name("cases.json")    # the matrix run that wrote this outcome
            if earlier.is_file():
                old = simulate.read_file(earlier)
                if not isinstance(old, dict):
                    raise ValueError(f"{earlier} is not a JSON object.")
                if old.get("outcome_id_value") != run_id:
                    raise ValueError(f"{earlier} belongs to another run than the outcome.")
                extra = {key: old.get(key, value) for key, value in extra.items()}
            carried = extra["outside_water"]["segments"]
            if carried is not None and segments not in (None, carried):
                raise ValueError(f"{a.folder}/{LANDFORM} lists other inflow segments than {earlier}.")
            out.mkdir(parents=True)
            setup = [f"Read from a finished run: {a.outcome}.", ""]
        else:
            a.rain, a.minutes = a.rain or [40.], 60 if a.minutes is None else a.minutes
            if a.folder is None or a.soil is None:
                raise ValueError("Give the output folder of make_plan and --soil, or a finished run with --outcome.")
            if not (a.folder / "result" / "plan.json").is_file():
                raise ValueError(f"{a.folder} is not an output folder of make_plan (result/plan.json is missing).")
            k, extra["titles"] = matrix(a.folder, a.soil, a.rain, a.minutes, geometry_only=a.geometry_only)
            extra["geometry_only"] = a.geometry_only
            os.chdir(a.folder)    # the task's paths are relative to the design folder
            extra["note"] = compare_plans.fit_grid(k)
            if a.rip_budget_m is not None:
                lengths = rippable(k)
                print("Length that the model can rip: " + ", ".join(f"{p}: {metres(m)}" for p, m in lengths.items()))
                short = equal_length(k, lengths, a.rip_budget_m)
                if short:
                    print("Left out as too short: " + ", ".join(f"{p}: {metres(m)}" for p, m in short), flush=True)
                extra |= {"rip_budget_m": a.rip_budget_m, "rippable_m": lengths, "too_short": short}
            soils = neighbours(a.soil)
            setup = [f"Soils: {', '.join(soils)}, each moist and wet at the start. Storms: "
                     f"{', '.join(f'{mm:g} mm' for mm in a.rain)} in {a.minutes:g} minutes. Every case runs twice: "
                     "with the ripped strip taking in water twice as fast, and with the slot alone (`-slot`). "
                     "A case is named soil-moisture[-slot].storm.", ""]
            with redirect_stdout(io.StringIO()):    # its search verdict does not apply to this comparison
                outcome = simulate.run_it(k, out)
            result, run_id = case_table(outcome, k["states"]), outcome["id_value"]
        if a.folder is not None:
            if segments is None:    # a folder without the report does not erase what an earlier run read
                segments = extra["outside_water"]["segments"]
            extra["outside_water"] = {"file": LANDFORM, "checked": True, "segments": segments}
        text = report(result, extra["titles"], setup=setup, segments=extra["outside_water"]["segments"],
                      checked=extra["outside_water"]["checked"], geometry_only=extra["geometry_only"],
                      rip_budget_m=extra["rip_budget_m"], lengths=extra["rippable_m"], too_short=extra["too_short"],
                      note=extra["note"])
        (out / "cases.md").write_text(text, encoding="utf-8")
        simulate.dir_codes(out / "cases.json", {"version": 1, **result, **extra, "outcome_id_value": run_id})
    except (OSError, ValueError, RuntimeError, ArithmeticError, KeyError, TypeError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    print("\n" + text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
