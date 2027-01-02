"""How a finished plan divides the land: tree strips, alleys, headlands and land that no row reaches.

    bash <skill>/scripts/run.sh area_table <folder> [--plan <family or id>] [--draft] [--out <dir>] --strip-width <m>

prints the table and writes `<out>/<name>-area-table.csv` (`part,area_m2,area_ha`: the four parts,
`workable`, then one line `excluded: <reason>` for every reason). Other scripts use it as a module:

    import area_table
    table = area_table.area_table(plan, strip_width_m)      # raises plan_io.PlanError
    # {"parts": {"tree_strips": m2, "alleys": m2, "headlands": m2, "unreached": m2},
    #  "workable_m2": m2, "excluded": [(reason, m2)]}

The strip width is the full width of the ground that a tree row takes out of the alley, both sides of the
row together: the strip that is not mown, grazed or cropped. A `row_setback_m` of the site file counts from
the row to one side: if all of it is out of use, the strip is twice as wide. The plan does not hold it, so `--strip-width` is required and is
never guessed.

The parts. The workable land (`base/landform.gpkg|workable_area`, without the excluded land) is split
into four parts. Every piece of ground counts once, in the first part of this order that holds it:

1. `headlands`: the layer `headlands` of the plan's `pattern.gpkg`, the land for turning.
2. `tree_strips`: the ground within half of the strip width of a row. The strip ends flat at the end
   of the row.
3. `alleys`: the rest of the ground within half a row spacing of a row, also with flat ends. This is
   the coverage rule M-E10 of `measure_rows.py`. The row spacing is the one that the plan was drawn
   with (`pattern.row_spacing_m`).
4. `unreached`: the rest of the workable land. No row is near enough to work it with the pattern:
   corners, the bands beyond the outer rows and beyond the row ends, gaps that are wider than the
   row spacing.

So a headland that overlaps a tree strip is headland only, and the four parts add up to `workable_m2`.

Excluded land (`base/landform.gpkg|excluded_areas`) is listed apart, by its `reason`, and is in none of
the four parts: it is never an alley, also when the workable layer still holds it. Polygons of one
reason that overlap count once; land with two reasons is listed under both, so the excluded lines can
add up to more than the excluded land.

What is checked. The rows and the headlands are files of the plan: their checksums in
`result/plan.json` are checked (`plan_io`). The landform layers belong to the run, not to one plan,
and have no checksum there: they are read as they are. The areas are flat map areas in the plan's
projection, not areas along the slope.

The table describes the drawing. It is not a survey and not proof of eligibility for any grant: a
scheme has its own definitions of a tree strip, of an alley and of the eligible area.

A subsoiling plan has no trees and no alleys: it is refused.

Exit codes as in `plan_io`: 0 done; 1 the folder, a layer or the strip width cannot be used, a subsoiling plan, or the
output cannot be written; 2 there is no plan to use (a failed plan needs `--draft`, and its table is
marked DRAFT).
"""
from __future__ import annotations

import math
import sys

import shapely

import common
import plan_io

LABELS = {"tree_strips": "Tree strips", "alleys": "Alleys", "headlands": "Headlands (turning)",
          "unreached": "Not reached by the rows"}
NOTICE = ("This table describes the drawing. It is not proof of eligibility for any grant: check the areas "
          "against the definitions of the scheme.")


def _length(value, what):
    """The value as a length above 0 in metres, or PlanError with code 1."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
        raise plan_io.PlanError(f"The {what} is {value!r}: it has to be a length above 0, in metres.", 1)
    return float(value)


def _polygons(frame):
    """The polygons of a layer as one valid geometry; lines, points and empty shapes have no area."""
    shapes = [g for g in frame.geometry.values if g is not None and not g.is_empty]
    return shapely.union_all(shapely.make_valid(shapes)) if shapes else shapely.Polygon()


def _landform(plan):
    """The workable land and the excluded land of the run. Output: (workable geometry, excluded frame or
    None when the run has no such layer). Raises PlanError with code 1."""
    path = plan.folder / "base" / "landform.gpkg"
    try:
        frames = [plan_io._read_gpkg(path, "workable_area")]
        if "excluded_areas" in common.gpkg_layers(path):
            frames.append(plan_io._read_gpkg(path, "excluded_areas"))
            frames[1]["reason"].astype(str)
        for frame in frames:
            if len(frame) and frame.crs != plan.rows.crs:
                raise plan_io.PlanError(f"{path} cannot be used: its projection ({frame.crs}) is not the "
                                        f"projection of the plan ({plan.rows.crs}).", 1)
    except plan_io.MISSHAPEN as error:
        raise plan_io.PlanError(f"{path} cannot be read (layers workable_area and excluded_areas): {error}",
                                1) from None
    workable = _polygons(frames[0])
    if workable.is_empty:
        raise plan_io.PlanError(f"{path} cannot be used: its layer workable_area holds no land.", 1)
    return workable, frames[1] if len(frames) > 1 else None


def area_table(plan, strip_width_m):
    """The areas of the parts of one plan.

    Input: plan (plan_io.Plan), strip_width_m (full width of a tree strip, metres, above 0).
    Output: {"parts": {"tree_strips": m2, "alleys": m2, "headlands": m2, "unreached": m2},
    "workable_m2": m2, "excluded": [(reason, m2)]}: floats; the parts add up to `workable_m2`; the
    reasons in alphabetical order. The order of the parts and the rules are in the module text.
    Raises plan_io.PlanError with code 1.
    """
    if plan.use == "subsoiling":
        raise plan_io.PlanError("This is a subsoiling plan: its rows are ripped lines, so there are no tree strips "
                                "and no alleys to measure.", 1)
    width = _length(strip_width_m, "strip width")
    spacing = _length(plan.setting("pattern.row_spacing_m"), "row spacing of the plan (pattern.row_spacing_m)")
    rest, excluded_layer = _landform(plan)
    excluded = []
    if excluded_layer is not None and len(excluded_layer):
        rest = rest.difference(_polygons(excluded_layer))
        excluded = [(reason, float(_polygons(group).area))
                    for reason, group in excluded_layer.groupby(excluded_layer["reason"].astype(str))]
    if rest.is_empty:
        raise plan_io.PlanError("The excluded land covers all of the workable land: no area is left to divide.", 1)
    workable_m2 = float(rest.area)
    rows = [g for g in plan.rows.geometry.values if g is not None and not g.is_empty]
    zones = {"headlands": _polygons(plan._layer("pattern.gpkg", "headlands")),
             "tree_strips": shapely.union_all([g.buffer(width / 2, cap_style="flat") for g in rows]),
             "alleys": shapely.union_all([g.buffer(spacing / 2, cap_style="flat") for g in rows])}
    found = {}
    for part, zone in zones.items():    # the order of the module text: the ground goes to the first part that holds it
        found[part] = float(rest.intersection(zone).area)
        rest = rest.difference(zone)
    found["unreached"] = float(rest.area)
    return {"parts": {part: found[part] for part in LABELS}, "workable_m2": workable_m2, "excluded": excluded}


def main(argv=None):
    ap = plan_io.parser("Print how a finished plan divides the land (tree strips, alleys, headlands, land that no "
                        "row reaches) and write the table.")
    ap.add_argument("--strip-width", type=float, required=True, metavar="M",
                    help="full width of the ground that one tree row takes out of the alley, in metres")
    a = ap.parse_args(argv)
    try:
        plan = plan_io.load(a.folder, a.plan, a.draft)
        table = area_table(plan, a.strip_width)
        lines = ([(part, LABELS[part], m2) for part, m2 in table["parts"].items()]
                 + [("workable", "Workable land", table["workable_m2"])]
                 + [(f"excluded: {reason}", f"Excluded: {plan_io.CONTROL.sub('?', reason)}", m2)
                    for reason, m2 in table["excluded"]])
        target = plan.out_folder(a.out) / f"{plan.name}-area-table.csv"
        plan_io.write_files(target.parent, {target.name: plan_io.csv_text(
            [["part", "area_m2", "area_ha"], *[(part, f"{m2:.2f}", f"{m2 / 10000:.4f}") for part, _, m2 in lines]])})
    except plan_io.PlanError as error:
        return plan_io.fail(error)
    print(f"{plan.label} (drawing {plan.fingerprint})")
    print(f"Tree strips {a.strip_width:g} m wide; rows {plan.setting('pattern.row_spacing_m'):g} m apart.")
    print(f"{'part':<34} {'m2':>12} {'ha':>9} {'share':>7}")
    for part, label, m2 in lines:
        share = "" if part.startswith("excluded: ") else f"{100 * m2 / table['workable_m2']:.1f}%"
        print(f"{label:<34} {m2:>12.0f} {m2 / 10000:>9.2f} {share:>7}")
    print("Every piece of workable land counts once: headlands first, then tree strips, then alleys. Excluded land "
          "is in none of them. The landform layers have no checksum in the plan.")
    print(NOTICE)
    print(f"Table: {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
