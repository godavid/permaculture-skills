"""Find pairs of tree rows with too little room after leaving a strip on each side.

A geometric screen on the drawing. The closest points can be at the ends of rows, across
an obstacle or on rows that do not face each other. No route or turn is being certified.
"""
import json
import math
import sys

import shapely

import common
import plan_io

EPS_M = 1e-6  # Same distance tolerance as the row checks.


def measure(rows, width, setback):
    """Return a closest pair and every pair below the requested centre-to-centre distance."""
    required = width + 2 * setback
    if not (width > 0 and setback >= 0 and math.isfinite(required)):
        raise plan_io.PlanError("Give a positive width and a nonnegative setback with a finite total in metres.", 1)
    lines = list(rows.geometry)
    if len(lines) < 2:
        raise plan_io.PlanError("Measuring an alley needs at least two rows.", 2)
    if (not rows.id.is_unique or any(not isinstance(s, str) or not s.strip() for s in rows.id)
            or not all(map(common.simple_open_line, lines))):
        raise plan_io.PlanError("Rows need distinct ids and simple open lines.", 1)

    def location(i, point):
        station = lines[i].project(point)
        return dict(id=rows.id.iloc[i], row_no=int(rows.row_no.iloc[i]), at_m=station,
                    end=min(station, lines[i].length - station) <= EPS_M)

    def describe(distance, i, j):
        link = shapely.shortest_line(lines[i], lines[j])
        return dict(a=location(i, shapely.get_point(link, 0)), b=location(j, shapely.get_point(link, 1)),
                    distance_m=distance, free_m=max(0., distance - 2 * setback),
                    missing_m=max(0., required - distance))

    tree = shapely.STRtree(lines)
    best = (lines[0].distance(lines[1]), 0, 1)
    short = []
    for i, line in enumerate(lines):
        # A pair outside both radii cannot fail the test or improve the minimum.
        for j in tree.query(line, predicate="dwithin", distance=max(required, best[0])):
            if i < j:
                pair = (line.distance(lines[j]), i, int(j))
                best = min(best, pair)
                if pair[0] < required - EPS_M:
                    short.append(pair)
    return dict(width_m=width, setback_m=setback, required_m=required, rows=len(lines),
                closest=describe(*best), shortfalls=[describe(*p) for p in sorted(short)])


def main(argv=None):
    ap = plan_io.parser("Check the width left between protected rows in a finished plan.")
    ap.add_argument("--width", type=float, required=True, metavar="M", help="clear width needed in metres")
    ap.add_argument("--setback", type=float, required=True, metavar="M",
                    help="metres to keep clear of each row centre, on each side")
    a = ap.parse_args(argv)
    try:
        plan = plan_io.load(a.folder, a.plan, a.draft)
        cfg = {"project": {"crs": plan.crs}}
        common.check_project_crs(cfg)
        if error := common.crs_error(cfg, plan.rows.crs, "rows"):
            raise plan_io.PlanError(error, 1)
        report = measure(plan.rows, a.width, a.setback)
        ripping = plan.use == "subsoiling"
        report.update(plan=plan.id, drawing=plan.fingerprint, draft=plan.draft,
                      use=plan.use, line_kind="ripping_lines" if ripping else "tree_rows")
        name = f"{plan.name}-alley-width.json"
        out = plan.out_folder(a.out)
        plan_io.write_files(out, {name: json.dumps(report, indent=2, allow_nan=False) + "\n"})
    except plan_io.PlanError as error:
        return plan_io.fail(error)
    except (ValueError, shapely.errors.GEOSException) as error:
        return plan_io.fail(plan_io.PlanError(str(error), 1))
    pair = report["closest"]
    kind, kinds = ("ripping line", "ripping lines") if ripping else ("row", "rows")
    print(f"{plan.label} ({plan.fingerprint}): {len(report['shortfalls'])} {kind} pairs below the requested width.")
    # Do not round a submillimetre shortfall up to the requested width.
    places = 6 if EPS_M < pair["missing_m"] < .001 else 3
    print(f"Closest pair: {kinds} {pair['a']['row_no']} and {pair['b']['row_no']}, "
          f"{pair['free_m']:.{places}f} m left after setbacks.")
    print(f"Check the route, ends, obstacles and turns separately. See {out / name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
