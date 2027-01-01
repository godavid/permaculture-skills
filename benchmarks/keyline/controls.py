"""Measure two simple row patterns on the same three synthetic squares as the planner."""
from itertools import combinations
from pathlib import Path
import sys
import tomllib

import shapely

from reference import BREAKS, E0, N0, SIDE

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "skills/keyline-design/scripts"))
import common as k
import draw_bundles
from draw_passes import tight_curves
import make_plan


def patterns(surface, p):
    """Anchor both patterns on the central north-south transect, with no search for a better shift."""
    x, y = E0 + SIDE / 2, N0 + SIDE / 2
    area = shapely.box(E0, N0, E0 + SIDE, N0 + SIDE).buffer(-p.machine_width / 2)
    grid = k.straight_rows(area, 0, (x, y), p.row_spacing, p.turn_area, p.min_row, phase_count=1)
    straight, contours = [], []
    for j, lines in grid["rows"]:
        straight.extend(lines)
        point = shapely.Point(x, y + j * p.row_spacing)
        contour = k.contour_through_point(surface, point.x, point.y)
        if contour is None:
            continue
        parts = k.line_pieces(contour.intersection(area))
        if parts:
            near = min(parts, key=point.distance)
            if near.distance(point) <= surface.cell:
                row, _ = k.trim_row_ends(near, p.turn_area, p.min_row)
                if row is not None:
                    contours.append(row)
    return {"East-west": straight, "Contours": contours}


def measures(project, lines, radius):
    if not lines:
        return "0 | 0 m | – | – | –"
    pieces = make_plan.measure(project, lines)
    lengths = pieces.geometry.length
    risk = lengths[pieces.risky].sum() / lengths.sum()
    distance = min((a.distance(b) for a, b in combinations(lines, 2)), default=None)
    closest = "–" if distance is None else f"{distance:.2f} m"
    tight = sum(bool(tight_curves(line, radius, continuous=True)) for line in lines)
    return f"{len(lines)} | {lengths.sum():.0f} m | {risk:.1%} | {closest} | {tight}"


def main(root):
    print("\n| Terrain | Reference only | Rows | Row length | Risky | Closest pair | Rows with tight bends |")
    print("|---|---|---:|---:|---:|---:|---:|")
    for name in sorted(BREAKS):
        project = make_plan.Project(root / name / "plan")
        project.config = tomllib.loads((project.folder / "keyline.toml").read_text(encoding="utf-8"))
        p = draw_bundles.parameters(project.config)
        dem = k.Surface.open_raster(project.folder / "raster/work-dem.tif")
        for label, lines in patterns(dem, p).items():
            print(f"| {name.replace('_', ' ')} | {label} | {measures(project, lines, p.r_machine)} |")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
