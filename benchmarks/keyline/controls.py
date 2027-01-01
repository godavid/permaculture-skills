"""Measure three simple row patterns on the same three synthetic squares as the planner."""
from itertools import combinations
import math
from pathlib import Path
import re
import sys
import tomllib

import shapely

from reference import BREAKS, E0, N0, SIDE

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "skills/keyline-design/scripts"))
import common as k
import draw_bundles
from draw_guidelines import line_ident
from draw_passes import tight_curves
import make_plan


def first_keyline(cfg, lines):
    """Follow the planner's first A point, regardless of feature order or line length."""
    points = k.decision(cfg, "keypoints")
    if not isinstance(points, list) or not points or not re.fullmatch(r"V[1-9]\d*-A[1-9]\d*", str(points[0])):
        raise ValueError("Single keyline needs an automatically selected A point.")
    point = points[0]
    base = line_ident("keyline", point)
    variant = k.keyline_variant(cfg, base)
    name = base + ("-C" if variant == "shared" else "")
    directions = k.decision(cfg, "guideline_directions")
    if not variant or not isinstance(directions, dict) or name not in directions:
        raise ValueError(f"No selected keyline variant for {point}.")
    errors = k.guideline_directions_errors(cfg, {r.id: (r.type_name, r.variant) for r in lines.itertuples()})
    if errors:
        raise ValueError("\n".join(errors))
    matches = lines[(lines.type_name == "keyline") & (lines.source_id == point) & (lines.variant == variant)]
    if len(matches) != 1 or matches.iloc[0].id != name or (lines.id == name).sum() != 1:
        raise ValueError(f"Expected one {variant} keyline {name} for {point}.")
    line = matches.iloc[0].geometry
    if not k.simple_open_line(line):
        raise ValueError(f"Keyline {name} must be a simple open line.")
    return line


def parallel_rows(line, area, p):
    """Offset the original guide on both sides. A gap need not be the last usable offset."""
    if area.is_empty:
        return []
    # A guide may enter the site close to one edge or run through an exclusion.
    x0, y0, x1, y1 = area.bounds
    a, b, c, d = line.bounds
    span = math.hypot(max(x1, c) - min(x0, a), max(y1, d) - min(y0, b))
    limit = math.ceil(span / p.row_spacing)
    rows = []
    for j in range(-limit, limit + 1):
        curve = line if j == 0 else line.offset_curve(j * p.row_spacing, quad_segs=16, join_style="round")
        for piece in k.line_pieces(curve.intersection(area)):
            row, _ = k.trim_row_ends(piece, p.turn_area, p.min_row)
            if row is not None:
                rows.append(row)
    return rows


def patterns(surface, p, keyline):
    """Anchor the first two patterns on the central north-south transect, without a phase search."""
    x, y = E0 + SIDE / 2, N0 + SIDE / 2
    square = shapely.box(E0, N0, E0 + SIDE, N0 + SIDE)
    if not keyline.intersection(square).length:
        raise ValueError("The selected keyline does not cross the benchmark square.")
    area = square.buffer(-p.machine_width / 2)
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
    return {"East-west": straight, "Contours": contours, "Single keyline": parallel_rows(keyline, area, p)}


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
        dem = k.read_raster(project.config, project.folder / "raster/work-dem.tif")
        guides = k.read_layer(project.config, project.folder / "base/guidelines.gpkg", "start_lines")
        for label, lines in patterns(dem, p, first_keyline(project.config, guides)).items():
            print(f"| {name.replace('_', ' ')} | {label} | {measures(project, lines, p.r_machine)} |")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
