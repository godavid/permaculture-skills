"""Writes the tree rows and plough passes of a finished plan as guidance lines for a tractor.

    bash <skill>/scripts/run.sh export_guidance <folder> [--plan <family or id>] [--draft]
        [--out <dir>] [--isoxml-version 4|3] [--cut-rows] [--year Y] [--species <dir>] [--cross-marks M]

It writes into `<out>/<name>-guidance/` (`<out>` is `<folder>/result` unless given):

    rows/TASKDATA/TASKDATA.XML      the tree rows as ISOXML task data (ISO 11783-10)
    passes/TASKDATA/TASKDATA.XML    the plough passes, when the plan has any
    shapefile/rows.* passes.* boundary.* do_not_rip.*    the same lines in WGS84, for office software
    README.txt                      what the files are and how to load them
    guidance.json                   counts, the datum transformation, dropped lines, names

Every drawn line is its own guidance line with its own name: `ROW001` from the row number of
plan_io, `PASS001`… in the natural order of the pass ids. Nothing is left for the display to copy
or to lengthen: ISOXML 4 writes one group with one pattern per line, with "no propagation" and "no
extension". ISOXML 3 (`--isoxml-version 3`) has no such pattern and carries the bare lines.

Safety. A plan that failed its checks is refused unless `--draft`; then every name starts with
DRAFT. A plough pass never runs through a do-not-rip stretch: everything within 0.5 m of one is cut
out and each remaining piece is its own line (`PASS012A`, `PASS012B`). Rows are planting lines and
stay whole, but the length of each row in a stretch or within 0.55 m of one is printed and recorded;
`--cut-rows` cuts the rows like the passes. In a subsoiling plan the rows themselves are ripped: they
are always cut. A piece of a cut line shorter than 1 m is left out, printed and recorded (`short_pieces`).

One planting year. `--year Y` writes into `<out>/<name>-guidance-<Y>/` and exports only the rows that
the species file gives to the year Y: `<species dir>/<name>-species.csv` with its column `year` (see
cross_marks; `--species`, default `<folder>/result`). The rows keep the numbers and the `ROW` names of
the whole plan; the plough passes all stay. Species of another drawing of the plan are refused, and a
file without the column or without a row of that year is an error that names the years that exist.

Cross marks. `--cross-marks M` adds `shapefile/marks.*` (`Name`, `row_no`, `tree`): at every tree place
of the exported rows a line of M metres at right angles to the row, centred on the tree place. A
position that the species file leaves empty gets no mark; without a species file every place gets one
(`ROW003T012` is tree 12 of row 3). The marks are left out of ISOXML and of the row files, and they are
not tried on a real display. A mark that touches another row or leaves the land is written like the
others, printed, and listed in `guidance.json` (`marks.flagged`) and in `README.txt`.

Not tested on a real display. The files follow the published ISOXML schema and open-source
readers; `references/guidance-export.md` says what is sourced and what is our choice.

Exit codes: 0 written; 1 the input cannot be read (also: no species file or no row for `--year`, a wrong
`--cross-marks`) or the output cannot be written (an earlier export stays as it was); 2 refused (no usable plan, a failed plan
without `--draft`, or no row left to export).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
import sys
import warnings
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
import pyogrio
from pyproj.aoi import AreaOfInterest
from pyproj.transformer import Transformer, TransformerGroup
import shapely

import common
import cross_marks
import plan_io

SOFTWARE, SOFTWARE_VERSION = "keyline-design", "1.0.0"
CLEARANCE_M = 0.5      # no ripped line comes this near to a do-not-rip stretch
CUT_MARGIN_M = 0.05    # cut this much wider: more than SIMPLIFY_M, which can move a piece towards the stretch
NEAR = f"in a do-not-rip stretch or within {CLEARANCE_M + CUT_MARGIN_M:g} m of one"    # what `flagged_m` measures
SIMPLIFY_M = 0.02      # vertices that move the line less than this are left out
MIN_PIECE_M = 1.0      # a shorter piece of a cut line is left out and reported
MAX_GAP_M = 3.0        # largest distance between two vertices of a curve
NOT_TESTED = ("Not tested on a real display: these files follow the published ISOXML schema and open-source "
              "readers, but no tractor display or farm office software has loaded them.")
MARKS_NOTE = ("The cross marks are in shapefile/marks.* only: they are left out of ISOXML and of the row files, "
              "and they are not tried on a real display.")


def letters(i):
    """0 → A, 25 → Z, 26 → AA: the mark of the pieces of a cut line."""
    text, i = "", i + 1
    while i:
        i, r = divmod(i - 1, 26)
        text = chr(65 + r) + text
    return text


def parts_outside(geometry, zone):
    """The pieces of a line outside `zone` (None: the whole line), in the order and the direction
    in which the line was drawn. Output: list of LineString."""
    pieces = []
    for part in shapely.get_parts(geometry):
        if zone is None or not part.intersects(zone):
            pieces.append(part)
            continue
        found = []
        for piece in shapely.get_parts(shapely.difference(part, zone)):
            if piece.geom_type != "LineString" or piece.length == 0:
                continue
            a, b = shapely.line_locate_point(part, shapely.points([piece.coords[0], piece.coords[-1]]))
            found.append((min(a, b), piece if a <= b else piece.reverse()))
        pieces += [piece for _, piece in sorted(found, key=lambda t: t[0])]
    return pieces


def prepare(line):
    """The vertices of one guidance line, in the plan's projection: (n, 2) array.

    Vertices that move the line less than SIMPLIFY_M are left out. A line of two vertices stays a
    straight A-B line. On a curve no two vertices are further apart than MAX_GAP_M: the added ones
    lie on the drawn line, so every vertex of the output is a point of the drawn line."""
    kept = shapely.get_coordinates(shapely.simplify(line, SIMPLIFY_M))
    kept = kept[np.r_[True, np.any(np.diff(kept, axis=0) != 0, axis=1)]]
    if len(kept) <= 2:
        return kept
    at = np.maximum.accumulate(shapely.line_locate_point(line, shapely.points(kept)))
    at[0], at[-1] = 0.0, line.length
    out = [kept[:1]]
    for i in range(1, len(kept)):
        n = math.ceil((at[i] - at[i - 1]) / MAX_GAP_M)
        if n > 1:
            between = np.linspace(at[i - 1], at[i], n + 1)[1:-1]
            out.append(shapely.get_coordinates(shapely.line_interpolate_point(line, between)))
        out.append(kept[i:i + 1])
    return np.vstack(out)


def guidance_lines(sources, zone, dropped, short):
    """The named lines of one set.

    Input: sources (list of (name, record, geometry); record holds `source` and other facts of the
    drawn line), zone (the ground to cut out, or None), dropped (list; a line of which nothing is
    left is added to it), short (list; gets the pieces of a cut line that are left out because they are
    shorter than MIN_PIECE_M). Output: list of {name, **record, xy}; pieces of a cut line get a letter."""
    lines = []
    for name, record, geometry in sources:
        parts = parts_outside(geometry, zone)
        if zone is not None and geometry.intersects(zone):
            lengths = [part.length for part in parts if part.length < MIN_PIECE_M]
            if lengths and len(lengths) < len(parts):
                short.append({"name": name, "source": record["source"], "pieces": len(lengths),
                              "length_m": round(sum(lengths), 2)})
            parts = [part for part in parts if part.length >= MIN_PIECE_M]
        pieces = [xy for xy in map(prepare, parts) if len(xy) >= 2]
        if not pieces:
            dropped.append({"name": name, "source": record["source"],
                            "reason": "no line of two distinct points is left" if zone is None else
                                      f"no piece of at least {MIN_PIECE_M:g} m is left outside the do-not-rip "
                                      "stretches"})
        for i, xy in enumerate(pieces):
            lines.append({"name": name + (letters(i) if len(pieces) > 1 else ""), **record, "xy": xy})
    return lines


def add_points(parent, lon_lat, kinds):
    for (lon, lat), kind in zip(lon_lat, kinds):
        # C is PointNorth (latitude), D is PointEast (longitude); the schema allows 9 decimals.
        ET.SubElement(parent, "PNT", A=kind, C=f"{lat:.9f}", D=f"{lon:.9f}")


def taskdata(version, site, polygons, lines, srid):
    """The text of one TASKDATA.XML.

    Input: version (4 or 3), site (name of the field), polygons (list of (area m², WGS84 Polygon):
    the boundary), lines (list of {name, lon_lat}), srid (`EPSG:<code>` of the plan, or None)."""
    site = site[:32]
    root = ET.Element("ISO11783_TaskData", VersionMajor=str(version), VersionMinor="3",
                      ManagementSoftwareManufacturer=SOFTWARE, ManagementSoftwareVersion=SOFTWARE_VERSION,
                      DataTransferOrigin="1")
    ET.SubElement(root, "CTR", A="CTR1", B=site)
    ET.SubElement(root, "FRM", A="FRM1", B=site, I="CTR1")
    field = ET.SubElement(root, "PFD", A="PFD1", C=site, D=str(round(sum(area for area, _ in polygons))),
                          E="CTR1", F="FRM1")
    for i, (area, polygon) in enumerate(polygons, 1):
        outline = ET.SubElement(field, "PLN", A="1", B=site, C=str(round(area)))
        if version == 4:
            outline.set("E", f"PLN{i}")
        for kind, ring in [("1", polygon.exterior)] + [("2", hole) for hole in polygon.interiors]:
            xy = shapely.get_coordinates(ring)
            add_points(ET.SubElement(outline, "LSG", A=kind), xy, ["2"] * len(xy))
    for i, line in enumerate(lines, 1):
        count = len(line["lon_lat"])
        if version == 4:
            group = ET.SubElement(field, "GGP", A=f"GGP{i}", B=line["name"])
            pattern = ET.SubElement(group, "GPN", A=f"GPN{i}", B=line["name"], C="1" if count == 2 else "3",
                                    E="4", F="4", I="16")
            if srid:
                pattern.set("M", srid)
            add_points(ET.SubElement(pattern, "LSG", A="5"), line["lon_lat"], ["6"] + ["9"] * (count - 2) + ["7"])
        else:
            add_points(ET.SubElement(field, "LSG", A="5", B=line["name"]), line["lon_lat"], ["2"] * count)
    ET.indent(root)
    return '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(root, encoding="unicode") + "\n"


def write_shapefile(path, names, geometries, **columns):
    frame = gpd.GeoDataFrame({"Name": names, **columns}, geometry=geometries, crs="EPSG:4326")
    pyogrio.write_dataframe(frame, path, driver="ESRI Shapefile", encoding="UTF-8")


def write_lines(path, lines):
    """One Shapefile of single 2D lines: Name, id (0 straight, 1 curve), source (id in the plan)."""
    write_shapefile(path, [x["name"] for x in lines], [shapely.LineString(x["lon_lat"]) for x in lines],
                    id=np.array([0 if len(x["lon_lat"]) == 2 else 1 for x in lines], dtype=np.int32),
                    source=[x["source"] for x in lines])


def clear(folder):
    """Remove a working folder of the export. A link in its place is removed itself, never followed."""
    if folder.is_symlink():
        folder.unlink()
    else:
        shutil.rmtree(folder, ignore_errors=True)


def take_place(new, target):
    """Put the folder `new` in the place of `target`: no line of an earlier drawing stays there, and
    when it cannot be done, the earlier folder stays whole."""
    old = target.with_name(f".{target.name}.old")
    # A run that was stopped between the two renames left the only whole export in `old`: it is
    # removed only when something newer stands in `target`.
    if target.exists():
        clear(old)
        target.rename(old)
    try:
        new.rename(target)
    except BaseException:
        if old.exists():
            old.rename(target)
        raise
    clear(old)


def transformation(transformer, crs, boundary):
    """The datum transformation(s) that `transformer` uses on this land, and whether a better one is
    not installed.

    Where several exist, PROJ picks one for each position by the area it is made for; the positions
    asked here are a point of the land and the corners of the box around it."""
    x0, y0, x1, y1 = boundary.bounds
    inner = boundary.representative_point()
    used = {}
    for x, y in ((inner.x, inner.y), (x0, y0), (x0, y1), (x1, y0), (x1, y1)):
        transformer.transform(x, y)
        operation = transformer.get_last_used_operation()
        used.setdefault(operation.definition, operation)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")    # a missing grid file is reported in our own words
        area = AreaOfInterest(*transformer.transform_bounds(x0, y0, x1, y1))
        group = TransformerGroup(crs, "EPSG:4326", always_xy=True, area_of_interest=area)
    accuracy = [x.accuracy for x in used.values()]
    return {"from": crs.to_string(), "to": "EPSG:4326",
            "description": "; ".join(x.description for x in used.values()),
            "definition": "; ".join(used),
            "accuracy_m": max(accuracy) if min(accuracy) >= 0 else None,
            "best_available": bool(group.best_available),
            "not_installed": [operation.name for operation in group.unavailable_operations]}


def positions(move):
    """The datum transformation in words: one or two sentences, for the README and for the screen."""
    text = [f"WGS84, from {move['from']} with: {move['description']}"
            + (f" (stated accuracy {move['accuracy_m']} m)." if move["accuracy_m"] is not None else ".")]
    if not move["best_available"]:
        text.append("A more accurate transformation exists, but its grid file is not installed: "
                    + "; ".join(move["not_installed"]) + ".")
    return text


def short_text(x):
    return (f"{x['name']} ({x['source']}): {x['pieces']} piece{'' if x['pieces'] == 1 else 's'} between or beside "
            f"do-not-rip stretches, {x['length_m']:.2f} m in all.")


def readme(plan, version, sets, flagged, dropped, short, cut_rows, move, year=None, marks=None):
    """The text of README.txt. year (four digits) and marks ({length_m, count, flagged}) are None when
    the export was made without `--year` and without `--cross-marks`."""
    rows, passes, stretches = sets
    ripped_rows = plan.use == "subsoiling"
    text = [
        f"{plan.label}: guidance lines for a tractor (drawing {plan.fingerprint})",
        "",
        NOT_TESTED,
        "Try it with two rows first, and check one line on the ground before you "
        + ("rip." if ripped_rows else "plant or rip."),
        "",
    ]
    if plan.draft:
        text += ["DRAFT: this plan failed its checks. Every line name starts with DRAFT. Do not plant or rip "
                 "by these lines.", ""]
    if year:
        text += [f"Planting year {year}: only the {len({x['row_no'] for x in rows})} rows of this year, of the "
                 f"plan's {len(plan.rows)} rows. They keep the row numbers and the ROW names of the whole plan. The "
                 "plough passes are those of the whole plan.", ""]
    text += [
        "Files",
        f"  rows/TASKDATA/TASKDATA.XML      {len(rows)} {'ripped' if ripped_rows else 'tree'} rows, "
        f"ISOXML version {version}",
    ]
    if passes:
        text.append(f"  passes/TASKDATA/TASKDATA.XML    {len(passes)} plough passes, ISOXML version {version}")
    text += [
        "  shapefile/                      " + ", ".join(
            name for name, lines in (("rows", rows), ("passes", passes), ("boundary", True), ("do_not_rip", stretches))
            if lines) + ": the same lines in WGS84 (EPSG:4326), for office software",
        *([f"  shapefile/marks.*               {marks['count']} cross marks of {marks['length_m']:g} m at the tree "
           "places, with Name, row_no and tree"] if marks else []),
        "  guidance.json                   the counts, the datum transformation and the row behind each line name",
        "",
        "Loading",
        "  1. Copy the TASKDATA folder of ONE set (rows or passes) to the top level of a USB stick, unzipped, and",
        "     import it on the display. Rows and passes are separate sets"
        + ("." if ripped_rows else " so that nobody rips along a planting line."),
        "  2. Select every line by its name and drive on the line itself (track 0). The file asks the display not",
        "     to make parallel copies and not to lengthen the lines. A display may ignore that: never follow a copy.",
        f"  3. Before {'ripping' if ripped_rows else 'planting'}, drive to one surveyed point of the boundary and "
        "compare.",
        "     A datum offset moves all lines together by the same amount.",
        "  If the display does not read ISOXML 4, run the export again with --isoxml-version 3. Version 3 carries",
        "  the bare lines only: the display alone decides whether it copies or lengthens them.",
        "  The Shapefile set is an exchange file for office software, not a file for the display. Zip the files of",
        "  one set together when the software asks for a zip.",
        "",
        "Names",
        "  ROW<number> is the row number of the plan (see guidance.json for the row id). PASS<number> counts the",
        "  plough passes. A letter at the end (PASS012A, PASS012B) marks the pieces of a line that was cut.",
        "  The numbers belong to this drawing of this plan.",
        "",
        "Do-not-rip stretches",
    ]
    if not stretches:
        text.append("  The plan has none.")
    else:
        text += [f"  Plough passes are cut {CLEARANCE_M} m before every do-not-rip stretch. The stretches are in "
                 "shapefile/do_not_rip.*."]
        if ripped_rows:
            text.append("  This is a subsoiling plan: its rows are ripped lines, and they are cut in the same way.")
        elif cut_rows:
            text.append("  The rows are cut in the same way (--cut-rows).")
        else:
            text.append("  Rows are planting lines and are exported whole. Do not rip along a row inside a stretch.")
        text += [f"  {x['name']} (row {x['source']}): {x['flagged_m']:.1f} m lies {NEAR}."
                 for x in flagged] or [f"  No row{' of this year' if year else ''} touches a stretch."]
    if dropped:
        text += ["", "Lines that were not exported"]
        text += [f"  {x['name']} ({x['source']}): {x['reason']}." for x in dropped]
    if short:
        text += ["", f"Pieces shorter than {MIN_PIECE_M:g} m that were left out"]
        text += [f"  {short_text(x)}" for x in short]
    if marks:
        text += ["", "Cross marks",
                 f"  Every mark is a line of {marks['length_m']:g} m at right angles to its row, centred on the tree "
                 "place.",
                 "  ROW003T012 is tree 12 of row 3, counted from the start of the row.",
                 f"  {marks['places']}",
                 f"  {MARKS_NOTE}"]
        if marks["flagged"]:
            text.append("  These marks touch another row or leave the land. They are written like the others:")
            text += [f"  {x['name']}: {', '.join(x['flags'])}" for x in marks["flagged"]]
        else:
            text.append("  No mark touches another row or leaves the land.")
    where, *better = positions(move)
    text += [
        "",
        "Positions",
        f"  Latitude and longitude in {where}",
        *(f"  {x}" for x in better),
        "",
        "Before you buy or rent a display, ask the dealer: does it import ISOXML 4 guidance curves from USB, and",
        "can it follow one imported curve without creating parallel tracks?",
        "",
    ]
    return "\n".join(text)


def main(argv=None):
    ap = plan_io.parser("Write the rows and plough passes of a finished plan as tractor guidance lines "
                        "(ISOXML and WGS84 Shapefile). Not tested on a real display.")
    ap.add_argument("--isoxml-version", type=int, choices=(4, 3), default=4,
                    help="4 (default): one guidance pattern per line; 3: bare lines, for older displays")
    ap.add_argument("--cut-rows", action="store_true",
                    help="cut the rows at the do-not-rip stretches too (default: only the plough passes; "
                         "the rows of a subsoiling plan are ripped lines and are always cut)")
    ap.add_argument("--year", metavar="Y", help="export only the rows that the species file gives to this planting "
                                                "year, with the row numbers and ROW names of the whole plan")
    ap.add_argument("--species", metavar="DIR", help="folder of <name>-species.csv, read for --year and --cross-marks "
                                                     "(default: <folder>/result)")
    ap.add_argument("--cross-marks", metavar="M", help="also write shapefile/marks.*: a line of M metres across the "
                                                       "row at every tree place (left out of ISOXML)")
    a = ap.parse_args(argv)
    try:
        year = None if a.year is None else cross_marks.year_of(a.year)
        mark_m = None if a.cross_marks is None else cross_marks.length_of(a.cross_marks)
        if a.species and not (year or mark_m):
            raise plan_io.PlanError("--species is read only for --year and --cross-marks: give one of them, or "
                                    "leave --species out.")
        plan = plan_io.load(a.folder, a.plan, a.draft)
        boundary, passes, stretches = plan.boundary, plan.passes, plan.do_not_rip
        numbers, crosses = None, []      # the row numbers of --year, the marks of --cross-marks
        places = ""                      # which tree places have a mark
        if year or mark_m:
            trees = plan.trees()
            if not len(trees):
                raise plan_io.PlanError("This plan has no trees, so it has no tree places for --cross-marks and no "
                                        "planting years for --year.")
            file = (Path(a.species) if a.species else plan.folder / "result") / f"{plan.name}-species.csv"
            species = cross_marks.read_species(file.parent, plan.name, trees)
            if species is None and year:
                raise plan_io.PlanError(f"--year needs {file}, the species file of this plan with its column "
                                        "year. Assign the species with years first, or give its folder with "
                                        "--species.")
            if species is None and a.species:
                raise plan_io.PlanError(f"--species {a.species} is no folder with {file.name}, the species file of "
                                        "this plan. Give the folder that assign_species wrote, or leave --species out.")
            codes = np.array(species[0] if species else ["?"] * len(trees), dtype=object)
            if year:
                numbers = cross_marks.rows_of_year(species[2], trees, year, file)
                kept = trees.row_no.isin(sorted(numbers)).to_numpy()
                trees, codes = trees[kept], codes[kept]
            if mark_m:
                planted = codes != ""      # a position that the species file leaves empty gets no mark
                if not planted.any():
                    raise plan_io.PlanError(f"The species file {file} leaves every position of these rows empty, so "
                                            "there is no tree place for --cross-marks. Leave --cross-marks out.")
                crosses = cross_marks.marks(plan, mark_m, trees[planted])
                left_empty = int((~planted).sum())
                places = (f"{left_empty} position{'' if left_empty == 1 else 's'} that the species file leaves empty: "
                          "no mark there." if species else
                          "No species file was read: every tree place of the plan has a mark, also one that is to stay "
                          "empty.")
    except plan_io.PlanError as error:
        return plan_io.fail(error)
    crs = plan.rows.crs
    # One point gets the same longitude and latitude in every output of the skill: the planner's tree
    # table, KML and GPX go through geopandas `to_crs(4326)`, which is this transformer.
    transformer = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    move = transformation(transformer, crs, boundary)

    def wgs84(xy):
        # 9 decimals of a degree (0.1 mm) is what the schema allows; the Shapefile gets the same numbers.
        return np.round(np.column_stack(transformer.transform(xy[:, 0], xy[:, 1])), 9)

    mark = "DRAFT" if plan.draft else ""
    zone = (shapely.buffer(shapely.union_all(stretches.geometry.values), CLEARANCE_M + CUT_MARGIN_M, quad_segs=16)
            if len(stretches) else None)
    cut_rows = a.cut_rows or plan.use == "subsoiling"    # the rows of a subsoiling plan are ripped lines
    flagged, dropped, short = [], [], []
    row_sources = []
    for r in plan.rows.itertuples():
        if numbers is not None and r.row_no not in numbers:
            continue
        name = f"{mark}ROW{r.row_no:03d}"
        row_sources.append((name, {"source": r.id, "row_no": int(r.row_no)}, r.geometry))
        inside = r.geometry.intersection(zone).length if zone is not None else 0.0
        if inside > 0:
            flagged.append({"name": name, "source": r.id, "row_no": int(r.row_no), "flagged_m": round(inside, 2)})

    def in_id_order(frame, kind):
        order = sorted(range(len(frame)), key=lambda i: common.natural_key(frame.id.iloc[i]))
        return [(f"{mark}{kind}{i:03d}", {"source": str(frame.id.iloc[j])}, frame.geometry.iloc[j])
                for i, j in enumerate(order, 1)]

    rows = guidance_lines(row_sources, zone if cut_rows else None, dropped, short)
    ripped = guidance_lines(in_id_order(passes, "PASS"), zone, dropped, short)
    kept_clear = guidance_lines(in_id_order(stretches, "NORIP"), None, [], [])
    if not rows:
        print("Error: the plan has no row to export.", file=sys.stderr)
        return common.CODE_CONDITION_FAILED
    sets = (rows, ripped, kept_clear)
    for lines in sets:
        for x in lines:
            x["lon_lat"] = wgs84(x.pop("xy"))
    polygons = [(polygon.area, shapely.transform(polygon, wgs84)) for polygon in shapely.get_parts(boundary)]
    for m in crosses:
        m["name"] = f"{mark}ROW{m['row_no']:03d}T{m['tree']:03d}"
        m["lon_lat"] = wgs84(m.pop("xy"))
    marks = {"length_m": mark_m, "count": len(crosses), "files": "shapefile/marks.*", "note": MARKS_NOTE, "places": places,
             "flagged": [{key: m[key] for key in ("name", "row_no", "tree", "flags")} for m in crosses if m["flags"]]
             } if mark_m else None
    site = f"{mark} {plan.site}".strip()
    srid = f"EPSG:{crs.to_epsg()}" if crs.to_epsg() else None

    ending = f"-guidance-{year}" if year else "-guidance"      # a year never takes the place of the whole export
    target = plan.out_folder(a.out) / f"{plan.name}{ending}"
    left = [f for f in (target.with_name(f"{plan.family}{e}") for e in dict.fromkeys((ending, "-guidance")))
            if plan.draft and f.is_dir()]
    new = target.with_name(f".{target.name}.part")    # complete first, then it takes the place of the old folder
    try:
        clear(new)
        (new / "shapefile").mkdir(parents=True)
        info = {"tested_on_display": False, "note": NOT_TESTED, "plan": plan.id, "label": plan.label,
                "drawing": plan.fingerprint, "draft": plan.draft, "isoxml_version": a.isoxml_version,
                "transformation": move}
        for kind, lines in (("rows", rows), ("passes", ripped)):
            size = None
            if lines:
                file = new / kind / "TASKDATA" / "TASKDATA.XML"
                file.parent.mkdir(parents=True)
                file.write_text(taskdata(a.isoxml_version, site, polygons, lines, srid), encoding="utf-8")
                write_lines(new / "shapefile" / f"{kind}.shp", lines)
                size = file.stat().st_size
            info[kind] = {"lines": len(lines), "largest_point_count": max((len(x["lon_lat"]) for x in lines), default=0),
                          "taskdata_bytes": size,
                          "names": [{key: value for key, value in x.items() if key != "lon_lat"} for x in lines]}
        if kept_clear:
            write_lines(new / "shapefile" / "do_not_rip.shp", kept_clear)
        write_shapefile(new / "shapefile" / "boundary.shp", [f"{mark}BOUNDARY"],
                        [shapely.transform(boundary, wgs84)])
        if crosses:
            write_shapefile(new / "shapefile" / "marks.shp", [m["name"] for m in crosses],
                            [shapely.LineString(m["lon_lat"]) for m in crosses],
                            row_no=np.array([m["row_no"] for m in crosses], dtype=np.int32),
                            tree=np.array([m["tree"] for m in crosses], dtype=np.int32))
        info.update({"do_not_rip": {"lines": len(kept_clear), "clearance_m": CLEARANCE_M}, "rows_cut": cut_rows,
                     "flagged_rows": flagged, "dropped": dropped})
        if short:
            info["short_pieces"] = short
        if year:
            info["year"] = year
        if marks:
            info["marks"] = marks
        (new / "guidance.json").write_text(json.dumps(info, indent=1) + "\n", encoding="utf-8")
        (new / "README.txt").write_text(readme(plan, a.isoxml_version, sets, flagged, dropped, short, cut_rows, move,
                                               year, marks), encoding="utf-8")
        take_place(new, target)
    except (OSError, ValueError, RuntimeError) as error:    # pyogrio raises RuntimeError subclasses
        clear(new)
        print(f"Error: the export cannot be written to {target}: {error}", file=sys.stderr)
        return common.CODE_BAD_INPUT

    print(f"{plan.label} (drawing {plan.fingerprint})")
    print(NOT_TESTED)
    if plan.draft:
        print("DRAFT: the plan failed its checks. Do not plant or rip by these lines.")
    for old in left:
        print(f"Warning: {old} holds the export of an earlier drawing that passed its checks. It is not "
              "this drawing: delete it, or do not load it by mistake.")
    if year:
        print(f"Planting year {year}: only rows {', '.join(map(str, sorted(numbers)))} of the plan's "
              f"{len(plan.rows)} rows, with the row numbers and ROW names of the whole plan.")
    row_kind = "ripped rows" if plan.use == "subsoiling" else "rows"
    for kind, key, lines in ((row_kind, "rows", rows), ("plough passes", "passes", ripped)):
        if lines:
            print(f"{len(lines)} {kind}, ISOXML version {a.isoxml_version}; the longest line has "
                  f"{info[key]['largest_point_count']} points, the file has {info[key]['taskdata_bytes']} bytes.")
    for x in flagged:
        print(f"{x['name']} (row {x['source']}): {x['flagged_m']:.1f} m lies {NEAR}; "
              + ("the row is cut there." if cut_rows else "the row is exported whole, do not rip along it there."))
    for x in dropped:
        print(f"{x['name']} ({x['source']}) is not exported: {x['reason']}.")
    if short:
        print(f"Pieces shorter than {MIN_PIECE_M:g} m are left out:")
    for x in short:
        print(f"  {short_text(x)}")
    if marks:
        print(f"{marks['count']} cross marks of {mark_m:g} m in shapefile/marks.*. {places} {MARKS_NOTE}")
        if marks["flagged"]:
            print(f"{len(marks['flagged'])} cross marks touch another row or leave the land; they are written like "
                  "the others:")
        for x in marks["flagged"]:
            print(f"  {x['name']}: {', '.join(x['flags'])}")
    print("Positions: " + "\n".join(positions(move)))
    print(f"Written: {target} (read README.txt first)")
    return common.CODE_DONE


if __name__ == "__main__":
    sys.exit(main())
