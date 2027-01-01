"""Writes the tree rows and plough passes of a finished plan as guidance lines for a tractor.

    bash <skill>/scripts/run.sh export_guidance <folder> [--plan <family or id>] [--draft]
        [--out <dir>] [--isoxml-version 4|3] [--cut-rows]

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
stay whole, but the length of each row inside a stretch is printed and recorded; `--cut-rows` cuts
the rows like the passes. In a subsoiling plan the rows themselves are ripped: they are always cut.

Not tested on a real display. The files follow the published ISOXML schema and open-source
readers; `references/guidance-export.md` says what is sourced and what is our choice.

Exit codes: 0 written; 1 the input cannot be read or the output cannot be written (an earlier export
stays as it was); 2 refused (no usable plan, a failed plan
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
import plan_io

SOFTWARE, SOFTWARE_VERSION = "keyline-design", "1.0.0"
CLEARANCE_M = 0.5      # no ripped line comes this near to a do-not-rip stretch
CUT_MARGIN_M = 0.05    # cut this much wider: more than SIMPLIFY_M, which can move a piece towards the stretch
SIMPLIFY_M = 0.02      # vertices that move the line less than this are left out
MAX_GAP_M = 3.0        # largest distance between two vertices of a curve
NOT_TESTED = ("Not tested on a real display: these files follow the published ISOXML schema and open-source "
              "readers, but no tractor display or farm office software has loaded them.")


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


def guidance_lines(sources, zone, dropped):
    """The named lines of one set.

    Input: sources (list of (name, record, geometry); record holds `source` and other facts of the
    drawn line), zone (the ground to cut out, or None), dropped (list; a line of which nothing is
    left is added to it). Output: list of {name, **record, xy}; pieces of a cut line get a letter."""
    lines = []
    for name, record, geometry in sources:
        pieces = [xy for xy in map(prepare, parts_outside(geometry, zone)) if len(xy) >= 2]
        if not pieces:
            dropped.append({"name": name, "source": record["source"],
                            "reason": "no line of two distinct points is left"
                                      + (" outside the do-not-rip stretches" if zone is not None else "")})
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


def readme(plan, version, sets, flagged, dropped, cut_rows, move):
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
        text += [f"  {x['name']} (row {x['source']}): {x['flagged_m']:.1f} m lies in a do-not-rip stretch."
                 for x in flagged] or ["  No row touches a stretch."]
    if dropped:
        text += ["", "Lines that were not exported"]
        text += [f"  {x['name']} ({x['source']}): {x['reason']}." for x in dropped]
    text += [
        "",
        "Positions",
        f"  Latitude and longitude in WGS84, from {move['from']} with: {move['description']}"
        + (f" (stated accuracy {move['accuracy_m']} m)." if move["accuracy_m"] is not None else "."),
    ]
    if not move["best_available"]:
        text.append("  A more accurate transformation exists, but its grid file is not installed: "
                    + "; ".join(move["not_installed"]) + ".")
    text += [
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
    a = ap.parse_args(argv)
    try:
        plan = plan_io.load(a.folder, a.plan, a.draft)
        boundary, passes, stretches = plan.boundary, plan.passes, plan.do_not_rip
    except plan_io.PlanError as error:
        print(f"Error: {error}", file=sys.stderr)
        return error.code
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
    flagged, dropped = [], []
    row_sources = []
    for r in plan.rows.itertuples():
        name = f"{mark}ROW{r.row_no:03d}"
        row_sources.append((name, {"source": r.id, "row_no": int(r.row_no)}, r.geometry))
        inside = r.geometry.intersection(zone).length if zone is not None else 0.0
        if inside > 0:
            flagged.append({"name": name, "source": r.id, "row_no": int(r.row_no), "flagged_m": round(inside, 2)})

    def in_id_order(frame):
        order = sorted(range(len(frame)), key=lambda i: common.natural_key(frame.id.iloc[i]))
        return [(i, str(frame.id.iloc[j]), frame.geometry.iloc[j]) for i, j in enumerate(order, 1)]

    rows = guidance_lines(row_sources, zone if cut_rows else None, dropped)
    ripped = guidance_lines([(f"{mark}PASS{i:03d}", {"source": source}, geometry)
                             for i, source, geometry in in_id_order(passes)], zone, dropped)
    kept_clear = guidance_lines([(f"{mark}NORIP{i:03d}", {"source": source}, geometry)
                                 for i, source, geometry in in_id_order(stretches)], None, [])
    if not rows:
        print("Error: the plan has no row to export.", file=sys.stderr)
        return common.CODE_CONDITION_FAILED
    sets = (rows, ripped, kept_clear)
    for lines in sets:
        for x in lines:
            x["lon_lat"] = wgs84(x.pop("xy"))
    polygons = [(polygon.area, shapely.transform(polygon, wgs84)) for polygon in shapely.get_parts(boundary)]
    site = f"{mark} {plan.site}".strip()
    srid = f"EPSG:{crs.to_epsg()}" if crs.to_epsg() else None

    target = (Path(a.out) if a.out else plan.folder / "result") / f"{plan.name}-guidance"
    left = target.with_name(f"{plan.family}-guidance")
    stale = plan.draft and left.is_dir()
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
        info.update({"do_not_rip": {"lines": len(kept_clear), "clearance_m": CLEARANCE_M}, "rows_cut": cut_rows,
                     "flagged_rows": flagged, "dropped": dropped})
        (new / "guidance.json").write_text(json.dumps(info, indent=1) + "\n", encoding="utf-8")
        (new / "README.txt").write_text(readme(plan, a.isoxml_version, sets, flagged, dropped, cut_rows, move),
                                        encoding="utf-8")
        take_place(new, target)
    except (OSError, ValueError, RuntimeError) as error:    # pyogrio raises RuntimeError subclasses
        clear(new)
        print(f"Error: the export cannot be written to {target}: {error}", file=sys.stderr)
        return common.CODE_BAD_INPUT

    print(f"{plan.label} (drawing {plan.fingerprint})")
    print(NOT_TESTED)
    if plan.draft:
        print("DRAFT: the plan failed its checks. Do not plant or rip by these lines.")
    if stale:
        print(f"Warning: {left} holds the export of an earlier drawing that passed its checks. It is not "
              "this drawing: delete it, or do not load it by mistake.")
    row_kind = "ripped rows" if plan.use == "subsoiling" else "rows"
    for kind, lines in ((row_kind, rows), ("plough passes", ripped)):
        if lines:
            print(f"{len(lines)} {kind}, ISOXML version {a.isoxml_version}; the longest line has "
                  f"{max(len(x['lon_lat']) for x in lines)} points.")
    for x in flagged:
        print(f"{x['name']} (row {x['source']}): {x['flagged_m']:.1f} m lies in a do-not-rip stretch; "
              + ("the row is cut there." if cut_rows else "the row is exported whole, do not rip along it there."))
    for x in dropped:
        print(f"{x['name']} ({x['source']}) is not exported: {x['reason']}.")
    print(f"Positions: WGS84, from {move['from']} with: {move['description']}"
          + (f" (stated accuracy {move['accuracy_m']} m)." if move["accuracy_m"] is not None else "."))
    if not move["best_available"]:
        print("A more accurate transformation exists, but its grid file is not installed: "
              + "; ".join(move["not_installed"]) + ".")
    print(f"Written: {target} (read README.txt first)")
    return common.CODE_DONE


if __name__ == "__main__":
    sys.exit(main())
