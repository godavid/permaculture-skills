"""Writes the result folder of make_plan: one map page and files for GPS, GIS and stake-out."""
from __future__ import annotations

import base64
import csv
from html import escape
import io
import json
import math
import shutil
from xml.sax.saxutils import escape as xml

import geopandas as gpd
import numpy as np
from PIL import Image
import pyogrio
from pyproj import Geod
import rasterio
from rasterio.windows import from_bounds
import shapely

import common as k
import stake_clearance
from row_lows import row_lows
from valley_profiles import profiles

MAX_PIXELS = 1400
COLLECT_GAP_M = 15.0    # a shown collect point keeps this distance from the others and from a main valley line


def hillshade(path, bounds):
    """Shaded relief of the site as a small PNG, with its true extent."""
    with rasterio.open(path) as src:
        window = from_bounds(*bounds, src.transform).round_offsets().round_lengths()
        step = max(1, math.ceil(max(window.width, window.height) / MAX_PIXELS))
        z = src.read(1, window=window, boundless=True, masked=True,
                     out_shape=(math.ceil(window.height / step), math.ceil(window.width / step))).astype(float)
        left, bottom, right, top = src.window_bounds(window)
    cell = (right - left) / z.shape[1]
    empty = np.ma.getmaskarray(z)
    z = z.filled(float(z.mean()) if z.count() else 0.0)
    gy, gx = np.gradient(z, cell)
    # Stretch gentle land, otherwise farm slopes look flat.
    spread = max(float(np.percentile(np.hypot(gx, gy), 90)), 1e-3)
    gx, gy = gx * 0.6 / spread, gy * 0.6 / spread
    light = (1 + 0.7 * gx + 0.7 * gy) / (np.sqrt(1 + gx ** 2 + gy ** 2) * math.sqrt(2))
    grey = np.clip(150 + 105 * light, 0, 255).astype("uint8")
    grey[empty] = 255
    buffer = io.BytesIO()
    Image.fromarray(grey).save(buffer, "PNG", optimize=True)
    return base64.b64encode(buffer.getvalue()).decode(), (left, bottom, right, top)


def path_data(geometries, ox, oy):
    parts = []
    for g in shapely.get_parts(shapely.get_parts(list(geometries))):
        lines = [g.exterior, *g.interiors] if g.geom_type == "Polygon" else [g] if g.geom_type == "LineString" else []
        for line in lines:
            xy = shapely.get_coordinates(line.simplify(0.1))
            parts.append("M" + "L".join(f"{x - ox:.1f} {oy - y:.1f}" for x, y in xy))
    return "".join(parts)


def exports(project, summary, plan, folder, source):
    """KML and GPX in longitude/latitude for phones and GPS, GeoPackage in the site's own projection."""
    rows = project.layer(source / "pattern.gpkg", "rows").sort_values("id")
    draft = "" if plan["ok"] else "DRAFT "
    note = ("Draft. Do not mark out. " if draft else "") + "Check levels on site before ripping, digging or planting."
    name = plan["family"] if plan["ok"] else f"draft-{plan['family']}"
    label = f"{draft}{summary['name']} – {plan['title']}"
    red = project.layer(source / "no-rip.gpkg", "do_not_rip")
    lines = [(title, css, [(f"{x:.7f}", f"{y:.7f}") for x, y in shapely.get_coordinates(r.geometry)])
             for frame, title_of, css in ((rows, "{}Row {}", "row"), (red, "{}DO NOT RIP {}", "red"))
             for r in frame.to_crs(4326).itertuples() for title in [title_of.format(draft, r.id)]]
    marks = "".join(
        f"<Placemark><name>{xml(n)}</name><description>{note}</description><styleUrl>#{css}</styleUrl>"
        "<LineString><tessellate>1</tessellate><coordinates>"
        + " ".join(f"{x},{y}" for x, y in c) + "</coordinates></LineString></Placemark>" for n, css, c in lines)
    (folder / f"{name}-rows.kml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2"><Document>'
        f"<name>{xml(label)}</name>"
        '<Style id="row"><LineStyle><color>ff3f7a1f</color><width>3</width></LineStyle></Style>'
        '<Style id="red"><LineStyle><color>ff1b35d1</color><width>6</width></LineStyle></Style>'
        f"{marks}</Document></kml>\n", encoding="utf-8")
    tracks = "".join(f"<trk><name>{xml(n)}</name><desc>{note}</desc><trkseg>"
                     + "".join(f'<trkpt lat="{y}" lon="{x}"/>' for x, y in c) + "</trkseg></trk>" for n, _, c in lines)
    (folder / f"{name}-rows.gpx").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<gpx version="1.1" creator="keyline-design" '
        f'xmlns="http://www.topografix.com/GPX/1/1">{tracks}</gpx>\n', encoding="utf-8")
    files = [f"{name}-rows.kml", f"{name}-rows.gpx"]
    # The working file's own rip layers follow another rule than do_not_rip; two answers would confuse.
    package = folder / f"{name}-plan.gpkg"
    for layer, geometry in pyogrio.list_layers(source / "pattern.gpkg"):
        if layer in ("rips", "no_rip", "stake_points") or (draft and geometry in ("Point", "MultiPoint")):
            continue
        data = pyogrio.read_dataframe(source / "pattern.gpkg", layer=layer)
        if layer == "rows":
            data = data.drop(columns="rip_length_m", errors="ignore")
        pyogrio.write_dataframe(data, package, layer=layer, driver="GPKG")
    files.append(package.name)
    if (source / "passes.gpkg").exists():
        shutil.copyfile(source / "passes.gpkg", folder / f"{name}-passes.gpkg")
        files.append(f"{name}-passes.gpkg")
    if len(red):
        red.to_file(package, layer="do_not_rip", driver="GPKG")
    if not plan["ok"]:
        return files
    # A failed check may leave both working files behind. Issue only the pair retained at verification.
    checked = getattr(project, "checked_stakes", {}).get(plan["id"])
    if plan.get("stakes_ok") is True and "stakes_error" not in plan and checked is not None:
        table, points = checked
        # on_rip refers to the working rips, not to the final do_not_rip map.
        points.drop(columns="on_rip", errors="ignore").to_file(package, layer="stake_points", driver="GPKG")
        (folder / f"{name}-stakes.csv").write_bytes(table)
        files.append(f"{name}-stakes.csv")
    if summary["answers"]["use"] != "subsoiling":
        table = []
        for r in rows.itertuples():
            at = np.arange(0, r.geometry.length + 1e-9, plan["tree_spacing_m"])
            table.extend((r.id, i, p) for i, p in enumerate(shapely.line_interpolate_point(r.geometry, at), 1))
        world = gpd.GeoSeries([t[2] for t in table], crs=rows.crs).to_crs(4326)
        with open(folder / f"{name}-trees.csv", "w", newline="", encoding="utf-8") as f:
            out = csv.writer(f)
            out.writerow(["row", "tree", "x", "y", "lon", "lat"])
            out.writerows([row, i, f"{p.x:.2f}", f"{p.y:.2f}", f"{q.x:.7f}", f"{q.y:.7f}"]
                          for (row, i, p), q in zip(table, world))
        files.append(f"{name}-trees.csv")
    return files


def nice(length):
    base = 10 ** math.floor(math.log10(length))
    return max(b * base for b in (1, 2, 5) if b * base <= length)


def low_marks(lows, x0, y1, size):
    """Map and text use the same row ids and the same distances measured along each row."""
    marks, items = [], []
    for pt in lows.itertuples():
        name = escape(str(pt.row_id))
        x, y = pt.geometry.x - x0, y1 - pt.geometry.y
        marks.append(f'<circle class="low" cx="{x:.2f}" cy="{y:.2f}" r="{size:.2f}">'
                     f'<title>{name} · {pt.chainage_m:.1f} m along row</title></circle>')
        items.append(f"<tr><th scope='row'>{name}</th><td>{pt.chainage_m:.1f}</td>"
                     f"<td>{pt.left_rise_m:.3f}</td><td>{pt.right_rise_m:.3f}</td></tr>")
    if not items:
        return "", ""
    return "".join(marks), (
        f'<details class="low-list"><summary>{len(items)} local low point{"s" if len(items) != 1 else ""} to check</summary>'
        '<div class="scroll"><table><thead><tr><th scope="col">Row</th><th scope="col">From start (m)</th>'
        '<th scope="col">Rise towards start (m)</th><th scope="col">Rise towards end (m)</th>'
        '</tr></thead><tbody>' + "".join(items) + '</tbody></table></div></details>')


def thin_collect_points(points, valleys):
    """The collect points of one plan that the map shows.

    Step 07 (`common.row_metrics`) marks a collect point where the height of a row, measured over full
    windows of `metrics.window_m`, stops falling and starts rising along the row by more than
    `metrics.deadband_percent`: halfway between the two window centres. A long row can carry many of them.
    The rule: first leave out every point within COLLECT_GAP_M of a main valley line, where water gathers
    anyway. Then go through the rest by row (natural order of `row_id`) and by distance along the row
    (`s_m`), and keep a point only when no point kept before lies within COLLECT_GAP_M.
    """
    if not len(points):
        return points
    if len(valleys):
        points = points[shapely.distance(points.geometry.values, valleys.geometry.union_all()) > COLLECT_GAP_M]
    order = sorted(range(len(points)), key=lambda i: (k.natural_key(points.row_id.iloc[i]), points.s_m.iloc[i]))
    # A point within COLLECT_GAP_M lies in the same square of that size or in one of the eight around it.
    shapes = points.geometry.values
    squares = np.floor(shapely.get_coordinates(shapes) / COLLECT_GAP_M).astype(int).tolist()
    kept, in_square = [], {}
    for i in order:
        x, y = squares[i]
        near = [j for dx in (-1, 0, 1) for dy in (-1, 0, 1) for j in in_square.get((x + dx, y + dy), ())]
        if all(shapes[i].distance(shapes[j]) > COLLECT_GAP_M for j in near):
            kept.append(i)
            in_square.setdefault((x, y), []).append(i)
    return points.iloc[kept]


def collect_marks(points, x0, y1, size):
    """Filled dots, apart from the purple rings of the row low points, which are another measure."""
    return "".join(
        f'<circle class="collect" cx="{pt.geometry.x - x0:.2f}" cy="{y1 - pt.geometry.y:.2f}" r="{size:.2f}">'
        f'<title>Water may slow and gather here · {escape(str(pt.row_id))} · {pt.s_m:.1f} m along row</title></circle>'
        for pt in points.itertuples())


def across_wind(rows, wind_from):
    """Share of mapped row length within 30 degrees of perpendicular to the wind."""
    lines = rows.geometry.explode(index_parts=False)
    xy, part = shapely.get_coordinates(lines, return_index=True)
    lengths = np.linalg.norm(np.diff(xy, axis=0), axis=1)
    # Clipping can leave vertices a floating-point step apart that coincide on WGS84.
    keep = (part[1:] == part[:-1]) & (lengths > 1e-9)
    if not keep.any():
        return None
    coords = shapely.get_coordinates(lines.to_crs(4326))
    a, b, distance = Geod(ellps="WGS84").inv(*coords[:-1][keep].T, *coords[1:][keep].T,
                                            return_back_azimuth=False)
    if not (np.isfinite(distance) & (distance > 0)).all():
        return None
    # Both azimuths point forwards. Their mean is an axis modulo 180, even across north.
    angle = np.abs(((a + b) / 2 - wind_from) % 180 - 90)
    return float(np.average(angle <= 30 + 1e-8, weights=lengths[keep]))


def write(project, summary, drawings):
    folder = project.folder / "result"
    folder.mkdir()
    land = shapely.union_all(project.layer("data/boundary.gpkg", "boundary").geometry.values)
    span = max(land.bounds[2] - land.bounds[0], land.bounds[3] - land.bounds[1])
    x0, y0, x1, y1 = land.buffer(0.04 * span).bounds
    image, (il, ib, ir, it) = hillshade(project.folder / "data" / "dem.tif", (x0, y0, x1, y1))
    clip = land.buffer(0.02 * span)

    def drawn(css, geometries):
        return f'<path class="{css}" d="{path_data(geometries, x0, y1)}"/>'

    def layer(css, file, name, near=False):
        shapes = project.layer(file, name).geometry.values
        return drawn(css, shapely.intersection(shapes, clip) if near and len(shapes) else shapes)

    svg = [f'<image href="data:image/png;base64,{image}" x="{il - x0:.1f}" y="{y1 - it:.1f}" '
           f'width="{ir - il:.1f}" height="{it - ib:.1f}" preserveAspectRatio="none"/>',
           layer("excluded", "base/landform.gpkg", "excluded_areas"),
           layer("ridge", "base/landform.gpkg", "ridge_lines", near=True),
           layer("valley", "base/landform.gpkg", "valley_main_lines", near=True)]
    valleys = project.layer("base/landform.gpkg", "valley_main_lines")
    surface, lists = None, {}
    for p in summary["plans"]:
        source = drawings / p["id"]
        flags = project.layer(f"{source}/no-rip.gpkg", "do_not_rip").geometry.values
        p["files"] = exports(project, summary, p, folder, source)
        # A plan without the layer, or from an older run without the file, shows no collect points.
        collect = project.layer(f"{source}/metrics.gpkg", "collect_points")
        known = {"row_id", "s_m"} <= set(collect.columns)
        collect = thin_collect_points(collect, valleys) if known else collect.iloc[:0]
        p["collect_points"] = len(collect)
        marks = ""
        if p["ok"]:
            if surface is None:
                surface = k.Surface.open_raster(project.folder / "raster/work-dem.tif")
            package = folder / f"{p['family']}-plan.gpkg"
            rows = project.layer(package, "rows").sort_values("id")
            if summary["answers"].get("wind_from") is not None:
                p["across_wind_share"] = across_wind(rows, summary["answers"]["wind_from"])
            step = max(2., float(k.value(project.config, "metrics.sampling_step_m")))
            lows = row_lows(rows, surface, step_m=step, **summary["low_check"])
            p["low_points"] = len(lows)
            if len(lows):
                lows.to_file(package, layer="row_lows", driver="GPKG")
                marks, lists[p["id"]] = low_marks(lows, x0, y1, span / 230)
        lines = project.layer(source / "guidelines.gpkg", "start_lines")
        used = project.config["decisions"]["guideline_directions"]["value"]
        svg.append(f'<g class="plan" id="plan-{p["family"]}">'
                   + layer("headland", f"{source}/pattern.gpkg", "headlands")
                   + layer("pass", f"{source}/passes.gpkg", "passes")
                   + layer("row", f"{source}/pattern.gpkg", "rows")
                   + drawn("keyline", lines[lines.id.isin(used)].geometry.values)
                   + collect_marks(collect, x0, y1, span / 260)
                   + marks + drawn("flag", flags) + "</g>")
    svg.append(drawn("boundary", [land]))
    points = project.layer("base/keypoint.gpkg", "keypoint_candidates")
    if len(points):
        chosen = project.config["decisions"].get("keypoints", {}).get("value", [])
        points = points[points.id.isin(chosen)] if not summary["sketch"] else points[
            (points.type_name == "A") & (points.at_mouth == 0) & points.within(clip)]
    width, height = x1 - x0, y1 - y0
    r = max(width, height) / 130
    for q in points.itertuples():
        x, y = q.geometry.x - x0, y1 - q.geometry.y
        side = ("end", -1.6 * r) if x > 0.75 * width else ("start", 1.6 * r)
        svg.append(f'<circle class="key" cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}"/><text text-anchor="{side[0]}" x="{x + side[1]:.1f}" '
                   f'y="{y - r:.1f}" font-size="{2.6 * r:.1f}">{escape(q.id)} · {q.z_m:.1f} m</text>')
    bar = nice(width / 4)
    svg.append(f'<path class="bar" d="M{2 * r:.1f} {height - 2 * r:.1f}h{bar}"/>'
               f'<text x="{2 * r:.1f}" y="{height - 3.5 * r:.1f}" font-size="{2.6 * r:.1f}">{bar:g} m</text>')
    # JSON has no infinity: the radius of straight rows is null.
    plans = [{**p, "min_radius_m": p["min_radius_m"] if math.isfinite(p["min_radius_m"]) else None}
             for p in summary["plans"]]
    (folder / "plan.json").write_text(json.dumps({**summary, "plans": plans}, indent=2, default=float) + "\n",
                                      encoding="utf-8")
    charts = ""
    if not summary["sketch"] and len(points):
        report = project.folder / "base/report/03-keypoints.json"
        valleys = json.loads(report.read_text(encoding="utf-8"))["valleys"]
        charts = profiles(points, project.layer("base/keypoint.gpkg", "valley_profiles"),
                          float(k.value(project.config, "keypoint.profile_step_m")), valleys)
    html = page(summary, "".join(svg), width, height, charts, lists)
    (folder / "map.html").write_text(html, encoding="utf-8")


STYLE = """
:root{color-scheme:light;--ink:#1d2420;--soft:#5b655f;--line:#d9ddd8}
*{box-sizing:border-box}
body{margin:0;font:16px/1.5 system-ui,sans-serif;color:var(--ink);background:#fff}
main{max-width:1080px;margin:0 auto;padding:24px 16px 64px}
h1{font-size:28px;line-height:1.2;margin:0 0 8px}
h2{font-size:19px;margin:36px 0 8px}
.lead{max-width:70ch;margin:0 0 16px}
.meta,.about{color:var(--soft);margin:8px 0;max-width:80ch}
.map{display:block;width:100%;height:auto;max-height:82vh;border:1px solid var(--line)}
.map path,.legend path{fill:none;vector-effect:non-scaling-stroke;stroke-linejoin:round}
.map .excluded{fill:#7774;stroke:#777;stroke-width:1}
.map .headland{fill:#d8b24a66}
.valley{stroke:#1f6fb5;stroke-width:2.5}
.ridge{stroke:#8a5a2b;stroke-width:2;stroke-dasharray:6 4}
.row{stroke:#1f7a3f;stroke-width:2.2}
.pass{stroke:#5b8f6c;stroke-width:1;stroke-dasharray:3 3}
.flag{stroke:#d1351b;stroke-width:4}
.keyline{stroke:#111;stroke-width:2.5;stroke-dasharray:10 4}
.boundary{stroke:#111;stroke-width:2}
.bar{stroke:#111;stroke-width:4}
.key{fill:none;stroke:#111;stroke-width:2;vector-effect:non-scaling-stroke}
.low{fill:none;stroke:#633a92;stroke-width:2.5;vector-effect:non-scaling-stroke}
.hide-lows .low{display:none}
.collect{fill:#f28c00;stroke:#111;stroke-width:1;vector-effect:non-scaling-stroke}
.hide-collect .collect{display:none}
.low-toggle,.collect-toggle{display:inline-flex;align-items:center;gap:6px;cursor:pointer;padding:6px 18px 10px 0}
.low-toggle[hidden],.collect-toggle[hidden]{display:none}
.low-toggle input{width:18px;height:18px;accent-color:#633a92}
.collect-toggle input{width:18px;height:18px;accent-color:#f28c00}
.low-list summary{cursor:pointer;font-weight:600;color:#52327c;padding:8px 0}
.map text{font-weight:600;paint-order:stroke;stroke:#fff;stroke-width:3px;vector-effect:non-scaling-stroke}
.tabs{display:flex;flex-wrap:wrap;gap:8px;border:0;padding:0;margin:0 0 12px}
.tabs label{cursor:pointer;position:relative}
.tabs input{position:absolute;opacity:0}
.tabs span{display:block;padding:9px 14px;border:1px solid var(--line);border-radius:6px}
.tabs input:checked+span{background:var(--ink);color:#fff;border-color:var(--ink)}
.tabs input:focus-visible+span{outline:3px solid #1f6fb5}
.legend{display:flex;flex-wrap:wrap;gap:4px 18px;list-style:none;padding:0;margin:10px 0;font-size:14px}
.legend svg{width:24px;height:8px;margin-right:6px}
.scroll{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
th,td{text-align:left;vertical-align:top;padding:8px 12px 8px 0;border-bottom:1px solid var(--line)}
tbody th{font-weight:500;color:var(--soft)}
li{margin:4px 0;max-width:80ch}
"""

SCRIPT = """
const show = () => {
  const plan = document.querySelector('input[name=plan]:checked')?.value ?? document.querySelector('.plan')?.id.slice(5);
  for (const e of document.querySelectorAll('.plan')) e.style.display = e.id === 'plan-' + plan ? '' : 'none';
  for (const e of document.querySelectorAll('.about')) e.hidden = e.id !== 'about-' + plan;
  for (const [id, mark, hide] of [['#show-lows', '.low', 'hide-lows'], ['#show-collect', '.collect', 'hide-collect']]) {
    const toggle = document.querySelector(id);
    if (!toggle) continue;
    toggle.parentElement.hidden = !document.querySelector('#plan-' + plan + ' ' + mark);
    document.querySelector('.map').classList.toggle(hide, !toggle.checked);
  }
};
document.addEventListener('change', show);
show();
"""


def bullets(texts):
    return "<ul>" + "".join(f"<li>{escape(t)}</li>" for t in texts) + "</ul>"


def gap_note(p):
    """The check concerns the issued stakes only, not a draft or a missing sheet."""
    if not (p["ok"] and p.get("stakes_ok") and f"{p['family']}-stakes.csv" in p["files"]):
        return "no stakes issued"
    return stake_clearance.note(p.get("row_clearance"))


def compare(plans, subsoiling, limit, limits_changed, wind=None):
    passed = "passed, with limits changed by the expert" if limits_changed else "passed"
    fields = [("Row checks", lambda p: passed if p["ok"] else "draft: " + "; ".join(p["problems"])),
              ("Stake-out points", lambda p: f"{p['stake_count']:,} checked"
               if p.get("stakes_ok") and f"{p['family']}-stakes.csv" in p["files"] else "no stakes issued"),
              ("Gaps if row stakes are joined directly", gap_note),
              ("Rows", lambda p: f"{p['rows']}"),
              ("Total row length", lambda p: f"{p['length_m']:,.0f} m"),
              ("Trees", lambda p: f"{p['trees']:,} at {p['tree_spacing_m']:g} m"),
              ("Target spacing", lambda p: f"{p['spacing_m']:g} ± {p['layout']['tolerance_m']:g} m"),
              ("Guide surface", lambda p: f"{p['skew_pct']:g}% fall away from valleys" if p["skew_pct"]
               else "Level contours"),
              ("Within target / unmeasured",
               lambda p: f"{p['layout']['on_target_share']:.1%} / {p['layout']['unmeasured_share']:.1%}"),
              ("Too close / too far apart",
               lambda p: f"{p['layout']['too_close_share']:.1%} / {p['layout']['too_wide_share']:.1%}"),
              ("Closest rows, including tips",
               lambda p: f"{p['layout']['closest_m']:.2f} m" if p["layout"]["closest_m"] is not None
               else f"no pair within {2 * p['spacing_m']:g} m"),
              ("Rows from selected guides", lambda p: f"{p['layout']['from_guides_m']:,.0f} m"),
              ("Points with no row group", lambda p: ", ".join(p["layout"]["unused_points"]) or "none"),
              ("Row strips / headlands", lambda p: f"{p['covered']:.1%} / {p['turning']:.1%}"),
              ("Typical / longest row", lambda p: f"{p['median_m']:.0f} m / {p['longest_m']:.0f} m"),
              ("Tightest curve",
               lambda p: f"{p['min_radius_m']:.1f} m radius" if p["min_radius_m"] < 1e4 else "straight"),
              ("Do not rip (overlaps counted once)", lambda p: p["risk_text"]),
              ("Low points to check", lambda p: str(p.get("low_points", "draft, not checked"))),
              (f"Too steep to rip (over {limit:g}%)",
               lambda p: f"{p['steep_m'] / p['measured_m']:.0%} of the length"),
              ("Leads water to a valley (falls more than 0.3%)",
               lambda p: f"{p['to_valley_m'] / p['measured_m']:.0%} of the length")]
    if any("free_width_m" in p["layout"] for p in plans):
        fields.append(("Narrowest space on the drawing",
                       lambda p: f"{p['layout']['free_width_m']:.3f} m between protected strips"
                       if p["layout"].get("free_width_m") is not None else "no nearby pair"))
    if subsoiling:
        fields = [f for f in fields if f[0] != "Trees"]
    wind_note = ""
    if wind is not None:
        wind_note = ("<p>Wind direction is clockwise from true north. This measures row alignment only. "
                     "It does not predict how much ground is sheltered.</p>")
        fields.append((f"Row length across wind from {wind:g}° (±30° from perpendicular)",
                       lambda p: f"{p['across_wind_share']:.1%}" if p.get("across_wind_share") is not None
                       else "not measured"))
    head = "".join(f"<th scope='col'>{escape(p['title'])}</th>" for p in plans)
    body = "".join(f"<tr><th scope='row'>{n}</th>" + "".join(f"<td>{escape(f(p))}</td>" for p in plans) + "</tr>"
                   for n, f in fields)
    files = "".join("<td>" + "<br>".join(f'<a href="{escape(f)}">{escape(f)}</a>' for f in p["files"]) + "</td>"
                    for p in plans)
    return (f"<h2>Compare</h2><div class='scroll'><table><thead><tr><td></td>{head}</tr></thead>"
            f"<tbody>{body}<tr><th scope='row'>Files</th>{files}</tr></tbody></table></div>"
            f"{wind_note}"
            "<p>The direct connections use the issued points on rows with their own stakes. Other rows keep "
            "their planned curves. See <code>row_clearance</code> in <code>plan.json</code> for the row IDs "
            "and the first stake of each affected span. Recheck the gaps after moving stakes.</p>"
            "<p>Spacing includes neighbouring groups. The percentages within target and unmeasured refer to "
            "total row length. A place is within target "
            "when at least one side is measured and every measured side fits. We look for facing rows within twice "
            "the target and ignore gaps above the target that cross more than 0.5 m of excluded ground. "
            "Unmeasured means neither side gives a usable gap. The minimum distance still includes tips and "
            "rows across paths.</p>"
            "<p>Row strips and headlands are shares of the workable area. The red warnings refer to all "
            "measured length, including any plough passes between rows.</p>"
            "<p>Low points are checked only along rows with a full window of measured elevations. "
            "The check skips row ends, short rows, gaps in the terrain data and passes between rows. "
            "Rises are rounded to 0.001 m to show the threshold. Terrain accuracy can be lower. "
            "A zero count does not rule out ponding.</p>"
            "<p>A selected point can guide a group without a row passing through the point. "
            "Other groups follow additional contours.</p>")


def page(s, svg, width, height, charts, lists):
    plans, kind = s["plans"], "sketch" if s["sketch"] else "plan"
    subsoiling, terrain = s["answers"]["use"] == "subsoiling", s["terrain"]
    first = next((p for p in plans if p["id"] == s["recommended"]), plans[0] if plans else None)
    if s["sketch"]:
        lead = (f"This is a sketch, not a plan. The terrain data are too coarse "
                f"({terrain['native_cell_m']:g} m cells) to place rows. It shows where the valleys, the ridges and "
                "the possible keypoints are, so you know where a survey pays off.")
    elif s["recommended"]:
        lead = f"Recommended: <strong>{escape(first['title'])}</strong>. {escape(s['recommendation'])}"
    else:
        lead = escape(s["recommendation"])
    tabs = "".join(f'<label><input type="radio" name="plan" value="{p["family"]}"{" checked" if p is first else ""}>'
                   f'<span>{escape(p["title"])}</span></label>' for p in plans)
    if len(plans) > 1:
        tabs = f'<fieldset class="tabs" aria-label="Plan to show">{tabs}</fieldset>'
    legend = [("boundary", "your land"), ("valley", "valley floor"), ("ridge", "ridge")]
    if plans:
        legend += [("keyline", "keyline or guideline"), ("row", "ripped line" if subsoiling else "tree row"),
                   ("flag", "too steep or leads water to a valley: do not rip")]
    if any(p["passes_m"] for p in plans):
        legend.append(("pass", "plough pass between rows"))
    legend = "".join(f'<li><svg viewBox="0 0 24 8" aria-hidden="true"><path class="{c}" d="M0 4H24"/></svg>{n}</li>'
                     for c, n in legend)
    toggle, check = "", ""
    if lists:
        half = s["low_check"]["window_m"] / 2
        toggle = ('<label class="low-toggle"><input type="checkbox" id="show-lows" checked>'
                  'Show low points along rows (purple rings)</label>')
        check = (f'<p>The ground rises by at least {s["low_check"]["min_pct"]:g}% on average over {half:g} m '
                 'along the row in each direction. Walk these points after rain. Small rises can be survey noise. '
                 'These points alone cannot tell you where water will collect.</p>')
    gather = ""
    if any(p.get("collect_points") for p in plans):
        c = s["collect_check"]
        toggle += ('<label class="collect-toggle"><input type="checkbox" id="show-collect" checked>'
                   'Show where water may slow and gather (orange dots)</label>')
        gather = (f'<p>Orange dots: water may slow and gather here. Measured over {c["window_m"]:g} m along the row, '
                  f'the row stops falling and starts rising at the dot, each by more than {c["deadband_pct"]:g}%. '
                  'A change that small can be survey noise. '
                  f'The measure leaves out {c["window_m"] / 2:g} m at each row end and rows shorter than the window. '
                  f'The map leaves out dots within {c["gap_m"]:g} m of a dot already shown, and within '
                  f'{c["gap_m"]:g} m of a valley floor, where water gathers anyway. ')
    # Only a plan with purple rings of its own explains how the dots differ from them.
    stand = {True: "The purple low points are a different measure, and neither shows that water will stand. ",
             False: "A dot does not show that water will stand. "}
    about = "".join(f'<section class="about" id="about-{p["family"]}"><p>{escape(p["about"])}</p>'
                    + (gather + stand[p["id"] in lists] + "Walk these places after rain.</p>"
                       if p.get("collect_points") else "")
                    + (check + lists[p["id"]] if p["id"] in lists else "") + "</section>" for p in plans)
    if charts:
        charts = "<h2>Keypoints on the valley profiles</h2>" + charts
    warned = "<h2>Check these</h2>" + bullets(s["warnings"]) if s["warnings"] else ""
    kept = "<h2>Kept clear</h2>" + bullets(s["avoided"]) if s["avoided"] else ""
    care = bullets([
        "This is a concept from a terrain model. Check the levels of the keyline on site before you dig or plant.",
        "Walk the keypoints after heavy rain. Check where water slows down and whether the soil is deeper and wetter.",
        "Does the field have drains? Trace them to their outlets. Locate buried pipes and cables. "
        "Check permits before you rip or dig.",
        "A ditch or a raised bank holds water back. It needs a level or measured sill, a safe overflow path "
        "for a larger storm, and its own check. The ripping results of this plan say nothing about it.",
        "The method is experimental. Try one group of rows first and watch where the water goes."])
    data = " ".join([f"{terrain['name']}, {terrain['native_cell_m']:g} m cells.", *(terrain.get("notes") or []),
                     f"Licence: {terrain['licence']}.", terrain.get("attribution") or ""])
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{escape(s['name'])} – keyline {kind}</title>
<style>{STYLE}</style>
</head>
<body><main>
<h1>{escape(s['name'])}</h1>
<p class="lead">{lead}</p>
{tabs if len(plans) > 1 else ''}
{toggle}
<svg class="map" viewBox="0 0 {width:.1f} {height:.1f}" role="img" aria-label="Map of the {kind}, north is up">{svg}</svg>
<ul class="legend">{legend}</ul>
<p class="meta">North is up. {s['area_ha']:.1f} ha.</p>
{about}
{compare(plans, subsoiling, s['slope_limit_pct'], s['limits_changed'], s['answers'].get('wind_from')) if plans else ''}
{warned}
{charts}
<h2>Why it looks like this</h2>
{bullets(s['reasons'])}
{kept}
<h2>Before you mark anything out</h2>
{care}
<h2>Terrain data</h2>
<p>{escape(data)}</p>
<p class="meta">Planner scripts <code>{escape(s['planner']['scripts_sha256'][:12])}</code> ·
defaults <code>{escape(s['planner']['defaults_sha256'][:12])}</code>. See plan.json for full versions.</p>
</main>
<script>{SCRIPT}</script>
</body></html>
"""
