#!/usr/bin/env python3
"""Draw and measure keyline plans from one site file, without expert decisions.

    bash run.sh make_plan site.json --out work/my-farm

The site file holds the user's answers (references/site-file.md). Every professional choice that
the user did not make is made here by a stated rule, and the reason is written into the result.
Any choice can be fixed under "expert" in the site file.

Exit codes: 0 = at least one plan passed every geometry check, 2 = plans were drawn but none
passed, 3 = sketch only (the terrain data are too coarse for rows), 1 = the input must be fixed.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tomllib

import geopandas as gpd
import numpy as np
import pyogrio
import rasterio
from rasterio.crs import CRS
from rasterio.warp import Resampling, calculate_default_transform, reproject
import shapely

import fetch_terrain
import plan_report

SCRIPTS = Path(__file__).absolute().parent
DEFAULTS = SCRIPTS.parent / "config" / "keyline-defaults.toml"
NOTE = "decisions.md"
MIN_VALLEY_M = 150.0      # shorter valleys are served by a neighbour's keyline
MAX_WATER_SHARE = 0.10    # share of row length sloping to a valley that a plan may have before a warning
MACHINES = {              # width and turning radius in metres when the user does not know them
    "silvopasture": (3.0, 6.0), "orchard": (2.5, 5.0), "alley": (6.0, 9.0), "subsoiling": (3.0, 6.0)}
HAND = (1.0, 2.0)         # no machine: a person with a two-wheel tractor
SPACING = {"silvopasture": 20.0, "orchard": 7.0, "alley": 24.0, "subsoiling": 6.0}
TREES = {"silvopasture": 5.0, "orchard": 4.0, "alley": 6.0, "subsoiling": 5.0}


class SiteError(ValueError):
    """The user can fix this."""


def number(site, name, default, low, high):
    value = site.get(name)
    if value is None:
        return default
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not low <= value <= high:
        raise SiteError(f'"{name}" must be a number between {low:g} and {high:g}.')
    return float(value)


def answers(site):
    """The user's answers completed with defaults, and a sentence for every default."""
    known = {"name", "boundary", "terrain", "use", "machine", "avoid", "row_spacing_m",
             "tree_spacing_m", "rip_between_rows_m", "expert"}
    if not isinstance(site, dict) or set(site) - known:
        raise SiteError("Unknown field in the site file: " + ", ".join(sorted(set(site) - known))
                        if isinstance(site, dict) else "The site file must be a JSON object.")
    if not site.get("boundary"):
        raise SiteError('The site file needs "boundary": a GeoJSON, KML or GeoPackage outline of the land.')
    use = site.get("use") or "silvopasture"
    if use not in SPACING:
        raise SiteError(f'"use" must be one of: {", ".join(SPACING)}.')
    why = [] if site.get("use") else ["Use was not given: planned as silvopasture (trees with grazing)."]
    machine = site.get("machine")
    if machine == "none":
        width, radius = HAND
        why.append(f"No machine: rows only need {width:g} m of clearance.")
    elif machine is None:
        width, radius = MACHINES[use]
        why.append(f"Machine was not given: assumed {width:g} m wide with a {radius:g} m turning radius. "
                   "Measure your widest machine before you mark anything out.")
    elif isinstance(machine, dict) and not set(machine) - {"width_m", "turning_radius_m"}:
        width = number(machine, "width_m", None, 0.5, 40)
        if width is None:
            raise SiteError('"machine" needs "width_m", or set "machine" to "none".')
        radius = number(machine, "turning_radius_m", None, 1, 40)
        if radius is None:
            radius = max(5.0, 1.5 * width)
            why.append(f"Turning radius was not given: assumed {radius:g} m. Check it on the machine.")
    else:
        raise SiteError('"machine" must be {"width_m": …, "turning_radius_m": …} or "none".')
    spacing = number(site, "row_spacing_m", None, 1, 200)
    if spacing is None:
        spacing = max(1, round(SPACING[use] / width)) * width + (0 if use == "subsoiling" else 1.0)
        why.append(f"Row spacing was not given: {spacing:g} m, a whole number of {width:g} m machine passes"
                   + ("." if use == "subsoiling" else " plus 1 m for the tree strip."))
    if spacing < width + 0.5:
        raise SiteError(f"Row spacing ({spacing:g} m) must be at least the machine width plus 0.5 m "
                        f"({width + 0.5:g} m).")
    trees = number(site, "tree_spacing_m", None, 0.2, 100)
    if trees is None:
        trees = TREES[use]
        if use != "subsoiling":
            why.append(f"Tree spacing was not given: {trees:g} m. It depends on the species; "
                       "it changes the tree count, not the rows.")
    between = number(site, "rip_between_rows_m", None, 0.5, 100)
    return dict(name=str(site.get("name") or "My land"), use=use, width=width, radius=radius,
                spacing=spacing, trees=trees, between=between), why


# --- terrain, boundary and what to avoid ----------------------------------------------------

def own_terrain(source, boundary, out):
    """Bring the user's own terrain model into data/dem.tif, in a metric projection."""
    with rasterio.open(source) as src:
        if src.crs is None:
            raise SiteError("The terrain file has no coordinate system. Export it again with one.")
        if (src.units[0] or "").lower() in ("ft", "foot", "feet", "us survey foot", "us-ft"):
            raise SiteError("The terrain heights are in feet. Convert them to metres first.")
        point = boundary.centroid
        metric = src.crs.is_projected and src.crs.linear_units.lower() in ("metre", "meter")
        crs = src.crs if metric else CRS.from_user_input(fetch_terrain.utm_crs(point.x, point.y))
        area = fetch_terrain.project(boundary, crs)
        if metric and src.transform.b == src.transform.d == 0 and abs(src.res[0] - src.res[1]) < 1e-6:
            shutil.copyfile(source, out / "dem.tif")
            cell = float(src.res[0])
        else:
            transform, w, h = calculate_default_transform(src.crs, crs, src.width, src.height, *src.bounds)
            cell = float(max(abs(transform.a), abs(transform.e)))
            transform = rasterio.transform.from_origin(transform.c, transform.f, cell, cell)
            data = np.full((h, w), fetch_terrain.NODATA, dtype="float32")
            reproject(rasterio.band(src, 1), data, dst_transform=transform, dst_crs=crs,
                      dst_nodata=fetch_terrain.NODATA, resampling=Resampling.bilinear)
            with rasterio.open(out / "dem.tif", "w", driver="GTiff", count=1, width=w, height=h,
                               dtype="float32", crs=crs, transform=transform, nodata=fetch_terrain.NODATA,
                               compress="deflate", tiled=True) as dst:
                dst.write(data, 1)
                dst.set_band_unit(1, "m")
        write_layer(out / "boundary.gpkg", "boundary", [area], crs)
    info = dict(source_id="own", name="Your own terrain model", native_cell_m=round(cell, 3), model="DTM",
                licence="your own data", attribution="", survey_date=None,
                usable_for=fetch_terrain.usable_for(cell),
                notes=["Assumed to be bare earth, without trees and buildings."])
    (out / "terrain.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return info


def write_layer(path, layer, geometries, crs):
    gpd.GeoDataFrame({"id": [str(i + 1) for i in range(len(geometries))]},
                     geometry=[shapely.multipolygons([p for p in shapely.get_parts(g)]) for g in geometries],
                     crs=crs).to_file(path, layer=layer, driver="GPKG")


def avoid_layers(items, folder, out, crs, boundary):
    """Everything to avoid becomes polygons with the requested margin."""
    if not isinstance(items, list):
        raise SiteError('"avoid" must be a list.')
    result, names = [], []
    for i, item in enumerate(items, 1):
        if not isinstance(item, dict) or not item.get("file") or set(item) - {"name", "file", "margin_m"}:
            raise SiteError('Each "avoid" item needs "file", and may have "name" and "margin_m".')
        path = folder / item["file"]
        name = str(item.get("name") or path.stem)
        margin = number(item, "margin_m", 0.0, 0, 500)
        shapes = []
        try:
            for layer, _ in pyogrio.list_layers(path):
                frame = pyogrio.read_dataframe(path, layer=layer, columns=[])
                if isinstance(frame, gpd.GeoDataFrame) and len(frame):
                    frame = frame.set_crs(4326) if frame.crs is None else frame
                    shapes.extend(shapely.force_2d(frame.to_crs(crs).geometry.dropna().values))
        except Exception as error:
            raise SiteError(f"Cannot read {path.name} ({type(error).__name__}).") from error
        if margin == 0 and any(shapely.get_dimensions(shapes) < 2):
            raise SiteError(f'"{name}" has lines or points: give it "margin_m", the distance to keep on each side.')
        area = shapely.make_valid(shapely.union_all(shapely.buffer(shapes, margin)))
        area = shapely.union_all([p for p in shapely.get_parts(area) if p.geom_type.endswith("Polygon")])
        if area.is_empty or not area.intersects(boundary):
            names.append(f"{name}: does not touch the land, left out.")
            continue
        write_layer(out / "avoid.gpkg", f"avoid_{i}", [area], crs)
        result.append(f"data/avoid.gpkg|avoid_{i}")
        names.append(f"{name}: kept clear" + (f" with {margin:g} m on each side." if margin else "."))
    return result, names


# --- configuration --------------------------------------------------------------------------

def toml(value):
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, list):
        return "[" + ", ".join(map(toml, value)) + "]"
    return "{ " + ", ".join(f"{json.dumps(k)} = {toml(v)}" for k, v in value.items()) + " }"


class Project:
    """The configuration file of one run: the defaults, the site's values and the decisions."""

    def __init__(self, folder):
        self.folder = folder
        self.config = tomllib.loads(DEFAULTS.read_text(encoding="utf-8"))
        self.config["decisions"] = {}
        self.reasons = []
        self.fixed = set()    # settings that the expert fixed

    def set(self, key, value):
        section, name = key.split(".", 1)
        if section == "project":
            self.config[section][name] = value
            return
        if section not in self.config or name not in self.config[section]:
            raise SiteError(f'Unknown setting under "expert": {key}.')
        self.config[section][name] = {**self.config[section][name], "value": value,
                                      "basis": "Project decision", "decision": NOTE}

    def decide(self, key, value, reason=None):
        self.config["decisions"][key] = {"value": value, "decision": NOTE}
        if reason:
            self.reasons.append(reason)

    def write(self, path="keyline.toml", **changes):
        config = {s: dict(v) for s, v in self.config.items()}
        for key, value in changes.items():
            section, name = key.split("__")
            entry = config[section][name]
            config[section][name] = {**entry, "value": value} if isinstance(entry, dict) else value
        lines = []
        for section, values in config.items():
            lines.append(f"[{section}]")
            lines.extend(f"{k} = {toml(v)}" for k, v in values.items())
            lines.append("")
        (self.folder / path).write_text("\n".join(lines), encoding="utf-8")
        return path

    def run(self, script, *args, allowed=(0,), config="keyline.toml", log=None):
        command = [sys.executable, "-B", str(SCRIPTS / f"{script}.py"), "--config", config, *map(str, args)]
        done = subprocess.run(command, cwd=self.folder, capture_output=True, text=True)
        logs = self.folder / "logs"
        logs.mkdir(exist_ok=True)
        (logs / f"{log or script}.txt").write_text(done.stdout + done.stderr, encoding="utf-8")
        if done.returncode not in allowed:
            tail = "\n".join((done.stdout + done.stderr).strip().splitlines()[-6:])
            raise SiteError(f"The step {script} stopped (code {done.returncode}).\n{tail}")
        return done.returncode

    def layer(self, file, name):
        path = self.folder / file
        if not path.exists() or name not in [n for n, _ in pyogrio.list_layers(path)]:
            return gpd.GeoDataFrame({"id": []}, geometry=[], crs=self.config["project"]["crs"])
        return pyogrio.read_dataframe(path, layer=name)


# --- the professional choices, each with its rule -------------------------------------------

def choose_threshold(project, expert):
    """Catchment size at which a hollow counts as a valley."""
    if "valley_threshold_m2" in expert:
        project.decide("valley_threshold_m2", expert["valley_threshold_m2"],
                       f"Valleys start at a catchment of {expert['valley_threshold_m2']:g} m² (set by the expert).")
        return
    candidates = project.config["landform"]["valley_threshold_candidates_m2"]["value"]
    pick = sorted(candidates)[len(candidates) // 2]
    project.decide("valley_threshold_m2", pick,
                   f"A hollow counts as a valley once {pick:g} m² drains into it: the middle of the tested values. "
                   "A smaller value finds more, shorter valleys.")


def choose_keypoints(project, expert):
    points = project.layer("base/keypoint.gpkg", "keypoint_candidates")
    valleys = project.layer("base/landform.gpkg", "valley_main_lines")
    limit = project.config["keypoint"]["a_significant_r_max"]["value"]
    if "keypoints" in expert:
        chosen = list(expert["keypoints"])
        project.reasons.append("Keypoints set by the expert: " + ", ".join(chosen) + ".")
    else:
        chosen = []
        for valley in valleys.sort_values("catchment_m2", ascending=False).itertuples():
            mine = points[(points.valley_id == valley.id) & (points.type_name == "A")]
            good = mine[(mine.ratio_r <= limit) & (mine.at_mouth == 0) & (mine.on_workable_area == 1)]
            if valley.length_m < MIN_VALLEY_M:
                project.reasons.append(f"{valley.id}: {valley.length_m:.0f} m long, too short for its own keyline.")
            elif good.empty:
                project.reasons.append(f"{valley.id}: no clear flattening on workable ground, so no keypoint.")
            else:
                p = good.sort_values("rank").iloc[0]
                chosen.append(p.id)
                project.reasons.append(
                    f"{valley.id}: keypoint {p.id} at {p.z_m:.1f} m. It is the first place below the valley head "
                    f"where the valley floor clearly flattens, from {p.gradient_above_pct:.1f}% to "
                    f"{p.gradient_below_pct:.1f}%.")
    if chosen:
        project.decide("keypoints", chosen)
        taken = set(points[points.id.isin(chosen)].valley_id)
        others = sorted(set(points[points.type_name.isin(["A", "B"])].valley_id) - taken)
        if others:
            project.decide("without_keypoint", others)
        return
    guides = project.layer("base/keypoint.gpkg", "guide_point_candidates")
    if guides.empty:
        raise SiteError("No keypoint and no place where water enters from above was found. The land may be too flat "
                        "or too even for a keyline pattern. Rows along the contour or across the wind may suit it better.")
    order = {"lowest_one": 0, "lowest": 0, "flow_acc": 1, "runoff_entry": 2}
    g = guides.assign(o=[order.get(m, 9) for m in guides.method]).sort_values("o").iloc[0]
    project.decide("guide_points", [g.id],
                   f"No usable keypoint on this land. The rows follow a guideline from {g.id} at {g.z_m:.1f} m, "
                   "where water enters from the land above.")


def choose_directions(project, expert):
    length = expert.get("keyline_length", "valley_shape")
    project.decide("keyline_length", length, {
        "valley_shape": "Each keyline ends where its own valley ends, so neighbouring valleys keep their own line.",
        "shared": "Each keyline runs on across the neighbouring valleys at the same height."}.get(length))
    lines = project.layer("base/guidelines.gpkg", "start_lines")
    lines = lines[(lines.type_name != "keyline") | (lines.variant == length)]
    keys = lines[lines.type_name == "keyline"]
    use = keys if len(keys) else lines
    proposed = {r.id: r.proposed_direction for r in use.itertuples()}
    proposed.update(expert.get("guideline_directions", {}))
    project.decide("guideline_directions", proposed,
                   "Rows are laid parallel to the lines " + ", ".join(sorted(proposed)) + ", uphill and downhill. "
                   "Every row is then measured, so the direction of the water is checked, not assumed.")


# --- the plans ------------------------------------------------------------------------------

FAMILIES = {
    "long": ("Long rows", "Rows run through and the plough works everywhere. Places where a ripped line leads "
             "water towards a valley are marked on the map.", dict(bundle__water_rule_flag_only=True)),
    "water": ("Water first", "Rows are cut wherever a ripped line would lead water towards a valley or run too "
              "steeply. More, shorter rows and more turning.",
              dict(bundle__water_rule_flag_only=False, bundle__separate_tree_row_and_rip=False)),
    "wide": ("Wider alleys", "As long rows, with one more machine pass between them. Fewer trees, less work.", None),
}
FIT = ["--local", "--rim-offset-shift", "--new-turn-area"]
TIGHT = dict(bundle__curve_base_m=2.0, bundle__curve_margin_m=2.0)
SMOOTH = dict(bundle__curve_base_m=2.0, bundle__curve_margin_m=4.0, bundle__smoothing_sigma_m=10.0)
STYLES = {"": (TIGHT, []), "fitted": (TIGHT, FIT), "smooth": (SMOOTH, []), "smooth-fitted": (SMOOTH, FIT)}


def plan_settings(project, a, family, style, spacing):
    """Everything in which one plan differs from the project's configuration."""
    changes = {**(FAMILIES[family][2] or FAMILIES["long"][2]), **STYLES[style][0],
               # Rows of different bundles may close up to half a row spacing, never below the machine's width.
               "bundle__wedge_min_spacing_m": max(a["width"] + 0.5, spacing / 2)}
    changes = {k: v for k, v in changes.items() if k.replace("__", ".") not in project.fixed}
    return changes


def draw(project, a, family, style):
    name = family + (f"-{style}" if style else "")
    spacing = a["spacing"] + (a["width"] if family == "wide" else 0)
    config = project.write(f"config/{name}.toml", **plan_settings(project, a, family, style, spacing))
    command = ["--target", f"plans/{name}", "--tree-spacing", a["trees"], *STYLES[style][1]]
    if spacing != a["spacing"]:    # the guidelines were checked with the project's own spacing
        command += ["--row-spacing", spacing]
    if a["between"]:
        command += ["--pass-spacing", a["between"], "--pass-curve-cut", "--pass-smoothing"]
    try:
        project.run("draw_variant", *command, allowed=(0, 2), config=config, log=f"plan-{name}")
        s = json.loads((project.folder / f"plans/{name}/summary.json").read_text(encoding="utf-8"))
    except (SiteError, OSError) as error:
        return dict(id=name, family=family, ok=False, error=str(error))
    rows = project.layer(f"plans/{name}/pattern.gpkg", "rows")
    flagged = (s.get("water_flag") or {}).get("length_m") or {}
    curves = min((c["min_radius_m"] for c in s["curve"]), default=math.inf)
    return dict(id=name, family=family, style=style, title=FAMILIES[family][0], about=FAMILIES[family][1], ok=bool(s["geometry_ok"]),
                config=config, rows=s["row_count"], length_m=s["row_length_m"], trees=s["tree_count"],
                spacing_m=spacing, tree_spacing_m=a["trees"], longest_m=float(rows.length.max()),
                median_m=float(rows.length.median()), min_radius_m=curves,
                clearance_m=s["min_side_offset_m"], covered=s["coverage_share"]["row_strip_ratio"],
                turning=s["coverage_share"]["headland_ratio"],
                to_valley_m=flagged.get("toward_valley", 0.0), steep_m=flagged.get("above_p90", 0.0),
                passes_m=(s["passes"] or {}).get("length_m"), problems=problems(s))


def problems(s):
    found = []
    tight = max((c["tight_row_count"] for c in s["curve"]), default=0)
    faulty = s["continuous_curve"]["rows"]["faulty_line_count"]
    if tight or faulty:
        found.append(f"{max(tight, faulty)} rows bend more tightly than the machine can turn")
    if s["tight_side_offset_rows"]:
        found.append(f"{len(s['tight_side_offset_rows'])} rows run too close to the edge for the machine")
    if s["banned_rows"]:
        found.append(f"{len(s['banned_rows'])} rows enter ground that must stay clear")
    if s["short_rows"]:
        found.append(f"{len(s['short_rows'])} rows are too short")
    if not s["geometry_ok"] and not found:
        found.append("some rows failed a slope, spacing or length check (see report/07-measure.json)")
    return found


def draw_all(project, a, workers):
    """Two styles for every family first; the smoother ones only where none passed."""
    (project.folder / "config").mkdir(exist_ok=True)
    (project.folder / "plans").mkdir(exist_ok=True)
    results = []
    with ThreadPoolExecutor(workers) as pool:
        for styles in (("", "fitted"), ("smooth", "smooth-fitted")):
            open_families = [f for f in FAMILIES if not any(r["ok"] for r in results if r["family"] == f)]
            jobs = [pool.submit(draw, project, a, f, s) for f in open_families for s in styles]
            results.extend(j.result() for j in jobs)
    return results


def best(results):
    """The longest passing drawing of every family; without one, the drawing with the fewest problems."""
    chosen = []
    for family in FAMILIES:
        mine = [r for r in results if r["family"] == family and "rows" in r and r["rows"]]
        if mine:
            chosen.append(max(mine, key=lambda r: (r["ok"], -len(r["problems"]), r["length_m"])))
    return chosen


def recommend(plans):
    """Long rows, unless cutting them for the water costs little length."""
    passing = {p["family"]: p for p in plans if p["ok"]}
    if not passing:
        return None, "No plan passed every check. Treat all of them as drafts and look at the listed problems."
    long, water = passing.get("long"), passing.get("water")
    if long:
        share = long["to_valley_m"] / long["length_m"]
        kept = water["length_m"] / long["length_m"] if water else 0
        if share and (kept >= 0.95 or (share > MAX_WATER_SHARE and kept >= 0.75)):
            return water["id"], (f"With long rows, {share:.0%} of the row length would lead water towards a valley. "
                                 f"The plan that cuts them there has {water['length_m']:,.0f} m of rows, "
                                 f"against {long['length_m']:,.0f} m.")
        if not share:
            return long["id"], "Its rows are the simplest to work, and none of them leads water towards a valley."
        return long["id"], (f"Its rows are the simplest to work. {share:.0%} of their length leads water towards a valley: "
                            "lift the plough on the marked stretches.")
    p = max(passing.values(), key=lambda x: x["length_m"])
    return p["id"], "It has the most row length among the plans that passed every check."


# --- the whole run --------------------------------------------------------------------------

def make(site_file, out, workers, terrain_source="auto"):
    try:
        site = json.loads(Path(site_file).read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        raise SiteError(f"Cannot read the site file: {error}") from error
    a, why = answers(site)
    expert = site.get("expert") or {}
    folder = Path(site_file).resolve().parent
    out = Path(out).resolve()
    if out.exists() and any(out.iterdir()):
        raise SiteError(f"The output folder is not empty: {out}. Choose a new one.")
    data = out / "data"
    data.mkdir(parents=True)
    shutil.copyfile(site_file, out / "site.json")
    outline = folder / site["boundary"]
    boundary = fetch_terrain.read_boundary(outline)
    print("1/5 terrain", flush=True)
    if site.get("terrain"):
        info = own_terrain(folder / site["terrain"], boundary, data)
    else:
        code = fetch_terrain.main(["--boundary", str(outline), "--out", str(data), "--source", terrain_source])
        if code == fetch_terrain.EXIT_ERROR:
            raise SiteError("The terrain could not be downloaded, see the message above.")
        info = json.loads((data / "terrain.json").read_text(encoding="utf-8"))
    sketch = info["usable_for"] != "rows"
    with rasterio.open(data / "dem.tif") as dem:
        crs, cell = dem.crs.to_string(), dem.res[0]
    land = shapely.union_all(pyogrio.read_dataframe(data / "boundary.gpkg", layer="boundary").geometry.values)
    layers, avoided = avoid_layers(site.get("avoid") or [], folder, data, crs, land)

    project = Project(out)
    project.reasons.extend(why)
    for key, value in dict(title=a["name"], crs=crs, dem="data/dem.tif", boundary="data/boundary.gpkg|boundary",
                           excluded_layers=layers, output_dir="base", raster_dir="raster",
                           knowledge_base="references", decision_log_dir=".").items():
        project.set(f"project.{key}", value)
    for key, value in {"pattern.row_spacing_m": a["spacing"], "equipment.max_width_m": a["width"],
                       "equipment.min_turning_radius_m": a["radius"],
                       "bundle.separate_tree_row_and_rip": True, "bundle.water_rule_flag_only": True,
                       "bundle.no_headland_beside_foreign_row": True,
                       "bundle.foreign_spacing_in_bundle_build": True,
                       "bundle.wedge_min_spacing_m": max(a["width"] + 0.5, a["spacing"] / 2)}.items():
        project.set(key, value)
    if sketch:
        grid = 10.0
        for key, value in {"dem.max_cell_size_m": max(cell, info["native_cell_m"]) + 1, "dem.work_grid_m": grid,
                           "dem.smoothing_sigma_m": 2 * grid, "landform.smoothing_sigma_m": 2 * grid,
                           "landform.valley_threshold_candidates_m2": [2e4, 5e4, 1e5],
                           "landform.ridge_threshold_m2": 5e4, "landform.min_side_branch_m": 100.0,
                           "keypoint.gradient_window_m": 150.0, "keypoint.profile_step_m": grid,
                           "keypoint.contour_intervals_m": [2.0, 5.0, 10.0]}.items():
            project.set(key, value)
    for key, value in (expert.get("settings") or {}).items():
        project.set(key, value)
        project.fixed.add(key)
    project.decide("dem_accepted", "accepted for a concept plan; levels are checked on site before digging")
    choose_threshold(project, expert)
    project.decide("secondary_valley_exclusion", [])

    print("2/5 valleys, ridges and slopes", flush=True)
    project.write()
    project.run("prepare_terrain", allowed=(0, 2) if sketch else (0,))
    project.run("analyse_landform", allowed=(0, 2) if sketch else (0,))
    print("3/5 keypoints", flush=True)
    project.run("find_keypoints", allowed=(0, 3))
    plans, choice, text = [], None, ""
    if not sketch:
        choose_keypoints(project, expert)
        project.write()
        project.run("find_keypoints")
        project.run("draw_guidelines", allowed=(3,), log="draw_guidelines-candidates")
        choose_directions(project, expert)
        project.write()
        project.run("draw_guidelines", allowed=(0, 2))
        print("4/5 drawing and measuring plans", flush=True)
        results = draw_all(project, a, workers)
        plans = best(results)
        if not plans:
            raise SiteError("No plan could be drawn. " + results[0].get("error", ""))
        for family in set(FAMILIES) - {p["family"] for p in plans}:
            error = next((r["error"] for r in results if r["family"] == family and "error" in r), "no row fits")
            project.reasons.append(f'The plan "{FAMILIES[family][0]}" could not be drawn: {error.splitlines()[-1]}')
        choice, text = recommend(plans)
        for plan in plans:
            stakes(project, a, plan)
    print("5/5 map and files", flush=True)
    summary = dict(name=a["name"], sketch=sketch, answers=a, terrain=info, crs=crs, area_ha=land.area / 1e4,
                   avoided=avoided, reasons=project.reasons, plans=plans, recommended=choice, recommendation=text)
    (out / NOTE).write_text("# Choices and reasons\n\n" + "\n".join(f"- {r}" for r in project.reasons) + "\n",
                            encoding="utf-8")
    plan_report.write(project, summary)
    return summary


def stakes(project, a, plan):
    """Stake-out table of one plan; the plan stays valid without it."""
    config = project.write(f"config/{plan['id']}-stakes.toml", project__output_dir=f"plans/{plan['id']}",
                           pattern__row_spacing_m=plan["spacing_m"],
                           **plan_settings(project, a, plan["family"], plan["style"], plan["spacing_m"]))
    try:
        # stake_out only trusts terrain that was prepared for this very output folder.
        project.run("prepare_terrain", config=config, log=f"stakes-{plan['id']}-terrain")
        project.run("stake_out", allowed=(0, 2), config=config, log=f"stakes-{plan['id']}")
    except SiteError as error:
        plan["stakes_error"] = str(error)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("site", help="site file (JSON) with the user's answers")
    ap.add_argument("--out", required=True, help="new, empty output folder")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("DEV_BUDGET_WORKERS") or 2),
                    help="plans drawn at the same time")
    ap.add_argument("--terrain-source", default="auto", help="source id from fetch_terrain.py --list")
    a = ap.parse_args(argv)
    try:
        s = make(a.site, a.out, max(1, a.workers), a.terrain_source)
    except (SiteError, fetch_terrain.TerrainError) as error:
        print(f"Error: {error}\n{getattr(error, 'next_step', '')}".rstrip(), file=sys.stderr)
        return 1
    print(f"\n{s['name']}: {s['area_ha']:.1f} ha, terrain {s['terrain']['native_cell_m']:g} m "
          f"({s['terrain']['name']}).")
    if s["sketch"]:
        print("SKETCH ONLY: valleys, ridges and possible keypoints. The terrain data are too coarse for rows.\n"
              + fetch_terrain.NEXT_STEP)
    for p in s["plans"]:
        star = "recommended" if p["id"] == s["recommended"] else ""
        print(f"  {p['title']:14} {p['rows']:4d} rows {p['length_m']:8.0f} m {p['trees']:6d} trees  "
              f"{'passed' if p['ok'] else 'DRAFT: ' + '; '.join(p['problems'])} {star}")
    if s["plans"]:
        print(s["recommendation"])
    print(f"Map: {Path(a.out).resolve() / 'result' / 'map.html'}")
    return 3 if s["sketch"] else 0 if s["recommended"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
