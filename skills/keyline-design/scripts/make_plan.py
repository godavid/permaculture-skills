#!/usr/bin/env python3
"""Draw and measure keyline plans from one site file, without expert decisions.

    bash run.sh make_plan site.json --out work/my-farm

The site file holds the user's answers (references/site-file.md). Every professional choice that
the user did not make is made here by a stated rule, and the reason is written into the result.
Any choice can be fixed under "expert" in the site file.

Exit codes: 0 = a plan is recommended, 2 = plans were drawn but none can be recommended, 3 = sketch
only (the terrain data are too coarse for rows), 1 = the input must be fixed.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading
import tomllib

import geopandas as gpd
import numpy as np
import pyogrio
import pyproj
import rasterio
from rasterio.crs import CRS
from rasterio.features import geometry_mask
from rasterio.warp import Resampling, calculate_default_transform, reproject
from scipy.ndimage import map_coordinates
import shapely
from shapely.ops import substring

import common as k
import fetch_terrain
import plan_report
from plan_version import planner_version

SCRIPTS = Path(__file__).absolute().parent
DEFAULTS = SCRIPTS.parent / "config" / "keyline-defaults.toml"
NOTE = "decisions.md"
MIN_VALLEY_M = 150.0      # shorter valleys are served by a neighbour's keyline
MAX_RISK = 0.10           # share of risky row length up to which long rows may be recommended
TOO_RISKY = 0.25          # above this share no plan is recommended
NEAR_LENGTH = 0.95        # comparable row length, within a family and between long and water
TRIAL_SKEW_PCT = 0.2      # experimental fall per metre away from a valley, in percent
LEVEL_PCT = 0.3           # a ripped line flatter than this is treated as level (inference, not a sourced limit)
MACHINES = {              # width and turning radius in metres when the user does not know them
    "silvopasture": (3.0, 6.0), "orchard": (2.5, 5.0), "alley": (6.0, 9.0), "subsoiling": (3.0, 6.0)}
HAND = (1.0, 2.0)         # no machine: a person with a two-wheel tractor
SPACING = {"silvopasture": 20.0, "orchard": 7.0, "alley": 24.0, "subsoiling": 6.0}
LAYOUTS = ("parallel", "water")    # fixed alleys by default; rows cut for the water only on request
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
             "tree_spacing_m", "row_setback_m", "rip_between_rows_m", "wind_from", "layout", "expert"}
    if not isinstance(site, dict) or set(site) - known:
        raise SiteError("Unknown field in the site file: " + ", ".join(sorted(set(site) - known))
                        if isinstance(site, dict) else "The site file must be a JSON object.")
    if not site.get("boundary"):
        raise SiteError('The site file needs "boundary": a GeoJSON, KML or GeoPackage outline of the land.')
    for field in ("boundary", "terrain"):
        if site.get(field) is not None and not isinstance(site[field], str):
            raise SiteError(f'"{field}" must be a file name.')
    use = site.get("use") or "silvopasture"
    if not isinstance(use, str) or use not in SPACING:
        raise SiteError(f'"use" must be one of: {", ".join(SPACING)}.')
    layout = site.get("layout", "parallel")
    if not isinstance(layout, str) or layout not in LAYOUTS:
        raise SiteError(f'"layout" must be one of: {", ".join(LAYOUTS)}.')
    why = [] if site.get("use") else ["Use was not given: planned as silvopasture (trees with grazing)."]
    setback = number(site, "row_setback_m", 0., 0, 100)
    machine = site.get("machine")
    if machine == "none":
        width, radius = HAND
        why.append(f"No machine: allow {width:g} m to pass on foot." if setback else
                   f"No machine: rows only need {width:g} m of clearance.")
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
        gap = max(2 * setback, 0.5 if use == "subsoiling" else 1.0)
        spacing = max(1, round(SPACING[use] / width)) * width + gap
        tol = 0.
        if setback:
            tol = row_tolerance(expert_choices(site.get("expert")).get("settings", {}).get(
                "metrics.row_spacing_tol_m",
                tomllib.loads(DEFAULTS.read_text(encoding="utf-8"))["metrics"]["row_spacing_tol_m"]["value"]))
        minimum = width + 2 * setback + tol
        if setback and spacing < minimum:
            spacing = minimum
            why.append(f"Row spacing was not given: {spacing:g} m, enough for one {width:g} m pass, "
                       f"both {setback:g} m setbacks and the {tol:g} m spacing tolerance.")
        else:
            why.append(f"Row spacing was not given: {spacing:g} m, a whole number of {width:g} m machine passes plus {gap:g} m.")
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
    wind = number(site, "wind_from", None, 0., 360.)
    name = "".join(c for c in str(site.get("name") or "My land") if c.isprintable()).strip()
    a = dict(name=name or "My land", use=use, layout=layout, width=width, radius=radius,
             spacing=spacing, trees=trees, between=between, wind_from=wind)
    if setback:
        a["row_setback_m"] = setback
        why.append(f"Leave {setback:g} m clear from each row centre. Allowing {width:g} m to pass "
                   f"requires at least {required_gap(a):g} m between centres. Check the route and turns separately.")
    return a, why


# --- terrain, boundary and what to avoid ----------------------------------------------------

def true_scale(crs, boundary):
    """Map metres per real metre at the site. Web Mercator is 1.5 at 48 degrees, a survey grid about 1."""
    point = boundary.centroid
    factors = pyproj.Proj(pyproj.CRS.from_user_input(crs)).get_factors(point.x, point.y)
    return factors.meridional_scale, factors.parallel_scale


def own_terrain(source, boundary, out):
    """Bring the user's own terrain model into data/dem.tif, in a metric projection that is true to scale."""
    with rasterio.open(source) as src:
        if src.crs is None:
            raise SiteError("The terrain file has no coordinate system. Export it again with one.")
        if src.count != 1:
            raise SiteError("The terrain file must have one band with heights, not an image.")
        unit = (src.units[0] or "").strip().lower()
        feet = "foot" in src.crs.to_wkt().lower() or "feet" in src.crs.to_wkt().lower()
        if unit not in ("", "m", "metre", "meter", "metres", "meters") or (not unit and feet):
            raise SiteError("The terrain heights are not clearly in metres (perhaps in feet). Convert them to metres and "
                            "save the file with the unit \"m\".")
        if src.dtypes[0] in ("uint8", "int8"):
            raise SiteError("The terrain file is a picture (8 bits per cell), not heights. Export the heights themselves.")
        z = (src.read(1).astype("float64") * src.scales[0] + src.offsets[0]).astype("float32")
        bad = ~np.isfinite(z) | (np.abs(z) > 9000) | (src.read_masks(1) == 0)
        # A gap that was saved as 0 without saying so: land does not jump to exactly 0.
        zero = (z == 0) & ~bad
        if zero.any() and (~bad & ~zero).any() and np.percentile(np.abs(z[~bad & ~zero]), 1) > 5:
            bad |= zero
        # Any other filler (-999, 8888): one repeated value, far from every other height.
        for _ in range(3):
            heights = np.unique(z[~bad])
            if len(heights) < 3:
                break
            for value, next_one in ((heights[0], heights[1]), (heights[-1], heights[-2])):
                if abs(value - next_one) > 20:
                    bad |= z == value
        z[bad] = fetch_terrain.NODATA
        point = boundary.centroid
        t = src.transform
        metric = src.crs.is_projected and src.crs.linear_units.lower() in ("metre", "meter")
        true = metric and all(abs(f - 1) < 0.003 for f in true_scale(src.crs, boundary))
        crs = src.crs if true else CRS.from_user_input(fetch_terrain.utm_crs(point.x, point.y))
        if true and t.b == t.d == 0 and t.a > 0 > t.e and abs(t.a + t.e) < 1e-6:
            cell, transform = float(t.a), t
        else:
            corners = [(t.a * c + t.b * r + t.c, t.d * c + t.e * r + t.f) for c in (0, src.width) for r in (0, src.height)]
            bounds = (min(x for x, _ in corners), min(y for _, y in corners),
                      max(x for x, _ in corners), max(y for _, y in corners))
            cell = None
            if metric:
                fx, fy = true_scale(src.crs, boundary)
                cell = math.sqrt(abs(t.a * t.e - t.b * t.d) / (fx * fy))
                cell = round(cell, 2) if cell >= 0.1 else cell
            guess, _, _ = calculate_default_transform(src.crs, crs, src.width, src.height, *bounds, resolution=cell)
            cell = cell or float(max(abs(guess.a), abs(guess.e)))
            left, bottom, right, top = rasterio.warp.transform_bounds(src.crs, crs, *bounds)
            transform = rasterio.transform.from_origin(left, top, cell, cell)
            warped = np.full((math.ceil((top - bottom) / cell), math.ceil((right - left) / cell)), fetch_terrain.NODATA, "float32")
            reproject(z, warped, src_transform=t, src_crs=src.crs, src_nodata=fetch_terrain.NODATA, dst_transform=transform,
                      dst_crs=crs, dst_nodata=fetch_terrain.NODATA, resampling=Resampling.bilinear)
            z = warped
    area = fetch_terrain.project(boundary, crs)
    inside = geometry_mask([area], z.shape, transform, invert=True)
    known = z[inside][z[inside] != fetch_terrain.NODATA]
    extent = shapely.box(*rasterio.transform.array_bounds(*z.shape, transform))
    covered = float(len(known) / max(1, inside.sum()) * area.intersection(extent).area / area.area)
    if covered < 0.05:
        raise SiteError("The terrain file does not cover the land. Check both files and their coordinate systems.")
    if covered < 0.995 and fetch_terrain.usable_for(cell) == "rows":
        raise SiteError(f"The terrain file has no heights for {1 - covered:.1%} of the land. Rows cannot be measured there. "
                        "Fill the gap with a better survey, or draw the outline without that part.")
    if fetch_terrain.usable_for(cell) == "rows" and np.ptp(known) > 0:
        steps = np.diff(np.unique(np.round(known, 3)))
        if np.median(steps) > 0.09 and len(known) > 500:
            raise SiteError(f"The heights are rounded to about {np.median(steps):.1f} m. Slopes of 1% cannot be measured on them. "
                            "Export the terrain again with centimetres (32-bit float).")
    with rasterio.open(out / "dem.tif", "w", driver="GTiff", count=1, width=z.shape[1], height=z.shape[0], dtype="float32",
                       crs=crs, transform=transform, nodata=fetch_terrain.NODATA, compress="deflate", tiled=True) as dst:
        dst.write(z, 1)
        dst.set_band_unit(1, "m")
    write_layer(out / "boundary.gpkg", "boundary", [area], crs)
    info = dict(source_id="own", name="Your own terrain model", native_cell_m=round(cell, 3), model="DTM",
                licence="your own data", attribution="", survey_date=None,
                usable_for=fetch_terrain.usable_for(cell),
                notes=["Assumed to be bare earth, without trees and buildings, with heights in metres."])
    (out / "terrain.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return info


def write_layer(path, layer, geometries, crs):
    gpd.GeoDataFrame({"id": [str(i + 1) for i in range(len(geometries))]},
                     geometry=[shapely.multipolygons([p for p in shapely.get_parts(g)]) for g in geometries],
                     crs=crs).to_file(path, layer=layer, driver="GPKG")


def avoid_layers(items, folder, out, crs, boundary):
    """Everything to avoid becomes polygons with the requested margin. Returns layers, told, not used."""
    if not isinstance(items, list):
        raise SiteError('"avoid" must be a list.')
    layers, told, unused = [], [], []
    for i, item in enumerate(items, 1):
        if (not isinstance(item, dict) or not isinstance(item.get("file"), str) or not item["file"]
                or set(item) - {"name", "file", "margin_m"}):
            raise SiteError('Each "avoid" item needs "file", and may have "name" and "margin_m".')
        path = folder / item["file"]
        name = str(item.get("name") or path.stem)
        margin = number(item, "margin_m", 0.0, 0, 500)
        shapes = []
        try:
            for layer, _ in pyogrio.list_layers(path):
                frame = pyogrio.read_dataframe(path, layer=layer, columns=[])
                if isinstance(frame, gpd.GeoDataFrame) and len(frame):
                    if frame.crs is None:
                        if np.abs(frame.total_bounds).max() > 180:
                            raise SiteError(f"{path.name} has no coordinate system. Export it again with one.")
                        frame = frame.set_crs(4326)
                    shapes.extend(shapely.force_2d(frame.to_crs(crs).geometry.dropna().values))
        except SiteError:
            raise
        except Exception as error:
            raise SiteError(f"Cannot read {path.name} ({type(error).__name__}).") from error
        shapes = [p for g in shapes for p in shapely.get_parts(g) if not p.is_empty]
        if not shapes:
            raise SiteError(f'"{name}": {path.name} has nothing drawn in it.')
        if not all(np.isfinite(p.bounds).all() for p in shapes) or shapely.union_all(shapes).distance(boundary) > 10_000:
            raise SiteError(f'"{name}" lies more than 10 km from the land. Its coordinates may be swapped or wrong.')
        rings = [p.geom_type == "LineString" and p.is_closed for p in shapes]
        # The line itself is kept as well: the area of a line that crosses itself can miss parts of it.
        shapes += [shapely.make_valid(shapely.Polygon(p)) for p, ring in zip(shapes, rings) if ring]
        if margin == 0 and any(d < 2 and not ring for d, ring in zip(shapely.get_dimensions(shapes), rings)):
            raise SiteError(f'"{name}" has lines or points: give it "margin_m", the distance to keep on each side.')
        area = shapely.make_valid(shapely.union_all(shapely.buffer(shapes, margin)))
        area = shapely.union_all([p for p in shapely.get_parts(area) if p.geom_type.endswith("Polygon")])
        if area.is_empty or not area.intersects(boundary):
            unused.append(f"{name} ({path.name}) does not touch the land, so it changed nothing. Is that right?")
            continue
        write_layer(out / "avoid.gpkg", f"avoid_{i}", [area], crs)
        layers.append(f"data/avoid.gpkg|avoid_{i}")
        told.append(f"{name}: kept clear" + (f" with {margin:g} m on each side" if margin else "")
                    + (". Its closed line was read as an area, so the inside stays clear too." if any(rings) else "."))
    return layers, told, unused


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
        defaults = DEFAULTS.read_bytes()
        self.defaults_sha256 = hashlib.sha256(defaults).hexdigest()
        self.config = tomllib.loads(defaults.decode("utf-8"))
        self.config["decisions"] = {}
        self.reasons = []
        self.warnings = []
        self.checked_stakes = {}
        self.reference_args = ()
        self.fixed = set()    # settings that the expert fixed
        # Plans are drawn on several threads. On macOS a process started while another thread is inside
        # GDAL can hang for ever in PROJ's fork handler, so only one of the two may happen at a time.
        self.gdal = threading.Lock()

    def set(self, key, value):
        section, _, name = key.partition(".")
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
        with self.gdal:
            process = subprocess.Popen(command, cwd=self.folder, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        with process:
            output = "".join(process.communicate())
        logs = self.folder / "logs"
        logs.mkdir(exist_ok=True)
        (logs / f"{log or script}.txt").write_text(output, encoding="utf-8")
        if process.returncode not in allowed:
            tail = "\n".join(output.strip().splitlines()[-6:])
            raise SiteError(f"The step {script} stopped (code {process.returncode}).\n{tail}")
        return process.returncode

    def layer(self, file, name):
        path = self.folder / file
        if not path.exists() or name not in [n for n, _ in pyogrio.list_layers(path)]:
            return gpd.GeoDataFrame({"id": []}, geometry=[], crs=self.config["project"]["crs"])
        return pyogrio.read_dataframe(path, layer=name)


# --- the professional choices, each with its rule -------------------------------------------

def landform_warnings(report):
    """Point to measured ground inside the usable area and uncertain catchment edges."""
    warnings = []
    area = report["warning_slope_workable_m2"]
    if area > 0:
        limit = report["config"]["landform.warning_slope_pct"]["value"]
        size = f"{area:,.0f} m²" if area >= 1 else "less than 1 m²"
        warnings.append(f"Outside the exclusions, {size} of the ground is steeper than {limit:g}%. "
                        "Check slope stability and machine access on site before working there. "
                        "This is the ground slope, not the slope along a row.")
    segments = report["catchments"]["possible_inflow_segments"]
    if segments:
        warnings.append("Check for runoff entering the catchments of valley segments "
                        + ", ".join(segments) + ". Find each valley_id in the catchments layer of base/landform.gpkg. "
                        "The model stops flow at the grid edge and gaps in the survey. "
                        "Higher ground there may feed these catchments. Check after heavy rain.")
    return warnings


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


def keypoint_evidence(project, points, chosen):
    """Step 03 compares only the first profile break with the contour estimate in its valley."""
    first = {p.valley_id: p for p in points.itertuples() if p.type_name == "A" and p.rank == 1}
    contour = {p.valley_id: p for p in points.itertuples() if p.type_name == "B"}
    for p in points[points.id.isin(chosen)].itertuples():
        a, b = first.get(p.valley_id), contour.get(p.valley_id)
        if a and b and p.id in (a.id, b.id) and p.strength in ("strong", "weak"):
            note = (f"The valley profile ({a.id}) and contour spacing ({b.id}) differ by "
                    f"{abs(a.z_m - b.z_m):.2f} m in elevation.")
            if p.strength == "strong":
                project.reasons.append(note)
            else:
                project.warnings.append(f"{note} Check the break in slope at {p.id} on site.")
        else:
            project.warnings.append(f"{p.id} has no direct comparison between the valley profile and contour spacing. "
                                    "Check the break in slope on site.")
        if p.confluence:
            project.warnings.append(f"{p.id} is near a confluence. Check where the two flows meet before staking.")


def window_evidence(project, report):
    """Compare automatic choices by station on the same valley. Ranks can change."""
    chosen = project.config["decisions"].get("keypoints", {}).get("value", [])
    for valley in report["valleys"]:
        point = next((a for a in valley.get("A", []) if a["id"] in chosen), None)
        if not point or "A_windows" not in valley:
            continue
        label = point["id"]
        if valley["A_windows"] is None:
            project.warnings.append(f"{label}: missing heights inside the profile. "
                                    "Check the break on site. We could not compare window lengths.")
            continue
        window = project.config["keypoint"]["gradient_window_m"]["value"]
        remarks = []
        check = False
        for trial in valley["A_windows"]:
            if trial["s_m"] is None:
                position = "no usable break"
                check = True
            else:
                shift = trial["s_m"] - point["s_m"]
                if abs(shift) > window:
                    check = True
                position = (f"{abs(shift):.2f} m {'downstream' if shift > 0 else 'upstream'}"
                            if shift else "the same position")
            remarks.append(f"{trial['window_m']:g} m gives {position}")
        text = (f"{label}: the plan measures {window:g} m on each side. For the first usable break on "
                "the same valley line, " + " and ".join(remarks) + ".")
        if check:
            project.warnings.append(text + " Check the break on site.")
        else:
            project.reasons.append(text)


def steep_break_evidence(project, points):
    """Point to chosen breaks whose valley floor above is steeper than the site's warning slope.

    A hint for the field, not a judgement: it changes neither the choice nor the order.
    """
    chosen = project.config["decisions"].get("keypoints", {}).get("value", [])
    limit = project.config["landform"]["warning_slope_pct"]["value"]
    for p in points[points.id.isin(chosen)].itertuples():
        above = p.gradient_above_pct
        if not above > limit:    # NaN: the slope window did not fit
            continue
        # Enough decimals that the printed slope is above the limit too.
        digits = next((d for d in range(1, 9) if float(f"{above:.{d}f}") > limit), 9)
        project.warnings.append(
            f"{p.id}: this break lies on unusually steep ground. The valley floor falls {above:.{digits}f}% "
            f"above it, more than the {limit:g}% warning slope, and {p.gradient_below_pct:.1f}% below it. "
            "Look at it in the field before you use it. This is a hint, not a sign that the point is wrong.")


def choose_keypoints(project, expert, profiles=()):
    points = project.layer("base/keypoint.gpkg", "keypoint_candidates")
    valleys = project.layer("base/landform.gpkg", "valley_main_lines")
    if "keypoints" in expert:
        chosen = list(expert["keypoints"])
        project.reasons.append("Keypoints set by the expert: " + ", ".join(chosen) + ".")
    else:
        chosen = []
        by_valley = {v["valley_id"]: v for v in profiles}
        areas = []
        for valley in valleys.sort_values("catchment_m2", ascending=False).itertuples():
            mine = points[(points.valley_id == valley.id) & (points.type_name == "A")]
            good = mine[(mine.significant == 1) & (mine.at_mouth == 0) & (mine.on_workable_area == 1)]
            profile = by_valley.get(valley.id, {})
            if good.empty and profile.get("A_window_limit"):
                project.reasons.append(f"{valley.id}: {profile['A_window_limit']}. No profile keypoint was chosen.")
            elif valley.length_m < MIN_VALLEY_M:
                project.reasons.append(f"{valley.id}: the {valley.length_m:g} m valley line is below the "
                                       f"{MIN_VALLEY_M:g} m minimum for its own keyline.")
            elif good.empty:
                project.reasons.append(f"{valley.id}: no clear flattening on workable ground, so no keypoint.")
            else:
                p = good.sort_values("rank").iloc[0]
                chosen.append(p.id)
                project.reasons.append(
                    f"{valley.id}: keypoint {p.id} at {p.z_m:.1f} m. It is the first place below the valley head "
                    f"where the valley floor clearly flattens, from {p.gradient_above_pct:.1f}% to "
                    f"{p.gradient_below_pct:.1f}%.")
                area = next((a.get("contributing_area_m2") for a in profile.get("A", []) if a["id"] == p.id), None)
                if area is not None and math.isfinite(area) and area > 0:
                    size = f"{area:,.0f} m²" if area >= 1 else "less than 1 m²"
                    ha = f"{area / 1e4:,.2f} ha" if area >= 100 else "less than 0.01 ha"
                    areas.append(f"{size} ({ha}) at {p.id}")
        if areas:
            project.reasons.append("The modelled area draining to the keypoint cell is " + ", ".join(areas) + ". "
                                   "It includes the cell itself and can extend beyond the property. "
                                   "Survey edges and gaps can cut off upstream land.")
    if chosen:
        project.decide("keypoints", chosen)
        keypoint_evidence(project, points, chosen)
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
        "valley_shape": "The keyline on the map ends where its own valley ends.",
        "shared": "The keyline on the map runs on across the neighbouring valleys at the same height."}.get(length))
    lines = project.layer("base/guidelines.gpkg", "start_lines")
    if lines.empty:
        raise SiteError("No starting line was found. Check the keypoints and the boundary.")
    lines = lines[(lines.type_name != "keyline") | (lines.variant == length)]
    keys = lines[lines.type_name == "keyline"]
    use = keys if len(keys) else lines
    # The keypoint can still seed a bundle even when its contour closes on itself.
    # A single unusable automatic guide would prevent staking every other guide.
    fixed = set(expert.get("keypoints", []))
    manual = expert.get("guideline_directions", {})
    proposed, unfit, closed = {}, {}, []
    for r in use.itertuples():
        if r.source_id in fixed or r.id in manual or k.simple_open_line(r.geometry):
            proposed[r.id] = r.proposed_direction
        else:
            unfit[r.id] = r.proposed_direction
            if isinstance(r.geometry, shapely.LineString) and r.geometry.is_closed:
                closed.append(r.id)
    proposed.update(manual)
    if unfit:
        names = ", ".join(unfit)
        if proposed:
            message = f"Skipped {names} for stake-out. Each guide needs a single open line without self-intersections."
        else:
            # A below-ridge line does not go through the selected point. Do not substitute
            # unrelated contours for a keyline. Step 09 will refuse these lines.
            proposed = unfit
            message = f"None of the selected guides can be staked. The map shows {names} for orientation only."
        if closed:
            message += f" Closed loop at {', '.join(closed)}. Stake-out needs two distinct ends."
        project.reasons.append(message)
        project.warnings.append(message)
    if not proposed:
        raise SiteError("No starting line was found. Check the keypoints and the boundary.")
    project.decide("guideline_directions", proposed,
                   "Row groups start from contours through the chosen points, then from additional contours. "
                   "A skew tilts the surface used to draw these contours. We measure each finished row "
                   "on the original terrain to check the direction of the water."
                   + (" The lines are straightened (bundle.straightness_m), so they leave the level line in places and "
                      "fall more steeply there." if project.config["bundle"]["straightness_m"]["value"] else ""))


# --- the plans ------------------------------------------------------------------------------

RUN_THROUGH = dict(bundle__water_rule_flag_only=True, bundle__separate_tree_row_and_rip=True)
CUT_FOR_WATER = dict(bundle__water_rule_flag_only=False, bundle__separate_tree_row_and_rip=False)
FAMILIES = {
    "long": ("Parallel rows", "In each group every row is a copy of one guideline at the target spacing. Rows run through, "
             "whatever the water does, unless an expert setting cuts them. The red stretches are too steep or lead water towards a valley: do not rip there."),
    "water": ("Water first", "Rows are cut where a ripped line would run too steeply or lead water into a valley. "
              "More and shorter rows, more turning."),
    "wide": ("Wider alleys", "Rows drawn by the same rules, with one more machine pass between them. "
             "Fewer trees, less work in the rows."),
    "unfitted": ("Without local fitting", "Water first using the same sloping guides without local repairs "
                 "to the rows and headlands. Compare the keypoints that still have rows."),
    "gap": ("Minimum gap", "The lower end of the target spacing also applies between groups, including row tips. "
            "Wider gaps and open ground can remain."),
}
FIT = ["--local", "--rim-offset-shift", "--new-turn-area"]
TIGHT = dict(bundle__curve_base_m=2.0, bundle__curve_margin_m=2.0)
SMOOTH = dict(bundle__curve_base_m=2.0, bundle__curve_margin_m=4.0, bundle__smoothing_sigma_m=10.0)
ROUND = dict(bundle__curve_base_m=2.0, bundle__curve_margin_m=8.0, bundle__smoothing_sigma_m=15.0)
STYLES = {"": (TIGHT, []), "fitted": (TIGHT, FIT), "smooth": (SMOOTH, []), "smooth-fitted": (SMOOTH, FIT),
          "round": (ROUND, []), "round-fitted": (ROUND, FIT)}


def parallel(a):
    return a.get("layout", LAYOUTS[0]) == "parallel"


def required_gap(a):
    return a["width"] + 2 * a.get("row_setback_m", 0.)


def row_tolerance(tolerance):
    """`metrics.row_spacing_tol_m`, when it can be used."""
    if (isinstance(tolerance, bool) or not isinstance(tolerance, (float, int))
            or not math.isfinite(tolerance) or tolerance < 0):
        raise SiteError("metrics.row_spacing_tol_m must be a finite, non-negative number.")
    return tolerance


def bundle_gap(a, spacing, tolerance):
    """Cap the preference, never the room needed by the machine and the rows.

    Parallel rows keep the target between groups too, so that no alley is narrower than the others.
    """
    tolerance = row_tolerance(tolerance)
    preferred = spacing if parallel(a) else max(a["width"] + 0.5, spacing / 2)
    # The drawer rejects impossible spacings per plan. The wider plan may still fit.
    return max(required_gap(a), min(preferred, spacing - tolerance))


def plan_settings(project, a, rule, style, spacing):
    """Everything in which one plan differs from the project's configuration."""
    tolerance = project.config["metrics"]["row_spacing_tol_m"]["value"]
    changes = {"bundle__wedge_min_spacing_m": bundle_gap(a, spacing, tolerance), **rule, **STYLES[style][0]}
    changes = {k: v for k, v in changes.items() if k.replace("__", ".") not in project.fixed}
    return changes


def draw(project, a, family, rule, style):
    spacing = a["spacing"] + (a["width"] if family == "wide" else 0)
    settings = plan_settings(project, a, rule, style, spacing)
    # Step 04 must still match the base project at precheck. The option then redraws its guides.
    skew = settings.pop("guidelines__skew_pct", None)
    name = family + (f"-{style}" if style else "") + ("-graded" if skew is not None else "")
    retry = family == "water" and "block__max_offset_shift_m" in rule
    if retry:
        name += "-single" if rule["block__max_offset_shift_m"] == spacing else "-narrow"
    config = project.write(f"config/{name}.toml", **settings)
    command = ["--target", f"plans/{name}", "--tree-spacing", a["trees"], *STYLES[style][1]]
    if retry:
        command.append("--trim-end-bends")
    if skew is not None:
        command += ["--skew", skew]
    if spacing != a["spacing"]:    # the guidelines were checked with the project's own spacing
        command += ["--row-spacing", spacing]
    if a["between"]:
        command += ["--pass-spacing", a["between"], "--pass-curve-cut", "--pass-smoothing"]
        if a.get("row_setback_m"):
            command += ["--pass-row-setback", a["row_setback_m"]]
    try:
        project.run("draw_variant", *command, allowed=(0, 2), config=config, log=f"plan-{name}")
        measurement = (project.folder / f"plans/{name}/summary.json").read_bytes()
        s = json.loads(measurement.decode("utf-8"))
    except (SiteError, OSError):
        log = (project.folder / "logs" / f"plan-{name}.txt").read_text(encoding="utf-8").strip().splitlines()
        return dict(id=name, family=family, ok=False, skew_pct=skew if skew is not None else k.value(project.config, "guidelines.skew_pct"),
                    error=log[-1] if log else "the drawing step gave no result")
    with project.gdal:
        rows = project.layer(f"plans/{name}/pattern.gpkg", "rows")
        water = water_check(project, f"plans/{name}")
    names = ["pattern.gpkg"] + (["passes.gpkg"] if s["passes"] else [])
    checks = {f: s["file_sha256"][f] for f in names}
    checks["summary.json"] = hashlib.sha256(measurement).hexdigest()
    # Step 07 writes metrics.gpkg with the collect points that the map shows.
    for f in ["guidelines.gpkg", "metrics.gpkg"] + (["no-rip.gpkg"] if water["risk_share"] else []):
        checks[f] = hashlib.sha256((project.folder / "plans" / name / f).read_bytes()).hexdigest()
    trimmed = (s.get("local") or {}).get("trimming", [])
    return dict(id=name, family=family, style=style, rule=rule, title=FAMILIES[family][0], about=FAMILIES[family][1], ok=bool(s["geometry_ok"]),
                approach_trim_m=sum(t["length_m"] for t in trimmed if t.get("reason") == "headland"),
                gradient_trim_m=sum(t["length_m"] for t in trimmed
                                    if t.get("reason") in ("gradient_p90", "gradient_max")),
                config=config, rows=s["row_count"], length_m=s["row_length_m"], trees=s["tree_count"], file_sha256=checks,
                spacing_m=spacing, skew_pct=s["adjustment"]["guidelines.skew_pct"],
                tree_spacing_m=a["trees"], longest_m=float(rows.length.max()),
                median_m=float(rows.length.median()), min_radius_m=min_radius(s["curve"]),
                clearance_m=s["min_side_offset_m"], covered=s["coverage_share"]["row_strip_ratio"],
                turning=s["coverage_share"]["headland_ratio"],
                **water,
                passes_m=(s["passes"] or {}).get("length_m"), problems=problems(s, project.folder / "plans" / name))


def min_radius(curve):
    """The smallest curve radius of a plan. Straight rows have none: null in the summary."""
    return min((c["min_radius_m"] for c in curve if c["min_radius_m"] is not None), default=math.inf)


def failed_step(folder, report, row_id):
    """Show one failed row when the drawing's diagnostic report is available."""
    fallback = f"See {report} for the failed check"
    if folder is None:
        return fallback
    try:
        data = json.loads((folder / report).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return fallback
    for row in data.get("rows", []):
        if row.get("passed") or row.get("accepted") or not row.get(row_id):
            continue
        for reason in row.get("reasons", []):
            if reason == "short row":  # information only in step 07
                continue
            why = k.REASONS.get(reason, reason.replace("_", " "))
            return f"Row {row[row_id]} failed because {why} (see {report})"
    return fallback


def problems(s, folder=None):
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
    if not s["geometry_ok"]:
        steps = []
        for end in (s.get("local") or {}).get("new_ends", []):
            if end.get("turn_area_ok") is False:
                steps.append(f"Row {end['row_id']} has no complete headland at a new end")
                break
        if s.get("bundle_code"):
            steps.append(failed_step(folder, "report/05-bundles.json", "id"))
        if s.get("metrics_code"):
            steps.append(failed_step(folder, "report/07-measure.json", "row_id"))
        # Extra detail must not change the number of problems used to rank drafts.
        if steps and found:
            found[-1] += ". " + ". ".join(steps)
        elif not found:
            found.append(". ".join(steps) or "a geometry check failed (see summary.json)")
    return found


def measure(project, lines):
    """Slope and water direction along lines, in short pieces over their whole length.

    The step 07 metrics leave out half a window at each end. Here the window shrinks there instead,
    because the end of a row, near the edge, is often its steepest part.
    """
    value = {k: v["value"] for k, v in project.config["metrics"].items()}
    half, step = value["window_m"] / 2, max(2.0, value["sampling_step_m"])
    grids = []
    for name in ("work-dem", "valley-distance"):
        with rasterio.open(project.folder / "raster" / f"{name}.tif") as src:
            grids.append((src.read(1, masked=True).astype(float).filled(np.nan), ~src.transform))

    def read(grid, at):
        (z, t), (x, y) = grid, shapely.get_coordinates(at).T
        col, row = t.a * x + t.b * y + t.c, t.d * x + t.e * y + t.f
        return map_coordinates(z, [row - 0.5, col - 0.5], order=1, mode="nearest")

    rows = []
    for line in lines:
        cuts = np.linspace(0, line.length, max(1, round(line.length / step)) + 1)
        middle = (cuts[:-1] + cuts[1:]) / 2
        a, b = np.maximum(middle - half, 0), np.minimum(middle + half, line.length)
        ends = [shapely.line_interpolate_point(line, x) for x in (a, b)]
        rise = read(grids[0], ends[1]) - read(grids[0], ends[0])
        away = read(grids[1], ends[1]) - read(grids[1], ends[0])
        slope = np.abs(rise) / (b - a) * 100
        inward = (rise * away > 0) & (np.abs(away) >= value["direction_min_dist_change_m"]) & (slope > value["deadband_percent"])
        rows.extend(zip([substring(line, u, v) for u, v in zip(cuts[:-1], cuts[1:])], slope, inward))
    pieces = gpd.GeoDataFrame({"slope_pct": [r[1] for r in rows], "to_valley": [bool(r[2]) for r in rows]},
                              geometry=[r[0] for r in rows], crs=project.config["project"]["crs"])
    pieces["steep"] = ~(pieces.slope_pct <= value["p90_max_pct"])    # an unknown slope counts as steep
    pieces["to_valley"] &= pieces.slope_pct > LEVEL_PCT
    pieces["risky"] = pieces.steep | pieces.to_valley
    return pieces


def water_check(project, folder):
    """The same measure for every plan, also for those whose rows were cut for the water."""
    lines = list(project.layer(f"{folder}/pattern.gpkg", "rows").geometry)
    passes = project.layer(f"{folder}/passes.gpkg", "passes")
    lines += list(shapely.get_parts(passes.geometry.values)) if len(passes) else []
    pieces = measure(project, lines)
    length = pieces.geometry.length
    red = shapely.line_merge(shapely.union_all(pieces.geometry.values[pieces.risky]))
    red = [g for g in shapely.get_parts(red) if g.geom_type == "LineString" and g.length > 0]
    file = project.folder / folder / "no-rip.gpkg"
    if red:
        frame = gpd.GeoDataFrame({"id": [str(i) for i in range(1, len(red) + 1)]}, geometry=red, crs=pieces.crs)
        frame.to_file(file, layer="do_not_rip", driver="GPKG")
        areas = shapely.get_parts(shapely.union_all(shapely.buffer(red, 0.5)))
        gpd.GeoDataFrame({"id": [str(i) for i in range(1, len(areas) + 1)]}, geometry=list(areas), crs=pieces.crs).to_file(
            file, layer="do_not_rip_area", driver="GPKG")
    return dict(measured_m=float(length.sum()), steep_m=float(length[pieces.steep].sum()),
                to_valley_m=float(length[pieces.to_valley].sum()), risk_share=float(length[pieces.risky].sum() / length.sum()))


def layout_checks(project, plan):
    """Measure the retained rows together, including gaps across bundle boundaries."""
    pattern = f"plans/{plan['id']}/pattern.gpkg"
    rows = project.layer(pattern, "rows")
    guides = project.layer(pattern, "guideline_lines")
    excluded = project.layer("base/landform.gpkg", "excluded_areas")
    spacing = plan["spacing_m"]
    tolerance = project.config["metrics"]["row_spacing_tol_m"]["value"]
    lines = list(rows.geometry)
    distances = k.minimal_dists(lines, 2 * spacing)
    gaps = k.row_spacing_points(lines, spacing, obstacle=excluded.geometry.union_all() if len(excluded) else None)
    checks = [k.row_spacing_row(d, spacing, tolerance) for d in gaps]
    lengths = rows.geometry.length

    def share(key):
        return float(np.average([c[key] for c in checks], weights=lengths))

    selected = [p for name in ("keypoints", "guide_points")
                for p in project.config["decisions"].get(name, {}).get("value", [])]
    sources = rows.block_id.map(guides.set_index("id").source)
    used = [p for p in selected if (sources == f"keyline {p}").any()]
    return dict(tolerance_m=tolerance, closest_m=min((float(d) for d in distances if math.isfinite(d)), default=None),
                on_target_share=share("good_ratio"), unmeasured_share=share("unmeasured_ratio"),
                too_close_share=share("tight_ratio"), too_wide_share=share("wide_ratio"),
                from_guides_m=float(lengths[sources.isin([f"keyline {p}" for p in used])].sum()),
                used_points=used, unused_points=[p for p in selected if p not in used])


def draw_all(project, a, workers):
    """Try smoother styles where none passed. Only the water layout also cuts rows and tests a sloping guide."""
    (project.folder / "config").mkdir(exist_ok=True)
    (project.folder / "plans").mkdir(exist_ok=True)
    results = []
    initial_rules = {"long": RUN_THROUGH} if parallel(a) else {"long": RUN_THROUGH, "water": CUT_FOR_WATER}

    def family_round(rules):
        for styles in (("", "fitted"), ("smooth", "smooth-fitted"), ("round", "round-fitted")):
            missing = [f for f in rules if not any(r["ok"] for r in results if r["family"] == f)]
            jobs = [pool.submit(draw, project, a, f, rules[f], s) for f in missing for s in styles]
            results.extend(j.result() for j in jobs)

    with ThreadPoolExecutor(workers) as pool:
        if a.get("row_setback_m") and k.value(project.config, "bundle.wedge_min_spacing_m") > (
                a["spacing"] - k.value(project.config, "metrics.row_spacing_tol_m") + 1e-9):
            reason = "The target minus tolerance cannot fit the minimum spacing between protected rows."
            results.extend(dict(id=f, family=f, ok=False, error=reason, skip_reason=reason) for f in initial_rules)
        else:
            family_round(initial_rules)
        initial = best(results)
        leader = recommend(initial)[0]
        # When only the wider spacing fits, there may be no earlier drawing to copy.
        fixed_flag = ("bundle.water_rule_flag_only" in project.fixed
                      and k.value(project.config, "bundle.water_rule_flag_only"))
        fallback = RUN_THROUGH if parallel(a) or fixed_flag else CUT_FOR_WATER
        family_round({"wide": next((r["rule"] for r in results if r["id"] == leader), fallback)})
        if not initial:
            base_name = FAMILIES["long" if parallel(a) or fixed_flag else "water"][0]
            about = (f"{base_name} with one more machine pass between the rows; nothing could be drawn "
                     "at the target spacing. Fewer trees, less work in the rows.")
            for r in results:
                if r["family"] == "wide" and "about" in r:
                    r["about"] = about
    water = next((r for r in initial if r["family"] == "water"), None)
    if (water and (not water["ok"] or water["risk_share"] > 0) and "guidelines.skew_pct" not in project.fixed
            and k.value(project.config, "guidelines.skew_pct") == 0
            and all(k.value(project.config, key) >= TRIAL_SKEW_PCT for key in (
                "guidelines.skew_margin_max_pct", "metrics.p90_max_pct", "metrics.max_max_pct"))):
        rule = dict(CUT_FOR_WATER, guidelines__skew_pct=TRIAL_SKEW_PCT)
        trial = draw(project, a, "water", rule, water["style"])
        results.append(trial)
        # A longer trial must not push a safer drawing below the length cutoff.
        if trial["ok"] and water["ok"] and trial["risk_share"] > water["risk_share"]:
            trial["skip_reason"] = f"{trial['id']} would increase the share of risky length compared with {water['id']}."
        project.reasons.append(
            f"For {trial['id']} we tried a drop of {TRIAL_SKEW_PCT:g} m for every 100 m farther from a valley. "
            "This is an experiment on the guide surface. The slope along an actual row can differ."
            + (" The trial produced no drawing." if not trial.get("rows") else "")
            + (" " + trial["skip_reason"] if "skip_reason" in trial else ""))
        # A graded drawing can meet the water limit but miss a turn or a headland.
        # Only try narrower groups when no standard layout can be recommended.
        if (not trial["ok"] and trial.get("rows") and trial["risk_share"] <= TOO_RISKY
                and not any(r["ok"] and r["risk_share"] <= TOO_RISKY for r in results)
                and "block.max_offset_shift_m" not in project.fixed
                and k.value(project.config, "bundle.no_headland_beside_foreign_row")
                and k.value(project.config, "pattern.headland_multiplier") > 0
                and k.value(project.config, "block.max_offset_shift_m") > 2 * a["spacing"]):
            style = water["style"]
            if not style.endswith("fitted"):
                style = f"{style}-fitted" if style else "fitted"
            project.reasons.append(
                f"{trial['id']} met the water limit but failed a row check. No layout passed both checks. "
                "We tried narrower groups and local repairs, including trimming a tight end bend if the "
                "full headland still fits. The grade and machine limits stayed the same.")
            passed = None
            for limit in (2 * a["spacing"], a["spacing"]):
                narrow = draw(project, a, "water", dict(rule, block__max_offset_shift_m=limit), style)
                if not narrow.get("rows"):
                    narrow["skip_reason"] = "The narrower groups produced no drawing."
                elif not narrow["ok"] or not math.isfinite(narrow["risk_share"]) or narrow["risk_share"] > TOO_RISKY:
                    narrow["skip_reason"] = "The narrower groups did not pass both the row checks and the water limit."
                elif passed and narrow["risk_share"] > passed["risk_share"]:
                    narrow["skip_reason"] = f"The risky share would increase compared with {passed['id']}."
                else:
                    passed = narrow
                results.append(narrow)
                project.reasons.append(f"For {narrow['id']} we limited offsets to {limit:g} m on each side."
                                       + (" " + narrow["skip_reason"] if "skip_reason" in narrow else ""))
    return results


def gap_trial(project, a, water):
    """Try one narrower set of parallel rows when the Water first layout misses the requested gap."""
    if not water or not water["ok"] or "bundle.wedge_min_spacing_m" in project.fixed:
        return None
    layout = water["layout"]
    minimum = a["spacing"] - layout["tolerance_m"]
    if layout["closest_m"] is None or layout["closest_m"] >= minimum or minimum < a["width"]:
        return None
    # Give a new contour a chance after one offset on either side. Include shorter
    # guides in the first pass without changing the minimum length of a finished row.
    rule = dict(water["rule"], bundle__wedge_min_spacing_m=minimum,
                block__max_offset_shift_m=min(a["spacing"], float(k.value(project.config, "block.max_offset_shift_m"))),
                bundle__long_row_m=min(float(k.value(project.config, "bundle.long_row_m")),
                                       2 * float(k.value(project.config, "pattern.min_row_length_m"))))
    for key in ("block__max_offset_shift_m", "bundle__long_row_m"):
        if key.replace("__", ".") in project.fixed:
            rule[key] = float(k.value(project.config, key.replace("__", ".")))
    trial = draw(project, a, "gap", rule, water["style"])
    shortfall = minimum - layout["closest_m"]
    amount = "less than 1 cm" if shortfall < .01 else f"about {shortfall:.2f} m"
    project.reasons.append(f"The closest pair in Water first missed the minimum by {amount}. "
                           f"We also tried keeping at least {minimum:g} m between all rows. "
                           f"The offset limit was {rule['block__max_offset_shift_m']:g} m and the long-row "
                           f"threshold was {rule['bundle__long_row_m']:g} m.")
    if not trial["ok"]:
        trial["skip_reason"] = "The minimum gap trial did not produce a drawing that passed the row checks."
    elif trial["rows"] < 2:
        trial["skip_reason"] = "Too few rows to compare spacing in the minimum gap trial."
    else:
        trial["layout"] = layout_checks(project, trial)
        actual = trial["layout"]["closest_m"]
        if actual is not None and (not math.isfinite(actual) or actual < minimum):
            trial["skip_reason"] = "The finished rows in the minimum gap trial still come too close."
        elif not math.isfinite(trial["risk_share"]) or trial["risk_share"] > TOO_RISKY:
            trial["skip_reason"] = f"The minimum gap trial exceeded {TOO_RISKY:.0%} risky length."
    return trial


def unfitted_trial(project, a, results, water):
    """Local repairs that won on level guides can lose after the guides are tilted."""
    if (not water or not water["ok"] or not water["style"].endswith("fitted")
            or water["rule"].get("guidelines__skew_pct") != TRIAL_SKEW_PCT
            or "block__max_offset_shift_m" in water["rule"] or "guidelines.skew_pct" in project.fixed):
        return None
    style = water["style"].removesuffix("fitted").removesuffix("-")
    # Try one extra drawing only for a close pair that already passed at the same smoothing.
    lengths = {p["style"]: p["length_m"] for p in results if p["family"] == "water" and p["ok"]
               and p["rule"] == CUT_FOR_WATER and p["risk_share"] <= TOO_RISKY
               and p["style"] in (style, water["style"])}
    if len(lengths) != 2 or min(lengths.values()) < NEAR_LENGTH * max(lengths.values()):
        return None
    trial = draw(project, a, "unfitted", water["rule"], style)
    project.reasons.append(f"Both level drawings passed at comparable lengths. We also tried {trial['id']} "
                           "with the same grade but without local repairs.")
    if not trial["ok"]:
        trial["skip_reason"] = "The drawing without local repairs failed the row checks."
    elif not (water["length_m"] <= trial["length_m"] < math.inf
              and 0 <= trial["risk_share"] <= min(water["risk_share"], TOO_RISKY)
              and (trial["length_m"] > water["length_m"] or trial["risk_share"] < water["risk_share"])):
        trial["skip_reason"] = "Removing local repairs did not improve length or risk while keeping the other."
    else:
        old = water["layout"]
        new = trial["layout"] = layout_checks(project, trial)
        minimum = a["spacing"] - old["tolerance_m"]
        if old["closest_m"] is not None:
            minimum = min(minimum, old["closest_m"])
        fewer_trees = a["use"] != "subsoiling" and trial["trees"] < water["trees"]
        if ((new["closest_m"] is not None and not minimum - 1e-6 <= new["closest_m"] < math.inf)
                or not new["on_target_share"] >= old["on_target_share"] or fewer_trees):
            trial["skip_reason"] = "Removing local repairs would give up spacing or tree sites."
        else:
            lost = sorted(set(old["used_points"]) - set(new["used_points"]))
            trial["lost_points"] = lost
            if lost:
                trial["title"] += " (no rows from " + ", ".join(lost) + ")"
                trial["about"] += " It loses all rows from " + ", ".join(lost) + ". Check those points before use."
    return trial


def risk_text(share):
    """Do not round away a short stretch or the side of the recommendation limit."""
    text = f"{share:.1%}"
    if share > 0 and text == "0.0%":
        return "under 0.1%"
    if share != TOO_RISKY and text == f"{TOO_RISKY:.1%}":
        return f"{'over' if share > TOO_RISKY else 'under'} {TOO_RISKY:.0%}"
    return text


def best(results, reasons=None):
    """Keep one drawing per family, checking geometry and the risk limit before comparing lengths."""
    chosen = []
    if reasons is not None:
        reasons.append("For each layout we compare drawings that pass geometry. Where possible we limit risky "
                       f"length to {TOO_RISKY:.0%}. Among drawings with at least {NEAR_LENGTH:.0%} of the longest "
                       "remaining total row length we prefer lower risk, then more length. If none passes geometry "
                       "we show the draft with the fewest problems, then the longest. Names break ties.")
    for family in FAMILIES:
        mine = [r for r in results if r["family"] == family and r.get("rows") and not r.get("skip_reason")
                and math.isfinite(r["length_m"]) and math.isfinite(r["risk_share"])]
        if not mine:
            continue
        passing = [r for r in mine if r["ok"]]
        if not passing:
            chosen.append(min(mine, key=lambda r: (len(r["problems"]), -r["length_m"], r["id"])))
            continue
        eligible = [r for r in passing if r["risk_share"] <= TOO_RISKY] or passing
        cutoff = NEAR_LENGTH * max(r["length_m"] for r in eligible)
        pick = min((r for r in eligible if r["length_m"] >= cutoff),
                   key=lambda r: (r["risk_share"], -r["length_m"], r["id"]))
        chosen.append(pick)
        longest = max(passing, key=lambda r: (r["length_m"], r["risk_share"], r["id"]))
        if reasons is not None and pick["risk_share"] < longest["risk_share"]:
            why = (f"exceeds the {TOO_RISKY:.0%} risk limit" if longest["risk_share"] > TOO_RISKY >= pick["risk_share"]
                   else f"has higher risk at comparable length (at least {NEAR_LENGTH:.0%})")
            reasons.append(f"Kept {pick['id']} ({pick['length_m']:,.0f} m, {risk_text(pick['risk_share'])} risky). "
                           f"{longest['id']} ({longest['length_m']:,.0f} m, {risk_text(longest['risk_share'])} risky) {why}.")
    return chosen


def attempts(results, plans):
    """Only the measurements needed to compare drawings, without paths or failure logs."""
    kept = {p["id"] for p in plans}

    def finite(value):
        return value if value is not None and math.isfinite(value) else None

    def why(r):
        # A failed drawing can include arbitrary file paths in its log. Only
        # transfer known approach limits, even if the last piece was rejected.
        error = r.get("error") or ""
        if error.startswith("No tree row is left after the local repair. Approach checks failed: "):
            limits = [name for name in ("gradient_p90", "gradient_max") if name in error]
            if limits:
                return ("No row remained after fitting. At least one piece failed the gradient check: "
                        + ", ".join(limits) + ".")
        return r.get("skip_reason")

    return [dict(id=r["id"], family=r["family"], success=bool(r.get("rows")), skew_pct=finite(r.get("skew_pct")),
                 geometry_ok=r["ok"] if r.get("rows") else None, length_m=finite(r.get("length_m")),
                 risk_share=finite(r.get("risk_share")), kept=r["id"] in kept,
                 skip_reason=why(r)) for r in results]


def recommend(plans):
    """Long rows only where the water allows them; otherwise the rows that were cut for the water."""
    passing = {p["family"]: p for p in plans if p["ok"]}
    if not passing:
        return None, "No plan passed the row checks. Treat all of them as drafts and look at the listed problems."
    extra = passing.pop("unfitted", None) if "water" in passing else None
    if extra and not extra["lost_points"]:
        passing["water"] = extra
    long, water = passing.get("long"), passing.get("water")
    pick = min(passing.values(), key=lambda p: p["risk_share"])
    least = ("It has the smallest risky share among plans eligible for recommendation." if extra else
             "It has the smallest share of risky row length among the plans that passed the row checks.")
    text = least
    if long and long["risk_share"] <= MAX_RISK and not (
            water and water["risk_share"] < long["risk_share"] and water["length_m"] >= NEAR_LENGTH * long["length_m"]):
        pick, text = long, "Its rows are the simplest to work, and the water allows them."
    elif water and water["risk_share"] <= max(MAX_RISK, long["risk_share"] if long else 0):
        pick, text = water, (f"It has {water['length_m']:,.0f} m of rows, against {long['length_m']:,.0f} m of parallel rows, "
                             f"of which {risk_text(long['risk_share'])} would be too steep or lead water towards a valley."
                             if long else "Its rows were cut where a ripped line would misdirect the water.")
    if pick["risk_share"] > TOO_RISKY:
        pick = min(passing.values(), key=lambda p: p["risk_share"])
        text = least
    if pick["risk_share"] > TOO_RISKY:
        return None, (f"No plan can be recommended. Even in the best one, {pick['title']}, {risk_text(pick['risk_share'])} of the length "
                      "is too steep or leads water towards a valley. Ask a local designer, or plant without ripping.")
    if extra and extra["lost_points"]:
        text += (f" Without local fitting we get {extra['length_m']:,.0f} m of rows, "
                 f"{risk_text(extra['risk_share'])} risky, but lose all rows from "
                 + ", ".join(extra["lost_points"]) + ". Check those points before choosing that option manually.")
    elif pick is extra:
        text += " Removing local repairs improved length or risk and kept rows from every previously used guide point."
    if pick["risk_share"] > 0:
        text += (f" In this plan {risk_text(pick['risk_share'])} of the length is too steep or leads water towards a valley. "
                 "It is marked red on the map: do not rip there.")
    return pick["id"], text


def recommend_parallel(plans, use):
    """The requested layout: target spacing first, then the wider alleys. Risky stretches are marked, not cut."""
    passing = {p["family"]: p for p in plans if p["ok"]}
    eligible = [passing[family] for family in ("long", "wide") if family in passing]
    if not eligible:
        return None, "No plan passed the row checks. Treat all of them as drafts and look at the listed problems."
    other = 'Set "layout" to "water" in the site file to compare rows that are cut for the water; their spacing is uneven.'
    if use == "subsoiling":    # here the rows are the rip lines: a plan that is mostly lifted plough is no plan
        least = min(eligible, key=lambda p: p["risk_share"])
        eligible = [p for p in eligible if p["risk_share"] <= TOO_RISKY]
        if not eligible:
            return None, (f"No plan can be recommended for ripping. Even in the best one, {least['title']}, "
                          f"{risk_text(least['risk_share'])} of the length is too steep or leads water towards a valley. {other}")
    pick, share = eligible[0], eligible[0]["risk_share"]
    if pick["family"] == "long":
        text = "Its rows are parallel at the target spacing."
    elif "long" in passing:
        text = "Its rows are parallel, one machine pass wider. At the target spacing too much of the length is risky for ripping."
    else:
        text = "No drawing at the target spacing passed the row checks. These rows are parallel too, one machine pass wider."
    closest = pick.get("layout", {}).get("closest_m")
    if closest is not None:    # measured, as an expert can allow less room between groups
        text += (f" The closest two rows are {closest:.1f} m apart, at a target of {pick['spacing_m']:g} m. "
                 "Where groups of rows meet, the gap can be wider.")
    if share > 0:
        text += (f" In this plan {risk_text(share)} of the length is too steep or leads water towards a valley. "
                 "It is marked red on the map: do not rip there.")
    if not share <= TOO_RISKY:
        text += " " + other
    return pick["id"], text


# --- the whole run --------------------------------------------------------------------------

def expert_choices(expert):
    expert = expert or {}
    known = {"valley_threshold_m2", "keypoints", "keyline_length", "guideline_directions", "settings"}
    if not isinstance(expert, dict) or set(expert) - known:
        raise SiteError('"expert" may only have: ' + ", ".join(sorted(known)) + ".")
    kinds = dict(valley_threshold_m2=(int, float), keypoints=list, keyline_length=str, guideline_directions=dict, settings=dict)
    for key, value in expert.items():
        if not isinstance(value, kinds[key]):
            raise SiteError(f'"expert.{key}" has the wrong form. See references/site-file.md.')
    own = {"pattern.row_spacing_m": "row_spacing_m", "equipment.max_width_m": "machine.width_m",
           "equipment.min_turning_radius_m": "machine.turning_radius_m"}
    for key in expert.get("settings", {}):
        if key in own:
            raise SiteError(f'Set {key} with "{own[key]}" in the site file, not under "expert".')
        if key.startswith("project."):
            raise SiteError(f"{key} cannot be changed here.")
        if expert["settings"][key] is None or isinstance(expert["settings"][key], dict):
            raise SiteError(f"{key} needs a value.")
    if not all(isinstance(x, str) for x in expert.get("keypoints", [])):
        raise SiteError('"expert.keypoints" must be a list of ids such as "V1-A1".')
    return expert


def keep_reference(path, data):
    """Keep the same local comparison surface for the first check and each stake sheet."""
    source = Path(path)
    if not source.is_file():
        raise SiteError(f"--reference needs a local GeoTIFF: {source}")
    try:
        # Refuse a sidecar-dependent grid before copying the main file alone.
        with rasterio.open(source, driver="GTiff") as src:
            k.standalone_raster(src)
        shutil.copyfile(source, data / "reference.tif")
    except (OSError, ValueError, rasterio.errors.RasterioError) as error:
        raise SiteError(f"Cannot use --reference {source}: {error}") from error


def reference_note(ref):
    kept = ref["cells_count"] - ref["excluded_count"]
    incomplete, excluded = ref["incomplete_count"], ref["excluded_count"]
    return (f"Terrain minus reference on {kept:,} cells of {ref['grid_m']:g} m. "
            f"Skipped {incomplete:,} incomplete cell{'s' if incomplete != 1 else ''} "
            f"and excluded {excluded:,} outlier{'s' if excluded != 1 else ''}. "
            f"Mean difference {ref['mean_diff_m']:+.4f} m. The fitted plane tilts {ref['flat_tilt_pct']:.4f}% "
            f"(limit {ref['limit_pct']:g}%). The curved part of a separate quadratic fit spans "
            f"{ref['trough_m']:.3f} m. A small tilt can hide a bowl or a dome. "
            "The comparison does not correct the terrain. Check levels independently on site.")


def make(site_file, out, workers, terrain_source="auto", reference=None):
    try:
        site = json.loads(Path(site_file).read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        raise SiteError(f"Cannot read the site file: {error}") from error
    a, why = answers(site)
    expert = expert_choices(site.get("expert"))
    folder = Path(site_file).resolve().parent
    out = Path(out).resolve()
    if out.exists() and any(out.iterdir()):
        raise SiteError(f"The output folder is not empty: {out}. Choose a new one.")
    project = Project(out)
    settings = expert.get("settings", {})
    tolerance = settings.get("metrics.row_spacing_tol_m", project.config["metrics"]["row_spacing_tol_m"]["value"])
    base_gap = bundle_gap(a, a["spacing"], tolerance)
    if "row_setback_m" in a:
        needed = required_gap(a)
        maximum = a["spacing"] + a["width"] - tolerance
        if needed > maximum + 1e-9:
            raise SiteError(f"Even the wider plan cannot leave {needed:g} m between row centres. "
                            "Increase row_spacing_m or check row_setback_m and the spacing tolerance.")
        key = "bundle.wedge_min_spacing_m"
        if number(settings, key, needed, 0, maximum + 1e-9) < needed - 1e-9:
            raise SiteError(f"{key} must allow at least {needed:g} m for the machine and both setbacks.")
    planner = dict(planner_version(), defaults_sha256=project.defaults_sha256)
    data = out / "data"
    data.mkdir(parents=True)
    if reference is not None:
        keep_reference(reference, data)
        project.reference_args = ("--reference", "data/reference.tif")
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
    layers, avoided, unused = avoid_layers(site.get("avoid") or [], folder, data, crs, land)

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
                       "bundle.wedge_min_spacing_m": base_gap}.items():
        project.set(key, value)
    if not parallel(a):    # this layout follows the contour; straighter guides would only cost it rows
        project.set("bundle.straightness_m", 0.0)
    elif not sketch and "bundle.straightness_m" not in settings:
        project.reasons.append(
            f"Waves of about {k.value(project.config, 'bundle.straightness_m'):g} m in a guideline are halved and shorter "
            "ones smoothed more (bundle.straightness_m), so the rows are easier to drive.")
    if sketch:
        grid = 10.0
        for key, value in {"dem.max_cell_size_m": max(cell, info["native_cell_m"]) + 1, "dem.work_grid_m": grid,
                           "dem.smoothing_sigma_m": 2 * grid, "landform.smoothing_sigma_m": 2 * grid,
                           "landform.valley_threshold_candidates_m2": [2e4, 5e4, 1e5],
                           "landform.ridge_threshold_m2": 5e4, "landform.min_side_branch_m": 100.0,
                           "keypoint.gradient_window_m": 150.0, "keypoint.profile_step_m": grid,
                           "keypoint.contour_intervals_m": [2.0, 5.0, 10.0]}.items():
            project.set(key, value)
    for key, value in settings.items():
        section, _, name = key.partition(".")
        old = project.config.get(section, {}).get(name, {}).get("value")
        project.set(key, value)
        project.fixed.add(key)
        project.reasons.append(f"Set by the expert: {key} = {value} (default {old}).")
    project.decide("dem_accepted", "accepted for a concept plan; levels are checked on site before digging")
    choose_threshold(project, expert)
    project.decide("secondary_valley_exclusion", [])

    print("2/5 valleys, ridges and slopes", flush=True)
    project.write()
    project.run("prepare_terrain", *project.reference_args, allowed=(0, 2) if sketch else (0,))
    project.run("analyse_landform", allowed=(0, 2) if sketch else (0,))
    prepared = json.loads((out / "base" / "report" / "01-prepare.json").read_text(encoding="utf-8"))
    landform = json.loads((out / "base" / "report" / "02-landform.json").read_text(encoding="utf-8"))
    # The grid edge, gaps in the survey and incomplete slope windows are different checks.
    warnings = [*unused, *prepared["warning"], *landform_warnings(landform)]
    if reference is not None:
        info["reference"] = dict(prepared["reference"], limit_pct=k.value(project.config, "dem.reference_max_tilt_pct"))
        project.reasons.append(reference_note(info["reference"]))
    if prepared["coverage_share"] < 0.995:
        warnings.insert(0, f"The terrain data cover only {prepared['coverage_share']:.0%} of the land. White areas on the map are "
                           "unknown, not flat.")
    print("3/5 keypoints", flush=True)
    project.run("find_keypoints", allowed=(0, 3))
    results, plans, choice, text = [], [], None, ""
    if not sketch:
        profiles = json.loads((out / "base/report/03-keypoints.json").read_text(encoding="utf-8"))
        choose_keypoints(project, expert, profiles["valleys"])
        project.write()
        project.run("find_keypoints")
        if "keypoints" not in expert:
            window_evidence(project, profiles)
        steep_break_evidence(project, project.layer("base/keypoint.gpkg", "keypoint_candidates"))
        project.run("draw_guidelines", allowed=(3,), log="draw_guidelines-candidates")
        choose_directions(project, expert)
        project.write()
        project.run("draw_guidelines")
        print("4/5 drawing and measuring plans", flush=True)
        results = draw_all(project, a, workers)
        plans = best(results, project.reasons)
        if not plans:
            tried = [r for r in results if not r.get("skip_reason") and r.get("error")]
            error = tried[0]["error"] if tried else results[0].get("error", "")
            raise SiteError("No plan could be drawn. " + error)
        for family in sorted({r["family"] for r in results} - {p["family"] for p in plans}):
            error = next((r["error"] for r in results if r["family"] == family and "error" in r), "no row fits")
            project.reasons.append(f'The plan "{FAMILIES[family][0]}" could not be drawn: {error.splitlines()[-1]}')
        for plan in plans:
            plan["layout"] = layout_checks(project, plan)
        water = next((p for p in plans if p["family"] == "water"), None)
        # The optional comparison must not displace the original Minimum gap layout.
        for trial in (gap_trial(project, a, water), unfitted_trial(project, a, results, water)):
            if trial is None:
                continue
            results.append(trial)
            if "skip_reason" in trial:
                project.reasons.append(trial["skip_reason"])
            else:
                plans.append(trial)
        choice, text = recommend_parallel(plans, a["use"]) if parallel(a) else recommend(plans)
        for plan in plans:
            plan["risk_text"] = risk_text(plan["risk_share"])
            if a.get("row_setback_m"):
                closest = plan["layout"]["closest_m"]
                if plan["ok"] and closest is not None and closest < required_gap(a) - 1e-6:
                    raise SiteError(f"{plan['id']}: the measured gap leaves too little room beside a protected row.")
                plan["layout"]["free_width_m"] = None if closest is None else max(0., closest - 2 * a["row_setback_m"])
            if plan.get("approach_trim_m"):
                project.reasons.append(f"For {plan['id']} we removed another {plan['approach_trim_m']:,.1f} m of "
                                       "rows to keep headland approaches clear. Check the new ends on site.")
            if plan.get("gradient_trim_m"):
                project.reasons.append(f"For {plan['id']} we cut {plan['gradient_trim_m']:,.1f} m from row ends "
                                       "or dropped pieces because the remaining row was too steep. "
                                       "Check the new ends on site.")
            if plan["ok"]:    # a draft is not for marking out
                stakes(project, a, plan)
            if "stakes_error" in plan:
                warnings.append(f"No stake-out table for {plan['title']}: {plan['stakes_error'].splitlines()[-1]}")
    warnings.extend(project.warnings)
    print("5/5 map and files", flush=True)
    summary = dict(name=a["name"], sketch=sketch, planner=planner, answers=a, terrain=info, crs=crs, area_ha=land.area / 1e4,
                   avoided=avoided, warnings=warnings, slope_limit_pct=project.config["metrics"]["p90_max_pct"]["value"],
                   low_check=dict(window_m=float(k.value(project.config, "metrics.window_m")), min_pct=LEVEL_PCT),
                   collect_check=dict(window_m=float(k.value(project.config, "metrics.window_m")),
                                      deadband_pct=float(k.value(project.config, "metrics.deadband_percent")),
                                      gap_m=plan_report.COLLECT_GAP_M),
                   limits_changed=any(k.startswith("metrics.") for k in project.fixed),
                   reasons=project.reasons, attempts=attempts(results, plans), plans=plans,
                   recommended=choice, recommendation=text)
    (out / NOTE).write_text("# Choices and reasons\n\n" + "\n".join(f"- {r}" for r in project.reasons) + "\n",
                            encoding="utf-8")
    with tempfile.TemporaryDirectory(dir=out) as snapshot:
        for plan in plans:
            copy_drawing(project.folder / "plans", plan, Path(snapshot).resolve())
        plan_report.write(project, summary, Path(snapshot).resolve())
    return summary


def copy_drawing(source, plan, destination):
    """Check the very copies used for all exports, including the tree coordinates and the map."""
    folder = destination / plan["id"]
    folder.mkdir(parents=True)
    for name, digest in plan["file_sha256"].items():
        path = folder / name
        try:
            shutil.copyfile(source / plan["id"] / name, path)
        except OSError as error:
            raise SiteError(f"Cannot copy {plan['id']}/{name} for export: {error}") from error
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise SiteError(f"{plan['id']}/{name} changed after measurement. Run the design again before exporting.")


def verify_stakes(folder, cfg):
    """Keep the checked data for export. Working files can change while other plans run."""
    try:
        report = json.loads((folder / "report/09-stakeout.json").read_text(encoding="utf-8"))
        expected = report["summary"]["stakeout_sha256"]
        csv = (folder / "stakeout-stake_points.csv").read_bytes()
        gpkg = folder / "stakeout.gpkg"
        points = pyogrio.read_dataframe(gpkg, layer="stake_points")
        digest = hashlib.sha256()
        k.update_layer_hash(digest, "stake_points", points)
        if (report["code"] == 0 and not report["guidelines_only"] and report["summary"]["stake_count"] == len(points) > 0
                and expected["csv"] == hashlib.sha256(csv).hexdigest()
                and k.crs_error(cfg, points.crs, "stake_points") is None
                and expected["stake_points"] == digest.hexdigest()):
            return csv, points, report.get("row_clearance")
    except (OSError, KeyError, ValueError, TypeError, RuntimeError) as error:
        raise SiteError("The stake-out files are incomplete or unreadable.") from error
    raise SiteError("The stake-out files are incomplete or differ from the checked files.")


def stakes(project, a, plan):
    """Stake-out table of one plan; the plan stays valid without it."""
    config = project.write(f"config/{plan['id']}-stakes.toml", project__output_dir=f"plans/{plan['id']}",
                           pattern__row_spacing_m=plan["spacing_m"],
                           **plan_settings(project, a, plan["rule"], plan["style"], plan["spacing_m"]))
    try:
        # stake_out only trusts terrain that was prepared for this very output folder.
        project.run("prepare_terrain", *project.reference_args, config=config, log=f"stakes-{plan['id']}-terrain")
        project.run("stake_out", config=config, log=f"stakes-{plan['id']}")
        csv, points, gaps = verify_stakes(project.folder / "plans" / plan["id"], project.config)
        project.checked_stakes[plan["id"]] = (csv, points)
        plan["stake_count"] = len(points)
        plan["stakes_ok"] = True
        if gaps is not None:
            plan["row_clearance"] = gaps
    except SiteError as error:
        plan["stakes_ok"] = False
        plan["stakes_error"] = str(error)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("site", help="site file (JSON) with the user's answers")
    ap.add_argument("--out", required=True, help="new, empty output folder")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("DEV_BUDGET_WORKERS") or 2),
                    help="plans drawn at the same time")
    ap.add_argument("--reference", metavar="FILE", help="also compare a local elevation GeoTIFF in the plan CRS")
    ap.add_argument("--terrain-source", default="auto", help="source id from fetch_terrain.py --list")
    a = ap.parse_args(argv)
    try:
        s = make(a.site, a.out, max(1, a.workers), a.terrain_source, a.reference)
    except (SiteError, fetch_terrain.TerrainError, rasterio.errors.RasterioIOError) as error:
        print(f"Error: {error}\n{getattr(error, 'next_step', '')}".rstrip(), file=sys.stderr)
        return 1
    print(f"\n{s['name']}: {s['area_ha']:.1f} ha, terrain {s['terrain']['native_cell_m']:g} m "
          f"({s['terrain']['name']}).")
    if s["sketch"]:
        print("SKETCH ONLY: valleys, ridges and possible keypoints. The terrain data are too coarse for rows.\n"
              + fetch_terrain.NEXT_STEP)
    for p in s["plans"]:
        star = "recommended" if p["id"] == s["recommended"] else ""
        trees = "" if s["answers"]["use"] == "subsoiling" else f"{p['trees']:6d} trees "
        print(f"  {p['title']:14} {p['rows']:4d} rows {p['length_m']:8.0f} m {trees} {p['risk_text']} risky  "
              f"{'passed' if p['ok'] else 'DRAFT: ' + '; '.join(p['problems'])} {star}")
    if s["plans"]:
        print(s["recommendation"])
    for warning in s["warnings"]:
        print(f"Warning: {warning}")
    print(f"Map: {Path(a.out).resolve() / 'result' / 'map.html'}")
    return 3 if s["sketch"] else 0 if s["recommended"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
