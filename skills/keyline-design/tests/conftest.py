"""Shared test setup for the keyline scripts.

The `project` fixture makes a temporary project folder with a synthetic surface, a boundary, a
working DEM, a slope raster and a project configuration, and changes into it (chdir). The helpers
write layers with the file format schema, so the tests can produce their input without another
script. Usage:

    from conftest import write_valley_lines, write_ridge_lines, write_valley_distance
    def test_something(project):
        p = project("a", d0=10)                       # strong (a) surface
        write_valley_lines(p, [LineString([(0, 480), (0, 20)])])   # local coordinates
        write_valley_distance(p, lambda x, y: np.abs(x))
        code = run_it(p, "find_keypoints")            # the main() of the script

The helpers expect geometry in local (x, y) coordinates (x in [-240, 240], y in [0, 500]) and
write it projected to EPSG:23700 (E = 650 000 + x, N = 250 000 + y), unless `local=False` is
given.
"""
import importlib
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import shapely

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

import common as k  # noqa: E402

CONFIG_PATH = Path("gis/keyline/keyline.toml")
# Base values of the fixture: the three nan keys filled in.
PROJECT_VALUES = {"pattern.row_spacing_m": 25.0, "equipment.max_width_m": 5.0,
                   "equipment.min_turning_radius_m": 10.0}


# --- TOML writing (tomllib only reads) ----------------------------------------------------

def _toml_value(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return "nan"
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return repr(v)
    if isinstance(v, str):
        return '"' + v.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(_toml_value(x) for x in v) + "]"
    if isinstance(v, dict):
        return "{ " + ", ".join(f"{_toml_key(code_k)} = {_toml_value(x)}" for code_k, x in v.items()) + " }"
    if isinstance(v, Path):
        return _toml_value(str(v))
    raise TypeError(f"value cannot be written to TOML: {v!r}")


def _toml_key(code_k):
    return code_k if code_k.replace("_", "").replace("-", "").isalnum() and code_k.isascii() else _toml_value(code_k)


def toml_text(cfg):
    """TOML text of the configuration (dict); sections and keys in their original order."""
    rows = []
    for section_name, table_data in cfg.items():
        rows.append(f"[{section_name}]")
        for code_k, v in table_data.items():
            rows.append(f"{_toml_key(code_k)} = {_toml_value(v)}")
        rows.append("")
    return "\n".join(rows)


# --- The project --------------------------------------------------------------------------

def _base_config():
    import tomllib
    with open(k.BASE_CONFIG, "rb") as f:
        return tomllib.load(f)


def write_config(p, changes=None, decisions=None):
    """Rewrite and reload the project configuration.

    Input: p (the result of the `project` fixture), changes ({"section.key": value}; in
    parameter tables the `value` field changes and the basis becomes "Project decision"),
    decisions ({name: value}; written into the `[decisions]` table as `{ value, decision }`; a
    None value deletes the decision). Output: the updated cfg (also p.cfg).
    """
    cfg = p._raw
    for key_of, v in (changes or {}).items():
        section_name, _, title = key_of.partition(".")
        if section_name not in cfg or title not in cfg[section_name]:
            raise KeyError(f"no such configuration key: {key_of}")
        if isinstance(cfg[section_name][title], dict) and "value" in cfg[section_name][title]:
            cfg[section_name][title] = {**cfg[section_name][title], "value": v, "basis": "Project decision",
                              "decision": "docs/decisions/test.md"}
        else:
            cfg[section_name][title] = v
    cfg.setdefault("decisions", {})
    for title, v in (decisions or {}).items():
        if v is None:
            cfg["decisions"].pop(title, None)
        else:
            cfg["decisions"][title] = {"value": v, "decision": "docs/decisions/test.md"}
    CONFIG_PATH.parent.mkdir(parents=True, exist_ok=True)
    CONFIG_PATH.write_text(toml_text(cfg), encoding="utf-8")
    p.cfg = k.load_config(CONFIG_PATH)
    return p.cfg


def write_decision(p, title, value):
    """Write one decision (None: delete). Output: the updated cfg."""
    return write_config(p, decisions={title: value})


@pytest.fixture
def project(tmp_path, monkeypatch):
    """Factory: project(surface="a", cell=1.0, config=None, decisions=None, **parameters).

    Makes a temporary project folder (and changes into it):
      data/dem.tif (project.dem), data/boundary.gpkg (project.boundary, `boundary` layer),
      raster/work-dem.tif and raster/slope.tif (as if step 01 had run),
      gis/keyline/keyline.toml (a copy of the base file; pattern.row_spacing_m = 25,
      equipment.max_width_m = 5, equipment.min_turning_radius_m = 10, project.crs =
      EPSG:23700; the `config` dict overrides further keys, `decisions` writes decisions).
    The parameters are those of `common.synthetic_z` (d0, pup, s, ds, …).
    Output: SimpleNamespace: root_dir (Path), config (Path), cfg (dict), path_of (file paths),
      surface (Surface), boundary (Polygon, projected), title, cell, crs, parameters.
    """
    monkeypatch.chdir(tmp_path)

    def make(surface="a", cell=1.0, config=None, decisions=None, **parameters):
        f = k.synthetic_surface(surface, cell=cell, **parameters)
        boundary = k.synthetic_boundary()
        f.write_grid("data/dem.tif")
        k.write_gpkg("data/boundary.gpkg", "boundary", [{"id": "H1"}], [boundary], k.LEVEL_CRS)
        cfg = _base_config()
        cfg["project"].update({"title": "test", "crs": k.LEVEL_CRS, "dem": "data/dem.tif",
                               "boundary": "data/boundary.gpkg", "output_dir": "gis/keyline",
                               "raster_dir": "raster",
                               "decision_log_dir": "docs/decisions"})
        p = SimpleNamespace(root_dir=tmp_path, config=CONFIG_PATH, cfg=None, path_of=None, surface=f,
                            boundary=boundary, title=surface, cell=cell, crs=k.LEVEL_CRS,
                            parameters=parameters, _raw=cfg)
        write_config(p, {**PROJECT_VALUES, **(config or {})}, decisions)
        p.path_of = k.file_paths(p.cfg)
        f.write_grid(p.path_of.work_dem)
        f.write_grid(p.path_of.slope_raster, 100.0 * f.slope)
        return p

    return make


# --- Helpers that write rasters and layers -------------------------------------------------

def local_grid(p):
    """Cell centres of the project grid in local coordinates: (x, y) 2D arrays."""
    X, Y = p.surface.grid_xy()
    return k.local_coords(X, Y)


def write_raster(p, route, array_or_function):
    """Write a raster on the project grid. Input: route (e.g. p.path_of.flow_raster), an array shaped
    like the grid, or a function f(x, y) of local coordinates. Output: Surface."""
    t = array_or_function(*local_grid(p)) if callable(array_or_function) else np.asarray(array_or_function)
    t = np.broadcast_to(np.asarray(t, dtype=np.float64), p.surface.z.shape)
    p.surface.write_grid(route, t)
    return k.Surface.open_raster(route)


def write_valley_distance(p, main_lns=None, lines=None, local=True):
    """The valley distance raster (`valley-distance.tif`): from a local function f(x, y) (e.g.
    lambda x, y: np.abs(x)), or the exact distance of the cell centres from the given valley
    lines (m). Output: Surface."""
    if main_lns is not None:
        return write_raster(p, p.path_of.valley_distance_raster, main_lns)
    if not lines:
        raise ValueError("give a function or valley lines")
    united_geometry = shapely.union_all([_geom(v, local) for v in lines])
    X, Y = p.surface.grid_xy()
    d = shapely.distance(shapely.points(X.ravel(), Y.ravel()), united_geometry).reshape(X.shape)
    return write_raster(p, p.path_of.valley_distance_raster, d)


def write_flow(p, array_or_function):
    """The flow accumulation raster (catchment area, m²). Output: Surface."""
    return write_raster(p, p.path_of.flow_raster, array_or_function)


def _geom(g, local):
    return k.level_geom(g) if local else g


def _list(v, n):
    return list(v) if isinstance(v, (list, tuple, np.ndarray)) else [v] * n


def write_layer(p, file_path, layer_name, geometries, local=True, **field_names):
    """Generic layer writing by SCHEMA.

    Input: file_path (file key of SCHEMA, e.g. "landform"), layer_name, geometries (list in local
    coordinates; for a table without geometry the number of records: int), field_names
    (field = value or list of values). Missing fields are NULL. Output: the list of records.
    """
    geom_type_name, _ = k.SCHEMA[file_path][layer_name]
    n = geometries if isinstance(geometries, int) else len(geometries)
    records_list = [{code_k: _list(v, n)[i] for code_k, v in field_names.items()} for i in range(n)]
    geom = None if geom_type_name is None else [_geom(g, local) for g in geometries]
    k.write_gpkg(getattr(p.path_of, file_path), layer_name, records_list, geom, p.crs)
    return records_list


def _z_line(p, v):
    z = p.surface.z_xy(*shapely.get_coordinates(v).T)
    return float(np.nanmax(z)), float(np.nanmin(z))


def write_valley_lines(p, lines, layer_name="valley_lines", local=True, **field_names):
    """`landform.gpkg|valley_lines`: id V1…, strahler 1, primary 1, catchment_m2 NaN,
    z_above_m / z_below_m from the DEM, length_m. `field_names` override these."""
    g = [_geom(v, local) for v in lines]
    zz = [_z_line(p, v) for v in g]
    base = {"id": [f"V{i + 1}" for i in range(len(g))], "strahler": 1, "primary": True,
            "catchment_m2": float("nan"), "z_above_m": [z[0] for z in zz],
            "z_below_m": [z[1] for z in zz], "length_m": [v.length for v in g]}
    return write_layer(p, "landform", layer_name, g, local=False, **{**base, **field_names})


def write_ridge_lines(p, lines, local=True, **field_names):
    """`landform.gpkg|ridge_lines`: id G1…, length_m, z_above_m, z_below_m."""
    g = [_geom(v, local) for v in lines]
    zz = [_z_line(p, v) for v in g]
    base = {"id": [f"G{i + 1}" for i in range(len(g))], "length_m": [v.length for v in g],
            "z_above_m": [z[0] for z in zz], "z_below_m": [z[1] for z in zz]}
    return write_layer(p, "landform", "ridge_lines", g, local=False, **{**base, **field_names})


def write_catchments(p, polygon_list, valley_ids, local=True, **field_names):
    """`landform.gpkg|catchments`: id W1…, valley_id, area_m2, inside_boundary_m2."""
    g = [_geom(v, local) for v in polygon_list]
    base = {"id": [f"W{i + 1}" for i in range(len(g))], "valley_id": _list(valley_ids, len(g)),
            "area_m2": [x.area for x in g],
            "inside_boundary_m2": [x.intersection(p.boundary).area for x in g]}
    return write_layer(p, "landform", "catchments", g, local=False, **{**base, **field_names})


def write_workable_area(p, polygon=None, local=True):
    """`landform.gpkg|workable_area`: one polygon (default: the boundary). id "M1"."""
    g = p.boundary if polygon is None else _geom(polygon, local)
    return write_layer(p, "landform", "workable_area", [g], local=False, id="M1",
                    area_m2=g.area)


def write_excluded(p, polygon_list, reason="outer_layer", local=True):
    """`landform.gpkg|excluded_areas`: id Z1…, reason, area_m2."""
    g = [_geom(v, local) for v in polygon_list]
    return write_layer(p, "landform", "excluded_areas", g, local=False,
                    id=[f"Z{i + 1}" for i in range(len(g))], reason=reason,
                    area_m2=[x.area for x in g])


def write_keypoints(p, points, local=True, **field_names):
    """`keypoint.gpkg|keypoint_candidates`: id V1-A1…, valley_id V1, type_name A, rank 1,
    z_m from the DEM; the other fields come from `field_names` (otherwise NULL)."""
    g = [_geom(v, local) for v in points]
    base = {"id": [f"V1-A{i + 1}" for i in range(len(g))], "valley_id": "V1", "type_name": "A",
            "rank": [i + 1 for i in range(len(g))],
            "z_m": [p.surface.z_xy(x.x, x.y) for x in g], "strength": "-"}
    return write_layer(p, "keypoint", "keypoint_candidates", g, local=False, **{**base, **field_names})


def write_guidelines(p, lines, local=True, **field_names):
    """`guidelines.gpkg|start_lines`: id KV1…, type_name keyline, variant shared,
    z_m (mean DEM elevation of the line), skew_pct 0, length_m, proposed_direction
    both, stakeout_status plan."""
    g = [_geom(v, local) for v in lines]
    base = {"id": [f"KV{i + 1}" for i in range(len(g))], "type_name": "keyline",
            "variant": "shared", "source_id": "-",
            "z_m": [float(np.nanmean(p.surface.z_xy(*shapely.get_coordinates(v).T))) for v in g],
            "skew_pct": 0.0, "length_m": [v.length for v in g],
            "proposed_direction": "both", "stakeout_status": "plan"}
    return write_layer(p, "guidelines", "start_lines", g, local=False, **{**base, **field_names})


def write_blocks(p, polygon_list, layer_name="blocks", local=True, **field_names):
    """`blocks.gpkg|<layer>`: id A, B, …; mode curved, target ridge, direction down, area_ha."""
    g = [_geom(v, local) for v in polygon_list]
    letters = [chr(ord("A") + i) if i < 26 else f"A{i}" for i in range(len(g))]
    base = {"id": letters, "guideline_id": "KV1", "direction": "down", "mode": "curved", "target": "ridge",
            "area_ha": [x.area / 10000.0 for x in g]}
    return write_layer(p, "blocks", layer_name, g, local=False, **{**base, **field_names})


def write_rows(p, rows, block_id="A", mode="curved", local=True, **field_names):
    """`pattern.gpkg|rows`: id <block>-<i/e/t/k>-<k>, k = 0, 1, …, length_m, selected 1. The
    `infill_row` field (wedge infill of the bundle pattern, 0/1) is outside the schema and is
    added only on request."""
    g = [_geom(v, local) for v in rows]
    letter = {"curved": "i", "straight": "e", "polyline": "t", "bundle": "k"}[mode]
    code_k = _list(field_names.pop("k", list(range(len(g)))), len(g))
    base = {"id": [f"{block_id}-{letter}-{x}" for x in code_k], "block_id": block_id, "mode": mode,
            "k": code_k, "length_m": [v.length for v in g], "selected": True}
    if "infill_row" in field_names:
        geomt, schema = k.SCHEMA["pattern"]["rows"]
        everything = {**base, **field_names}
        recs = [{key_: _list(v, len(g))[i] for key_, v in everything.items()} for i in range(len(g))]
        k.write_gpkg(p.path_of.pattern, "rows", recs, g, p.crs, schema=(geomt, {**schema, "infill_row": "bool"}))
        return recs
    return write_layer(p, "pattern", "rows", g, local=False, **{**base, **field_names})


def write_headlands(p, polygon_list, block_id="A", local=True):
    """`pattern.gpkg|headlands`: id F1…, block_id, area_m2."""
    g = [_geom(v, local) for v in polygon_list]
    return write_layer(p, "pattern", "headlands", g, local=False,
                    id=[f"F{i + 1}" for i in range(len(g))], block_id=block_id,
                    area_m2=[x.area for x in g])


def environment(p, valley_lines=(), ridge_lines=(), valley_dist=None, banned=None, local=True):
    """The `environment` dict of `row_metrics` from local geometries. valley_dist: Surface, f(x, y)
    (then the valley distance raster is written too) or None."""
    if callable(valley_dist):
        valley_dist = write_valley_distance(p, valley_dist)
    return {"valley_dist": valley_dist,
            "valley_lines": [_geom(v, local) for v in valley_lines],
            "ridge_lines": [_geom(v, local) for v in ridge_lines],
            "banned": None if banned is None else _geom(banned, local)}


def run_it(p, script, *arguments):
    """Run a script in process: `<script>.main([...])`, with `--config` added automatically.
    Output: the exit code (int). The script's `main(argv)` either returns the code or exits
    with SystemExit; both are handled."""
    module = importlib.import_module(script)
    try:
        code = module.main(["--config", str(p.config), *map(str, arguments)])
    except SystemExit as e:
        code = e.code
    return 0 if code is None else int(code)
