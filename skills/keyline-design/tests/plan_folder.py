"""Builds the folder of a finished make_plan run for tests, without running make_plan.

    from plan_folder import finished_plan
    def test_something(project):
        folder = finished_plan(project("a"), [LineString([(0, 100), (120, 100)])])
        plan = plan_io.load(folder)

Only synthetic geometry: the lines are in the local coordinates of the conftest `project` fixture
(x in [-240, 240], y in [0, 500]) and are written projected, like the conftest helpers do.
"""
from contextlib import contextmanager
import copy
import hashlib
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
from pathlib import Path
import shutil
import threading

import numpy as np
import shapely

import common
from conftest import toml_text


def _per_bundle(value, names, default):
    if value is None:
        return {name: default for name in names}
    if isinstance(value, dict):
        return {name: value.get(name, default) for name in names}
    return {name: value for name in names}


def record_files(folder, family="long"):
    """Write `file_sha256` of one plan into result/plan.json: the plan's files and their checksums, as
    make_plan records them. A test that rewrites such a file calls this again."""
    file = Path(folder) / "result" / "plan.json"
    summary = json.loads(file.read_text(encoding="utf-8"))
    sources = (Path(folder) / "plans" / family / name for name in ("pattern.gpkg", "passes.gpkg", "no-rip.gpkg"))
    next(x for x in summary["plans"] if x["id"] == family)["file_sha256"] = {
        f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sources if f.exists()}
    file.write_text(json.dumps(summary, indent=1), encoding="utf-8")


def finished_plan(p, rows, *, family="long", ok=True, use="silvopasture", tree_spacing_m=5.0, k=None,
                  level_m=None, passes=(), do_not_rip=(), settings=None, skew_pct=None) -> Path:
    """Write one plan of a finished run into the folder of the `project` fixture.

    Input:
      p: the result of the conftest `project` fixture; its folder becomes the run folder.
      rows: the tree rows as lines in local coordinates: a list (all in bundle K1) or a dict
        {bundle id: list}, e.g. {"K2": [...], "K10": [...]}.
      family: the plan's family and also its id. A second call with another family adds a plan;
        the same family replaces it.
      ok: False writes a failed plan (a draft).
      use: the `answers.use` of the run ("subsoiling" means no trees).
      tree_spacing_m: the plan's tree spacing.
      k: the row positions, in the shape of `rows` (list or dict); default 0, 1, 2 … per bundle.
        Rows that share bundle and k are pieces: the ids are K1-k0, K1-k+1, K1-k+1.2 … as
        draw_bundles writes them.
      level_m: guide level of the bundles for `guideline_lines.level_m`: one number or
        {bundle id: number}; default the mean terrain height on the guide line. The guide line of
        a bundle is its first row with k = 0, or its first row.
      passes, do_not_rip: lines in local coordinates for `passes.gpkg|passes` and
        `no-rip.gpkg|do_not_rip`; empty means that the file is not written.
      settings: {"section.key": value} written into the plan's `config/<family>.toml`, the way
        conftest.write_config changes a key. The planner writes a setting there that the expert
        fixed, a skew too, and the plan's entry then carries the same skew.
      skew_pct: the skew of the planner's own graded trial: make_plan gives it to the drawing on
        the command line, so it is in the plan's entry (`skew_pct`) only and the configuration
        file keeps its own value. Default: the skew of the configuration.
    Output: the run folder (Path). The first passed plan becomes the recommended one.
    """
    folder = Path(p.root_dir)
    source = folder / "plans" / family
    shutil.rmtree(source, ignore_errors=True)    # the same family replaces the plan: no layer of the old one stays
    bundles = rows if isinstance(rows, dict) else {"K1": list(rows)}
    positions = k if isinstance(k, dict) else {} if k is None else {"K1": list(k)}

    records, geometries, guides = [], [], {}
    for bundle, lines in bundles.items():
        ks = [int(x) for x in positions.get(bundle, range(len(lines)))]
        seen = {}
        for line, x in zip(lines, ks, strict=True):
            geometry = common.level_geom(line)
            seen[x] = seen.get(x, 0) + 1
            base = f"{bundle}-k{x:+d}" if x else f"{bundle}-k0"
            records.append({"id": base if seen[x] == 1 else f"{base}.{seen[x]}", "block_id": bundle,
                            "mode": common.BUNDLE_MODE, "k": x, "length_m": geometry.length, "selected": True})
            geometries.append(geometry)
            if bundle not in guides or (x == 0 and guides[bundle][1] != 0):
                guides[bundle] = (geometry, x)
    common.write_gpkg(source / "pattern.gpkg", "rows", records, geometries, p.crs)
    levels = _per_bundle(level_m, guides, None)
    common.write_gpkg(
        source / "pattern.gpkg", "guideline_lines",
        [{"id": bundle, "source": "test",
          "level_m": levels[bundle] if levels[bundle] is not None
          else float(np.nanmean(p.surface.z_xy(*shapely.get_coordinates(g).T)))}
         for bundle, (g, _) in guides.items()], [g for g, _ in guides.values()], p.crs)
    if passes:
        lines = [common.level_geom(g) for g in passes]
        common.write_gpkg(source / "passes.gpkg", "passes",
                           [{"id": f"m{i + 1:04d}", "length_m": g.length} for i, g in enumerate(lines)], lines, p.crs)
    if do_not_rip:
        lines = [common.level_geom(g) for g in do_not_rip]
        common.write_gpkg(source / "no-rip.gpkg", "do_not_rip",
                           [{"id": str(i + 1)} for i in range(len(lines))], lines, p.crs)

    config = copy.deepcopy(p._raw)
    for key, value in (settings or {}).items():
        section, _, name = key.partition(".")
        entry = config[section][name]
        config[section][name] = ({**entry, "value": value, "basis": "Project decision",
                                  "decision": "docs/decisions/test.md"}
                                 if isinstance(entry, dict) and "value" in entry else value)
    (folder / "config").mkdir(exist_ok=True)
    (folder / "config" / f"{family}.toml").write_text(toml_text(config), encoding="utf-8")

    file = folder / "result" / "plan.json"
    file.parent.mkdir(exist_ok=True)
    summary = (json.loads(file.read_text(encoding="utf-8")) if file.exists()
               else {"name": "Test site", "sketch": False, "answers": {}, "crs": p.crs, "plans": [],
                     "recommended": None})
    summary["answers"]["use"] = use
    summary["plans"] = [x for x in summary["plans"] if x["id"] != family] + [{
        "id": family, "family": family, "title": f"{family.capitalize()} rows", "ok": ok,
        "config": f"config/{family}.toml", "rows": len(records),
        "length_m": float(sum(g.length for g in geometries)),
        "spacing_m": float(config["pattern"]["row_spacing_m"]["value"]),
        "skew_pct": float(config["guidelines"]["skew_pct"]["value"] if skew_pct is None else skew_pct),
        "tree_spacing_m": tree_spacing_m}]
    passed = [x["id"] for x in summary["plans"] if x["ok"]]
    if summary["recommended"] not in passed:
        summary["recommended"] = passed[0] if passed else None
    file.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    record_files(folder, family)
    return folder


@contextmanager
def listener():
    """A web server on this machine that answers 404. Output: (address, list of the requested paths)."""
    asked = []

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            asked.append(self.path)
            self.send_error(404)

        do_HEAD = do_GET

        def log_message(self, *arguments):
            pass

    server = HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        yield f"http://127.0.0.1:{server.server_port}", asked
    finally:
        server.shutdown()
        server.server_close()


def remote_raster(file, address):
    """Replace a raster with a GDAL description of a raster on a web server, under the same name."""
    Path(file).write_text(
        '<VRTDataset rasterXSize="9" rasterYSize="9"><VRTRasterBand dataType="Float32" band="1"><SimpleSource>'
        f'<SourceFilename>/vsicurl/{address}/dem.tif</SourceFilename></SimpleSource></VRTRasterBand></VRTDataset>',
        encoding="utf-8")
