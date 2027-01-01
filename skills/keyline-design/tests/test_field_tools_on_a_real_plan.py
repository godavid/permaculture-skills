"""The field tools on a plan that the real planner wrote.

Their own tests build the plan folder with `plan_folder.finished_plan`. Here make_plan runs once on the
synthetic valley of test_make_plan, with plough passes between the rows, and every field tool reads
that folder. The last test keeps the imitation equal to the real folder in what the tools read.
"""
import csv
import json
import re
import xml.etree.ElementTree as ET
from types import SimpleNamespace

import pyogrio
import pytest
from shapely.geometry import LineString

import assign_species
import common
import draw_planting
import export_guidance
import make_plan
import measure_level
import plan_io
import terrain_accuracy
from plan_folder import finished_plan
from test_make_plan import site, terrain


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def layer(path, name):
    return pyogrio.read_dataframe(path, layer=name)


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    """One real planner run. The plan under test passed its checks and has plough passes and a
    do-not-rip stretch; the planner's own rows and tree table come along."""
    base = tmp_path_factory.mktemp("planner")
    terrain(base)
    folder = base / "out"
    assert make_plan.main([str(site(base, rip_between_rows_m=8)), "--out", str(folder), "--workers", "2"]) == 0
    summary = read_json(folder / "result" / "plan.json")
    info = next(p for p in summary["plans"]
                if p["ok"] and {"passes.gpkg", "no-rip.gpkg"} <= set(p["file_sha256"]))
    source = folder / "plans" / info["id"]
    return SimpleNamespace(
        folder=folder, summary=summary, info=info, source=source, name=info["family"],
        rows=layer(source / "pattern.gpkg", "rows"), passes=layer(source / "passes.gpkg", "passes"),
        trees=read_csv(folder / "result" / f"{info['family']}-trees.csv"))


def arguments(run, out, *more):
    return [str(run.folder), "--plan", run.info["id"], "--out", str(out), *more]


def tree_places(table):
    return {(t["row"], int(t["tree"])): (t["x"], t["y"], t["lon"], t["lat"]) for t in table}


def test_plan_io_numbers_the_planners_rows_and_trees(run, tmp_path):
    assert plan_io.main(arguments(run, tmp_path)) == 0
    table = read_csv(tmp_path / f"{run.name}-row-numbers.csv")
    assert [int(t["row_no"]) for t in table] == list(range(1, run.info["rows"] + 1))
    assert sorted(t["row"] for t in table) == sorted(run.rows.id) and len(run.rows) == run.info["rows"]
    assert sum(int(t["trees"]) for t in table) == run.info["trees"] == len(run.trees)
    plan = plan_io.load(run.folder, run.info["id"])
    found = plan.trees()
    assert {(t.row, t.tree): (f"{t.x:.2f}", f"{t.y:.2f}", f"{t.lon:.7f}", f"{t.lat:.7f}")
            for t in found.itertuples()} == tree_places(run.trees)
    assert len(plan.passes) == len(run.passes) and len(plan.do_not_rip) > 0
    # Without --plan the recommended plan of the run is read.
    assert plan_io.load(run.folder).id == run.summary["recommended"]


def test_export_guidance_writes_one_line_per_row_and_pass(run, tmp_path):
    assert export_guidance.main(arguments(run, tmp_path)) == 0
    out = tmp_path / f"{run.name}-guidance"
    for file in ("rows/TASKDATA/TASKDATA.XML", "passes/TASKDATA/TASKDATA.XML", "README.txt", "guidance.json",
                 *(f"shapefile/{name}.shp" for name in ("rows", "passes", "boundary", "do_not_rip"))):
        assert (out / file).stat().st_size > 0, file
    info = read_json(out / "guidance.json")
    rows, passes = info["rows"]["names"], info["passes"]["names"]
    # Rows stay whole: one line each. A pass can be cut at a stretch into lines with a letter.
    assert info["rows"]["lines"] == len(rows) == run.info["rows"]
    assert sorted(x["source"] for x in rows) == sorted(run.rows.id)
    gone = {x["source"] for x in info["dropped"]}
    sources = {x["source"] for x in passes}
    assert sources | gone == set(run.passes.id) and len(sources | gone) == len(run.passes)
    pieces = len(passes) - len(sources)
    assert pieces > 0 and info["flagged_rows"]    # the real stretches cut passes and run along rows
    assert info["rows"]["lines"] + info["passes"]["lines"] == len(run.rows) + len(run.passes) - len(gone) + pieces
    for kind in ("rows", "passes"):
        groups = ET.parse(out / kind / "TASKDATA" / "TASKDATA.XML").getroot().findall("./PFD/GGP")
        assert len(groups) == info[kind]["lines"] == len(layer(out / "shapefile" / f"{kind}.shp", kind))


@pytest.fixture(scope="module")
def species(run, tmp_path_factory):
    """The run of assign_species: the template, filled in, then applied. Output: its output folder."""
    out = tmp_path_factory.mktemp("species")
    file = out / "species.json"
    assert assign_species.main(arguments(run, out, "--template", str(file))) == 0
    content = read_json(file)
    assert len(content["rows"]) == run.info["rows"]
    content["species"] = {"QR": {"name": "Quercus robur"}, "CA": {"name": "Corylus avellana"}}
    content["rows"] = {no: ["QR", "CA", "CA"] for no in content["rows"]}
    file.write_text(json.dumps(content), encoding="utf-8")
    assert assign_species.main(arguments(run, out, "--species", str(file))) == 0
    return out


def test_assign_species_names_every_tree_of_the_planners_table(run, species):
    table = read_csv(species / f"{run.name}-species.csv")
    assert len(table) == run.info["trees"] and tree_places(table) == tree_places(run.trees)
    listing = read_csv(species / f"{run.name}-planting-list.csv")
    assert {x["species"] for x in listing} == {"QR", "CA"}
    assert sum(int(x["trees"]) for x in listing) == run.info["trees"]


def test_draw_planting_draws_every_row_and_tree(run, species, tmp_path):
    assert draw_planting.main(arguments(run, tmp_path, "--species", str(species))) == 0
    page = (tmp_path / f"{run.name}-planting.html").read_text(encoding="utf-8")
    assert page.count("<svg ") == 1 and 'class="norip"' in page
    numbers = re.findall(r'<text class="no"[^>]*>(\d+)</text>', page)
    assert {int(n) for n in numbers} == set(range(1, run.info["rows"] + 1))
    # One mark per tree, and one per species in the legend.
    assert len(re.findall(r'<path class="tree s\d+ [fo]"', page)) == run.info["trees"] + 2


def test_terrain_accuracy_reads_the_planners_rows_and_context(run, tmp_path):
    assert terrain_accuracy.main(arguments(run, tmp_path, "--vertical-accuracy", "0.1", "--basis", "synthetic")) == 0
    assert (tmp_path / f"{run.name}-accuracy.md").stat().st_size > 0
    r = read_json(tmp_path / f"{run.name}-accuracy.json")
    every = r["sideways"]["all_rows"]
    assert every["length_m"] == pytest.approx(run.info["length_m"], rel=0.001)
    assert every["median_m"] > 0 and every["share_without_terrain"] == 0
    assert 0 < r["sideways"]["guide_rows"]["length_m"] < every["length_m"]
    assert r["row_spacing_m"] == run.info["spacing_m"]
    assert r["context"]["terrain"]["source_id"] == "own"
    assert r["context"]["roughness_noise_std_m"] is not None


def test_measure_level_finds_the_level_of_every_guide_row(run, tmp_path):
    assert measure_level.main(arguments(run, tmp_path)) == 0
    table = read_csv(tmp_path / f"{run.name}-level.csv")
    assert sorted(t["row"] for t in table) == sorted(run.rows.id)
    r = read_json(tmp_path / f"{run.name}-level.json")
    guides = run.rows[run.rows.k == 0]
    assert r["guide"]["rows"] == len(guides) > 0 and r["offset"]["rows"] == run.info["rows"] - len(guides)
    assert r["guide"]["missing_samples"] == 0
    lines = layer(run.source / "pattern.gpkg", "guideline_lines")
    planned = dict(zip(lines.id, lines.level_m))
    block = dict(zip(guides.id, guides.block_id))
    assert {t["row"]: t["planned_level_m"] for t in table if t["kind"] == "guide"} == \
        {row: f"{planned[bundle]:.3f}" for row, bundle in block.items()}


# What plan_io and the tools read from result/plan.json.
SUMMARY_KEYS = ("name", "sketch", "answers", "crs", "plans", "recommended")
PLAN_KEYS = ("id", "family", "title", "ok", "config", "spacing_m", "skew_pct", "tree_spacing_m", "file_sha256")


def test_the_imitated_plan_folder_matches_the_real_one(run, project):
    at = [LineString([(0, y), (120, y)]) for y in (200, 225)]
    folder = finished_plan(project("a"), at[:1], passes=at[1:], do_not_rip=at[1:])
    made = read_json(folder / "result" / "plan.json")
    real = run.summary

    for key in SUMMARY_KEYS:
        assert type(made[key]) is type(real[key]), key
    assert set(made) <= set(real) and set(made["answers"]) <= set(real["answers"])
    entry = made["plans"][0]
    assert set(PLAN_KEYS) <= set(entry) <= set(run.info)
    assert {key: type(entry[key]) for key in entry} == {key: type(run.info[key]) for key in entry}
    # A real plan is named by its family and its drawing style; both load.
    assert run.info["config"] == f"config/{run.info['id']}.toml"
    assert run.info["id"].split("-")[0] == run.info["family"]
    assert set(entry["file_sha256"]) <= set(run.info["file_sha256"])

    # The same files, and what the tests of the tools add to an imitated folder.
    for file in (*(f"plans/long/{name}" for name in entry["file_sha256"]), "config/long.toml", "result/plan.json",
                 "data/boundary.gpkg", "data/terrain.json", "raster/work-dem.tif", "raster/valley-distance.tif",
                 "base/report/01-prepare.json"):
        assert (run.folder / file.replace("long", run.info["id"])).is_file(), file

    # The same layers, fields, field types and geometry types.
    layers = [(f"plans/long/{file}", name) for file, name in
              (("pattern.gpkg", "rows"), ("pattern.gpkg", "guideline_lines"), ("passes.gpkg", "passes"),
               ("no-rip.gpkg", "do_not_rip"))] + [("data/boundary.gpkg", "boundary")]
    for file, name in layers:
        mine, theirs = layer(folder / file, name), layer(run.folder / file.replace("long", run.info["id"]), name)
        assert set(mine.columns) <= set(theirs.columns), name
        assert {c: mine[c].dtype.kind for c in mine.columns if c != "geometry"} == \
            {c: theirs[c].dtype.kind for c in mine.columns if c != "geometry"}, name
        if name != "boundary":    # the land is a (multi)polygon either way
            assert set(theirs.geom_type) == set(mine.geom_type) == {"LineString"}, name
        assert theirs.crs.is_projected, name

    rows = run.rows
    assert set(rows["mode"]) == {common.BUNDLE_MODE}
    assert all(re.fullmatch(rf"{re.escape(r.block_id)}-k(0|[+-][1-9]\d*)(\.\d+)?", r.id) for r in rows.itertuples())
    assert rows.id.is_unique and run.passes.id.is_unique
