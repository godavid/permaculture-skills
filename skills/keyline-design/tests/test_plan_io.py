"""plan_io: row numbers, checked plan files, refusals and safe output, on synthetic run folders."""
import csv
import hashlib
import json
import re

import pytest
from shapely import LineString

import common as k
import plan_io
from plan_folder import finished_plan, listener, record_files


def line(y, x0=0.0, x1=120.0):
    return LineString([(x0, y), (x1, y)])


def files(folder):
    return {str(f.relative_to(folder)): hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(folder.rglob("*")) if f.is_file()}


def edit_summary(folder, **changes):
    file = folder / "result" / "plan.json"
    file.write_text(json.dumps({**json.loads(file.read_text(encoding="utf-8")), **changes}), encoding="utf-8")


def test_numbers_follow_bundle_k_and_piece(project):
    rows = {"K10": [line(300), line(325), line(350)],
            "K2": [line(100), line(150, 0, 50), line(150, 70, 120), line(125)]}
    folder = finished_plan(project("a"), rows, k={"K10": [1, -1, 0], "K2": [1, -1, -1, 0]})
    plan = plan_io.load(folder)
    assert list(plan.rows.columns) == ["row_no", "id", "block_id", "mode", "k", "length_m", "geometry"]
    assert plan.rows.row_no.tolist() == [1, 2, 3, 4, 5, 6, 7]
    # As text K10 sorts before K2 and "+1" before "-1": the numbers must not follow the text.
    assert plan.rows.id.tolist() == ["K2-k-1", "K2-k-1.2", "K2-k0", "K2-k+1", "K10-k-1", "K10-k0", "K10-k+1"]
    assert plan.rows.id.tolist() != sorted(plan.rows.id)
    assert plan.rows.geometry.iloc[1].equals(k.level_geom(line(150, 70, 120)))
    assert plan.rows.crs.to_epsg() == 23700


def test_same_folder_gives_same_numbers_and_fingerprint(project):
    p = project("a")
    folder = finished_plan(p, {"K1": [line(100), line(125)], "K2": [line(300)]})
    first, again = plan_io.load(folder), plan_io.load(folder)
    assert first.rows.id.tolist() == again.rows.id.tolist()
    assert re.fullmatch(r"[0-9a-f]{12}", first.fingerprint)
    assert first.fingerprint == again.fingerprint
    finished_plan(p, {"K1": [line(100), line(126)], "K2": [line(300)]})
    assert plan_io.load(folder).fingerprint != first.fingerprint


def test_trees_on_a_12_m_row(project):
    folder = finished_plan(project("a"), [line(100, 10, 22), line(125, 0, 4)])
    plan = plan_io.load(folder)
    trees = plan.trees()
    assert list(trees.columns) == ["row_no", "row", "tree", "x", "y", "lon", "lat"]
    first = trees[trees.row_no == 1]
    assert first.row.tolist() == ["K1-k0"] * 3 and first.tree.tolist() == [1, 2, 3]
    east, north = k.level_coords(10.0, 100.0)
    assert first.x.tolist() == pytest.approx([east, east + 5, east + 10])
    assert first.y.tolist() == pytest.approx([north] * 3)
    assert trees[trees.row_no == 2].tree.tolist() == [1]
    assert trees.lon.between(5, 35).all() and trees.lat.between(40, 55).all()


def test_subsoiling_has_no_trees(project):
    folder = finished_plan(project("a"), [line(100)], use="subsoiling")
    plan = plan_io.load(folder)
    assert plan.use == "subsoiling"
    assert plan.trees().empty
    assert list(plan.trees().columns) == ["row_no", "row", "tree", "x", "y", "lon", "lat"]


def test_failed_plan_needs_draft(project):
    folder = finished_plan(project("a"), [line(100)], ok=False)
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(folder, "long")
    assert error.value.code == 2
    plan = plan_io.load(folder, "long", draft=True)
    assert (plan.ok, plan.draft, plan.name) == (False, True, "draft-long")
    assert plan.label.startswith("DRAFT ")


def test_passed_plan_is_no_draft_even_when_asked(project):
    folder = finished_plan(project("a"), [line(100)])
    plan = plan_io.load(folder, draft=True)
    assert (plan.ok, plan.draft, plan.name, plan.family, plan.id) == (True, False, "long", "long", "long")
    assert plan.label == "Test site – Long rows"
    assert plan.summary["recommended"] == "long" and plan.info["config"] == "config/long.toml"
    assert plan.tree_spacing_m == 5.0 and plan.use == "silvopasture"
    assert plan.folder == folder
    assert plan.boundary.equals(k.synthetic_boundary())


def test_absent_layers_are_empty(project):
    plan = plan_io.load(finished_plan(project("a"), [line(100)]))
    assert len(plan.passes) == 0 and len(plan.do_not_rip) == 0
    assert plan.passes.geometry.empty and plan.do_not_rip.crs == plan.rows.crs


def test_present_layers_are_read(project):
    folder = finished_plan(project("a"), [line(100), line(125)], passes=[line(112)],
                           do_not_rip=[line(100, 40, 60), line(125, 10, 20)], level_m=123.5,
                           settings={"pattern.row_spacing_m": 18.0})
    plan = plan_io.load(folder)
    assert plan.passes.id.tolist() == ["m0001"] and plan.passes.length.tolist() == pytest.approx([120.0])
    assert len(plan.do_not_rip) == 2
    assert k.value(plan.config, "pattern.row_spacing_m") == 18.0
    guides = k.read_gpkg(folder / "plans/long/pattern.gpkg", "guideline_lines")
    assert guides.id.tolist() == ["K1"] and guides.level_m.tolist() == [123.5]


def test_unreadable_layers_give_code_1(project):
    folder = finished_plan(project("a"), [line(100), line(125)], passes=[line(112)], do_not_rip=[line(100, 40, 60)])
    plan = plan_io.load(folder)
    (folder / "plans/long/passes.gpkg").write_text("not a GeoPackage", encoding="utf-8")
    (folder / "plans/long/no-rip.gpkg").write_text("not a GeoPackage", encoding="utf-8")
    (folder / "data/boundary.gpkg").unlink()
    for layer in ("passes", "do_not_rip", "boundary"):
        with pytest.raises(plan_io.PlanError) as error:
            getattr(plan, layer)
        assert error.value.code == 1 and "cannot be read" in str(error.value)


LISTED = [("passes.gpkg", "passes"), ("no-rip.gpkg", "do_not_rip")]


def with_layers(project):
    return finished_plan(project("a"), [line(100), line(125)], passes=[line(112)], do_not_rip=[line(100, 40, 60)])


def code_1(read, name):
    with pytest.raises(plan_io.PlanError) as error:
        read()
    assert error.value.code == 1 and name in str(error.value)


@pytest.mark.parametrize("name, layer", LISTED)
def test_a_listed_file_that_is_missing_is_code_1(project, name, layer):
    folder = with_layers(project)
    (folder / "plans/long" / name).unlink()
    code_1(lambda: getattr(plan_io.load(folder), layer), name)


@pytest.mark.parametrize("name, layer", LISTED)
def test_a_listed_file_without_its_layer_is_code_1(project, name, layer):
    folder = with_layers(project)
    file = folder / "plans/long" / name
    file.unlink()
    k.write_gpkg(file, "something_else", [{"id": "1"}], [k.level_geom(line(100))], k.read_gpkg(
        folder / "plans/long/pattern.gpkg", "rows").crs)
    record_files(folder)    # the checksum fits: only the layer is wrong
    code_1(lambda: getattr(plan_io.load(folder), layer), name)


@pytest.mark.parametrize("name, layer", LISTED)
def test_a_listed_file_that_changed_after_the_run_is_code_1(project, name, layer):
    p = project("a")
    other = finished_plan(p, [line(100)], family="water", passes=[line(150)], do_not_rip=[line(100, 70, 80)])
    folder = finished_plan(p, [line(100)], passes=[line(112)], do_not_rip=[line(100, 40, 60)])
    (folder / "plans/long" / name).write_bytes((other / "plans/water" / name).read_bytes())    # readable, but not ours
    code_1(lambda: getattr(plan_io.load(folder, "long"), layer), name)


def test_changed_rows_are_code_1_at_load(project):
    folder = with_layers(project)
    k.write_gpkg(folder / "plans/long/pattern.gpkg", "added_later", [{"id": "1"}], [k.level_geom(line(100))],
                 plan_io.load(folder).rows.crs)
    code_1(lambda: plan_io.load(folder), "pattern.gpkg")
    with pytest.raises(plan_io.PlanError, match="Opening the file in a GIS program can be enough"):
        plan_io.load(folder)


def test_a_plan_without_the_list_of_its_files_is_code_1(project):
    folder = with_layers(project)
    plans = json.loads((folder / "result/plan.json").read_text(encoding="utf-8"))["plans"]
    del plans[0]["file_sha256"]    # without the list nobody knows whether the plan has restrictions
    edit_summary(folder, plans=plans)
    code_1(lambda: plan_io.load(folder), "file_sha256")


def test_a_file_that_is_not_listed_is_no_part_of_the_plan(project):
    p = project("a")
    folder = finished_plan(p, [line(100)])
    assert set(plan_io.load(folder).info["file_sha256"]) == {"pattern.gpkg"}
    other = finished_plan(p, [line(100)], family="water", passes=[line(150)], do_not_rip=[line(100, 70, 80)])
    for name, _ in LISTED:
        (folder / "plans/long" / name).write_bytes((other / "plans/water" / name).read_bytes())
    plan = plan_io.load(folder, "long")
    assert len(plan.passes) == 0 and len(plan.do_not_rip) == 0


def test_the_same_family_replaces_the_plan(project):
    p = project("a")
    finished_plan(p, [line(100), line(125)], passes=[line(112)], do_not_rip=[line(100, 40, 60)])
    folder = finished_plan(p, [line(100)])
    plan = plan_io.load(folder)
    assert len(plan.rows) == 1 and len(plan.passes) == 0 and len(plan.do_not_rip) == 0
    assert [x["id"] for x in plan.summary["plans"]] == ["long"]


def test_a_second_family_adds_a_plan(project):
    p = project("a")
    finished_plan(p, [line(100)])
    folder = finished_plan(p, [line(200), line(225)], family="water", ok=False)
    assert plan_io.load(folder).id == "long"
    assert len(plan_io.load(folder, "water", draft=True).rows) == 2
    assert [x["id"] for x in plan_io.load(folder).summary["plans"]] == ["long", "water"]


def test_error_codes(project, tmp_path):
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(tmp_path)
    assert error.value.code == 1 and "plan.json" in str(error.value)
    folder = finished_plan(project("a"), [line(100)])
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(folder, "wide")
    assert error.value.code == 1 and "long" in str(error.value)
    (folder / "plans/long/pattern.gpkg").unlink()
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(folder)
    assert error.value.code == 1
    edit_summary(folder, recommended=None)
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(folder)
    assert error.value.code == 2
    edit_summary(folder, sketch=True, plans=[])
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(folder)
    assert error.value.code == 2


def test_main_prints_and_writes_the_numbers(project, capsys):
    folder = finished_plan(project("a"), {"K10": [line(300)], "K2": [line(100, 0, 12), line(125)]})
    before = files(folder)
    assert plan_io.main([str(folder)]) == 0
    out = capsys.readouterr().out
    assert out.index("K2-k0") < out.index("K2-k+1") < out.index("K10-k0")
    with open(folder / "result" / "long-row-numbers.csv", newline="", encoding="utf-8") as f:
        table = list(csv.reader(f))
    assert table[0] == ["row_no", "row", "bundle", "k", "length_m", "trees"]
    assert table[1:] == [["1", "K2-k0", "K2", "0", "12.00", "3"], ["2", "K2-k+1", "K2", "1", "120.00", "25"],
                         ["3", "K10-k0", "K10", "0", "120.00", "25"]]
    after = files(folder)
    assert {name: after[name] for name in before} == before
    assert set(after) - set(before) == {"result/long-row-numbers.csv"}


def test_main_out_and_exit_codes(project, capsys, tmp_path):
    folder = finished_plan(project("a"), [line(100)], family="water", ok=False)
    assert plan_io.main([str(folder), "--plan", "water"]) == 2
    assert capsys.readouterr().err.startswith("Error: ")
    assert plan_io.main([str(folder), "--plan", "nothing"]) == 1
    assert capsys.readouterr().err.startswith("Error: ")
    assert plan_io.main([str(folder), "--plan", "water", "--draft", "--out", str(tmp_path / "field")]) == 0
    assert (tmp_path / "field" / "draft-water-row-numbers.csv").is_file()
    assert "DRAFT" in capsys.readouterr().out
    a = plan_io.parser("A field tool.").parse_args(["somewhere"])
    assert (a.folder, a.plan, a.draft, a.out) == ("somewhere", None, False, None)


@pytest.mark.parametrize("content", ["[]", "{}", '{"sketch": false, "recommended": "long", "plans": [{"id": "long"}]}'])
def test_summary_of_another_shape_is_code_1(project, capsys, content):
    folder = finished_plan(project("a"), [line(100)])
    (folder / "result" / "plan.json").write_text(content, encoding="utf-8")
    assert plan_io.main([str(folder)]) == 1
    assert "plan.json" in capsys.readouterr().err


def test_configuration_that_is_no_text_is_code_1(project):
    folder = finished_plan(project("a"), [line(100)])
    (folder / "config" / "long.toml").write_bytes(b"\xff\xfe")
    with pytest.raises(plan_io.PlanError) as error:
        plan_io.load(folder).config
    assert error.value.code == 1 and "long.toml" in str(error.value)


def test_files_are_written_together_or_not_at_all(tmp_path):
    plan_io.write_files(tmp_path / "out", {"a.csv": "one", "b.csv": "two"})
    (tmp_path / "out" / "b.csv").unlink()
    (tmp_path / "out" / "b.csv").mkdir()      # the second target cannot be replaced
    for files_of_run in ({"a.csv": "new", "b.csv": "new"}, {"c.csv": "new", "b.csv": "new"}, {"a.csv": "\ud800"}):
        with pytest.raises(plan_io.PlanError) as error:
            plan_io.write_files(tmp_path / "out", files_of_run)
        assert error.value.code == 1 and "cannot be written" in str(error.value)
        assert sorted(f.name for f in (tmp_path / "out").iterdir()) == ["a.csv", "b.csv"]
        assert (tmp_path / "out" / "a.csv").read_text(encoding="utf-8") == "one"


def test_output_that_cannot_be_written_is_code_1(project, capsys):
    folder = finished_plan(project("a"), [line(100)])
    (folder / "taken").write_text("a file, not a folder", encoding="utf-8")
    assert plan_io.main([str(folder), "--out", str(folder / "taken")]) == 1
    error = capsys.readouterr().err
    assert error.startswith("Error: ") and "cannot be written" in error and "taken" in error


@pytest.mark.parametrize("key", ["id", "family"])
@pytest.mark.parametrize("name", ["../../outside", "/outside", "..", "a\\b", "a\x1b[2J", ""])
def test_a_plan_name_that_is_no_plain_name_is_refused(project, tmp_path, key, name):
    # The names become folder and file names: one with a path in it would leave the output folder.
    folder = finished_plan(project("a"), [line(100)])
    plans = json.loads((folder / "result/plan.json").read_text(encoding="utf-8"))["plans"]
    plans[0][key] = name
    edit_summary(folder, plans=plans, recommended=plans[0]["id"] or "long")
    code_1(lambda: plan_io.load(folder), "plan.json")


def test_a_link_beside_the_output_is_not_followed(tmp_path):
    outside, out = tmp_path / "outside.txt", tmp_path / "out"
    outside.write_text("mine", encoding="utf-8")
    out.mkdir()
    (out / ".a.csv.part").symlink_to(outside)
    (out / "a.csv").symlink_to(outside)
    plan_io.write_files(out, {"a.csv": "new"})
    assert outside.read_text(encoding="utf-8") == "mine"
    assert (out / "a.csv").read_text(encoding="utf-8") == "new" and not (out / "a.csv").is_symlink()
    assert [f.name for f in out.iterdir()] == ["a.csv"]


@pytest.mark.parametrize("text", ["=1+1", "+1+1", "-1+1", "@SUM(1)", "\t=1+1", ' "=1+1', "Oak;=1+1", 'Oak; "@SUM(1)'])
def test_no_csv_cell_starts_a_formula(text):
    (cell, number, negative), = csv.reader(plan_io.csv_text([[text, "-0.0123", -2]]).splitlines())
    # A spreadsheet with the semicolon as separator cuts the line there, whatever the quotes say.
    assert not any(re.match(r'[\s"]*[=+@-]', part) for part in cell.split(";")), cell
    assert plan_io.plain(cell) == text
    assert (number, negative) == ("-0.0123", "-2")      # numbers stay numbers


def test_control_characters_reach_no_output(project, capsys):
    p = project("a")
    folder = finished_plan(p, [line(100)], passes=[line(112)])
    edit_summary(folder, name="Site\x1b]0;title\x07\n# Heading")
    plan = plan_io.load(folder)
    assert plan.site == "Site]0;title# Heading" and plan.label.startswith(plan.site)
    assert str(plan_io.PlanError("a\x1b[2J\nb", 1)) == "a?[2J\nb"
    k.write_gpkg(folder / "plans/long/passes.gpkg", "passes", [{"id": "m1\x1b[2J", "length_m": 1.0}],
                 [k.level_geom(line(112))], p.crs)
    record_files(folder)
    code_1(lambda: plan_io.load(folder).passes, "control character")
    folder = finished_plan(p, {"K1\x1b[2J": [line(100)]})
    code_1(lambda: plan_io.load(folder), "control character")


def test_setting_is_the_value_the_plan_was_drawn_with(project):
    p = project("a")
    # The planner's own graded trial: the skew went to the drawing on the command line, not into the file.
    plan = plan_io.load(finished_plan(p, [line(100)], skew_pct=0.2))
    assert k.value(plan.config, "guidelines.skew_pct") == 0
    assert plan.setting("guidelines.skew_pct") == 0.2
    assert plan.setting("pattern.row_spacing_m") == plan.info["spacing_m"]
    assert plan.setting("metrics.window_m") == k.value(plan.config, "metrics.window_m")    # any other key
    # A skew that the expert fixed is in the configuration file and in the entry.
    folder = finished_plan(p, [line(100)], settings={"guidelines.skew_pct": 0.5})
    plan = plan_io.load(folder)
    assert plan.info["skew_pct"] == 0.5 and plan.setting("guidelines.skew_pct") == 0.5
    # The wide family is drawn with a wider spacing than its configuration file says.
    plans = json.loads((folder / "result/plan.json").read_text(encoding="utf-8"))["plans"]
    plans[0]["spacing_m"] = 33.0
    del plans[0]["skew_pct"]    # an entry without the key: the configuration
    edit_summary(folder, plans=plans)
    plan = plan_io.load(folder)
    assert plan.setting("pattern.row_spacing_m") == 33.0 != k.value(plan.config, "pattern.row_spacing_m")
    assert plan.setting("guidelines.skew_pct") == 0.5
    for bad in (-0.2, float("nan"), "0.2", True):
        plans[0]["skew_pct"] = bad
        edit_summary(folder, plans=plans)
        code_1(lambda: plan_io.load(folder).setting("guidelines.skew_pct"), "skew_pct")


def test_absurd_lengths_and_spacings_are_refused(project):
    p = project("a")
    folder = finished_plan(p, [line(100)])
    for spacing in (1e-13, 0, -5, float("nan"), "5"):
        plans = json.loads((folder / "result/plan.json").read_text(encoding="utf-8"))["plans"]
        plans[0]["tree_spacing_m"] = spacing
        edit_summary(folder, plans=plans)
        code_1(lambda: plan_io.load(folder).trees(), "tree spacing")
    folder = finished_plan(p, [line(100)], passes=[line(112, 0, 1e15)])
    code_1(lambda: plan_io.load(folder).passes, "km")
    folder = finished_plan(p, [line(100, 0, 1e15)], level_m=100.0)
    code_1(lambda: plan_io.load(folder), "km")


def test_a_file_that_only_claims_to_be_a_geopackage_is_not_opened(project):
    # GDAL goes by the content: this description would send it to a web server.
    folder = finished_plan(project("a"), [line(100)], passes=[line(112)])
    with listener() as (address, asked):
        for file, layer in (("data/boundary.gpkg", "boundary"), ("plans/long/passes.gpkg", "passes")):
            (folder / file).write_text(
                f'<OGRVRTDataSource><OGRVRTLayer name="{layer}"><SrcDataSource>/vsicurl/{address}/{layer}.gpkg'
                f'</SrcDataSource><SrcLayer>{layer}</SrcLayer></OGRVRTLayer></OGRVRTDataSource>', encoding="utf-8")
            record_files(folder)
            code_1(lambda: getattr(plan_io.load(folder), layer), "not a GeoPackage")
    assert asked == []
