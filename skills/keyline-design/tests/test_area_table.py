"""Tests of `area_table.py`: a straight field worked out by hand, the order of the parts, excluded land,
the contract with the planting drawing, the files and bad input.

The plan folder is built by `plan_folder.finished_plan`; the landform layers and the headlands are written
here. Only synthetic geometry, in the local coordinates of the conftest `project` fixture.
"""
import csv

import pytest
from shapely.geometry import LineString, box

import area_table
import common
import plan_io
from plan_folder import finished_plan, record_files

# The field: 200 m x 100 m, three straight rows of 160 m, 25 m apart (the row spacing of the test
# configuration), and a 20 m headland at both ends.
FIELD = box(0, 100, 200, 200)
ROWS = [LineString([(20, y), (180, y)]) for y in (125, 150, 175)]
HEADLANDS = [box(0, 100, 20, 200), box(180, 100, 200, 200)]
# By hand, with 4 m strips:
#   headlands   2 x 20 x 100                       =  4000
#   tree strips 3 x 160 x 4                        =  1920
#   alleys      160 x (187.5 - 112.5) - 1920       = 10080
#   unreached   2 x 160 x 12.5                     =  4000   (the bands beside the outer rows)
BY_HAND = {"tree_strips": 1920.0, "alleys": 10080.0, "headlands": 4000.0, "unreached": 4000.0}


def field(project, *, rows=ROWS, workable=FIELD, headlands=HEADLANDS, excluded=None, **plan):
    """The run folder of one plan on the field. `excluded`: {reason: [polygons]}; None writes no such layer;
    `headlands` None writes no headland layer."""
    p = project("a")
    folder = finished_plan(p, rows, **plan)
    family = plan.get("family", "long")
    if headlands is not None:
        shapes = [common.level_geom(g) for g in headlands]
        common.write_gpkg(folder / "plans" / family / "pattern.gpkg", "headlands",
                          [{"id": f"F{i + 1}", "block_id": "K1", "area_m2": g.area} for i, g in enumerate(shapes)],
                          shapes, p.crs)
        record_files(folder, family)
    landform = folder / "base" / "landform.gpkg"
    if workable is not None:
        shape = common.level_geom(workable)
        common.write_gpkg(landform, "workable_area", [{"id": "M1", "area_m2": shape.area}], [shape], p.crs)
    if excluded is not None:
        shapes = [(reason, common.level_geom(g)) for reason, polygons in excluded.items() for g in polygons]
        common.write_gpkg(landform, "excluded_areas",
                          [{"id": f"Z{i + 1}", "reason": reason, "area_m2": g.area}
                           for i, (reason, g) in enumerate(shapes)], [g for _, g in shapes], p.crs)
    return folder


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.reader(f))


def test_a_straight_field_gives_the_areas_worked_out_by_hand(project):
    table = area_table.area_table(plan_io.load(field(project)), 4)
    assert set(table) == {"parts", "workable_m2", "excluded"}
    assert list(table["parts"]) == ["tree_strips", "alleys", "headlands", "unreached"]
    assert table["parts"] == pytest.approx(BY_HAND, abs=0.01)
    assert table["workable_m2"] == pytest.approx(20000, abs=0.01)
    assert table["excluded"] == []
    assert all(type(v) is float for v in [*table["parts"].values(), table["workable_m2"]])


def test_the_strip_width_moves_land_between_strips_and_alleys_only(project):
    table = area_table.area_table(plan_io.load(field(project)), 10)
    assert table["parts"] == pytest.approx({**BY_HAND, "tree_strips": 4800.0, "alleys": 7200.0}, abs=0.01)
    # A strip wider than the row spacing leaves no alley, and still counts no ground twice.
    table = area_table.area_table(plan_io.load(field(project)), 30)
    assert table["parts"] == pytest.approx({"tree_strips": 160 * 80.0, "alleys": 0.0, "headlands": 4000.0,
                                            "unreached": 2 * 160 * 10.0}, abs=0.01)


def test_the_alleys_follow_the_row_spacing_that_the_plan_was_drawn_with(project):
    rows = [LineString([(20, y), (180, y)]) for y in (130, 150, 170)]
    folder = field(project, rows=rows, settings={"pattern.row_spacing_m": 20})
    table = area_table.area_table(plan_io.load(folder), 4)
    assert table["parts"] == pytest.approx({"tree_strips": 1920.0, "alleys": 160 * 60 - 1920.0, "headlands": 4000.0,
                                            "unreached": 2 * 160 * 20.0}, abs=0.01)


def test_a_headland_that_overlaps_a_tree_strip_is_headland_only(project):
    # The first headland is 40 m deep: it covers the first 20 m of every row.
    folder = field(project, headlands=[box(0, 100, 40, 200), HEADLANDS[1], box(30, 90, 40, 210)])
    table = area_table.area_table(plan_io.load(folder), 4)
    assert table["parts"] == pytest.approx({"headlands": 6000.0, "tree_strips": 3 * 140 * 4.0,
                                            "alleys": 140 * 75 - 3 * 140 * 4.0, "unreached": 2 * 140 * 12.5}, abs=0.01)
    assert sum(table["parts"].values()) == pytest.approx(table["workable_m2"], abs=1e-6)
    assert table["workable_m2"] == pytest.approx(20000, abs=0.01)


def test_excluded_land_is_listed_by_reason_and_is_in_no_part(project):
    # The pond lies across the middle row and is still inside the workable layer; the wet corner is beside
    # the first row, where the land is unreached; the two wet pieces overlap by 5 m x 10 m.
    excluded = {"pond": [box(90, 140, 110, 160)], "wet": [box(50, 100, 65, 110), box(60, 100, 70, 110)]}
    table = area_table.area_table(plan_io.load(field(project, excluded=excluded)), 4)
    assert table["excluded"] == [("pond", pytest.approx(400, abs=0.01)), ("wet", pytest.approx(200, abs=0.01))]
    assert table["workable_m2"] == pytest.approx(20000 - 600, abs=0.01)
    assert table["parts"] == pytest.approx({"headlands": 4000.0, "tree_strips": 1920 - 20 * 4.0,
                                            "alleys": 10080 - (400 - 80.0), "unreached": 4000 - 200.0}, abs=0.01)
    assert sum(table["parts"].values()) == pytest.approx(table["workable_m2"], abs=1e-6)
    # The same land cut out of the workable layer beforehand gives the same table.
    cut = FIELD.difference(box(90, 140, 110, 160)).difference(box(50, 100, 70, 110))
    again = area_table.area_table(plan_io.load(field(project, workable=cut, excluded=excluded)), 4)
    assert again["parts"] == pytest.approx(table["parts"], abs=0.01) and again["excluded"] == table["excluded"]


def test_a_fully_excluded_field_is_refused_and_writes_no_table(project, tmp_path, capsys):
    # The excluded land covers the whole field: nothing is left to divide.
    folder = field(project, excluded={"pond": [FIELD]})
    with pytest.raises(plan_io.PlanError) as error:
        area_table.area_table(plan_io.load(folder), 4)
    assert error.value.code == 1 and "excluded" in str(error.value)
    assert area_table.main([str(folder), "--out", str(tmp_path / "out"), "--strip-width", "4"]) == 1
    assert "excluded" in capsys.readouterr().err and not (tmp_path / "out").exists()


def test_a_subsoiling_plan_has_no_tree_strips_and_is_refused(project, tmp_path, capsys):
    folder = field(project, use="subsoiling")
    assert area_table.main([str(folder), "--strip-width", "4", "--out", str(tmp_path / "out")]) == 1
    assert "subsoiling" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_the_contract_with_the_planting_drawing(project):
    assert list(area_table.LABELS) == ["tree_strips", "alleys", "headlands", "unreached"]
    assert all(isinstance(text, str) and text for text in area_table.LABELS.values())
    assert "not proof of eligibility for any grant" in area_table.NOTICE
    plan = plan_io.load(field(project))
    for width in (0, -4, float("nan"), float("inf"), "4", None, True):
        with pytest.raises(plan_io.PlanError) as error:
            area_table.area_table(plan, width)
        assert error.value.code == 1 and "strip width" in str(error.value)


def test_the_files_and_the_printed_table(project, tmp_path, capsys):
    folder = field(project, excluded={"pond": [box(90, 140, 110, 160)], "=wet;+1": [box(50, 100, 70, 110)]})
    assert area_table.main([str(folder), "--out", str(tmp_path / "out"), "--strip-width", "4"]) == 0
    table = read_csv(tmp_path / "out" / "long-area-table.csv")
    assert table[0] == ["part", "area_m2", "area_ha"]
    assert [row[0] for row in table[1:]] == ["tree_strips", "alleys", "headlands", "unreached", "workable",
                                             "excluded: =wet;'+1", "excluded: pond"]
    assert [float(row[1]) for row in table[1:]] == pytest.approx([1840, 9760, 4000, 3800, 19400, 200, 400], abs=0.01)
    assert all(float(row[2]) == pytest.approx(float(row[1]) / 10000, abs=0.00005) for row in table[1:])
    printed = capsys.readouterr().out
    plan = plan_io.load(folder)
    assert f"drawing {plan.fingerprint}" in printed and area_table.NOTICE in printed and "DRAFT" not in printed
    assert all(label in printed for label in area_table.LABELS.values())
    assert "4 m" in printed and "25 m" in printed and "pond" in printed
    # Without --out the table goes to the result folder of the run.
    assert area_table.main([str(folder), "--strip-width", "4"]) == 0
    assert read_csv(folder / "result" / "long-area-table.csv") == table


def test_a_failed_plan_needs_draft_and_is_marked(project, tmp_path, capsys):
    folder = field(project, ok=False)
    assert area_table.main([str(folder), "--plan", "long", "--out", str(tmp_path / "out"), "--strip-width", "4"]) == 2
    assert "--draft" in capsys.readouterr().err and not (tmp_path / "out").exists()
    assert area_table.main([str(folder), "--plan", "long", "--draft", "--out", str(tmp_path / "out"),
                            "--strip-width", "4"]) == 0
    assert "DRAFT" in capsys.readouterr().out
    assert read_csv(tmp_path / "out" / "draft-long-area-table.csv")[1][0] == "tree_strips"


def test_the_strip_width_is_never_guessed(project, tmp_path, capsys):
    folder = field(project)
    with pytest.raises(SystemExit) as stop:
        area_table.main([str(folder), "--out", str(tmp_path / "out")])
    assert stop.value.code == 2 and "--strip-width" in capsys.readouterr().err
    assert area_table.main([str(folder), "--out", str(tmp_path / "out"), "--strip-width", "0"]) == 1
    assert "strip width" in capsys.readouterr().err and not (tmp_path / "out").exists()


def test_input_that_cannot_be_read_is_an_error_not_an_empty_part(project, tmp_path, capsys):
    arguments = ["--out", str(tmp_path / "out"), "--strip-width", "4"]
    # No landform file, and one without the workable layer.
    folder = field(project, workable=None)
    assert area_table.main([str(folder), *arguments]) == 1
    assert "landform.gpkg" in capsys.readouterr().err
    folder = field(project, workable=None, excluded={"pond": [box(90, 140, 110, 160)]})
    assert area_table.main([str(folder), *arguments]) == 1
    assert "workable_area" in capsys.readouterr().err
    # A file that is not a GeoPackage by its content.
    (folder / "base" / "landform.gpkg").write_text("<VRTDataset/>", encoding="utf-8")
    assert area_table.main([str(folder), *arguments]) == 1
    assert "landform.gpkg" in capsys.readouterr().err
    # A plan without its headland layer: the turning land must not read as "none".
    folder = field(project, headlands=None)
    assert area_table.main([str(folder), *arguments]) == 1
    assert "pattern.gpkg" in capsys.readouterr().err
    # A headland layer that was changed after the run.
    folder = field(project)
    shape = common.level_geom(box(0, 100, 5, 200))
    common.write_gpkg(folder / "plans" / "long" / "pattern.gpkg", "headlands",
                      [{"id": "F1", "block_id": "K1", "area_m2": shape.area}], [shape], common.LEVEL_CRS)
    assert area_table.main([str(folder), *arguments]) == 1
    assert "checksum" in capsys.readouterr().err
    # Landform layers in another projection than the plan.
    folder = field(project)
    common.write_gpkg(folder / "base" / "landform.gpkg", "workable_area", [{"id": "M1", "area_m2": 1.0}],
                      [box(19, 47, 19.001, 47.001)], "EPSG:4326")
    assert area_table.main([str(folder), *arguments]) == 1
    assert "projection" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_a_plan_with_empty_headlands_and_no_excluded_layer(project):
    table = area_table.area_table(plan_io.load(field(project, headlands=[])), 4)
    assert table["parts"] == pytest.approx({"headlands": 0.0, "tree_strips": 1920.0, "alleys": 10080.0,
                                            "unreached": 8000.0}, abs=0.01)
    assert table["excluded"] == []
