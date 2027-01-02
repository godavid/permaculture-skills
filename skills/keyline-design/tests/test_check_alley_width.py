"""Clear width between the drawn row lines in a finished plan."""
import json

import pytest
from shapely import LineString

import check_alley_width as aw
import plan_io
from plan_folder import finished_plan


def line(y, start=0, stop=120):
    return LineString([(start, y), (stop, y)])


def check(folder, width, setback, *args):
    return aw.main([str(folder), "--width", str(width), "--setback", str(setback), *args])


def report(folder, width, setback):
    assert check(folder, width, setback) == 0
    return json.loads((folder / "result" / "long-alley-width.json").read_text(encoding="utf-8"))


def test_bend_between_metre_marks(project):
    # The tip is 6.5 m along the bent row. Its nearest point lies inside the straight segment.
    bend = LineString([(34, 110), (36.5, 104), (39, 110)])
    folder = finished_plan(project("a"), [line(100), bend])
    plan = plan_io.load(folder)
    result = report(folder, 2.25, 1)
    assert (result["plan"], result["drawing"]) == (plan.id, plan.fingerprint)
    assert result["draft"] is False and result["rows"] == 2
    assert (result["width_m"], result["setback_m"], result["required_m"]) == (2.25, 1, 4.25)
    pair, = result["shortfalls"]
    assert (pair["distance_m"], pair["free_m"], pair["missing_m"]) == (4, 2, 0.25)
    straight, bent = sorted((pair["a"], pair["b"]), key=lambda p: p["row_no"])
    assert (straight["id"], straight["row_no"], straight["at_m"]) == ("K1-k0", 1, 36.5)
    assert (bent["id"], bent["row_no"], bent["at_m"]) == ("K1-k+1", 2, 6.5)
    assert straight["end"] is False and bent["end"] is False


def test_closest_points_at_two_row_ends(project):
    folder = finished_plan(project("a"), [line(100, 0, 50), line(104, 53, 120)])
    pair, = report(folder, 4, 1)["shortfalls"]
    assert pair["distance_m"] == 5
    assert {p["row_no"]: p["at_m"] for p in (pair["a"], pair["b"])} == {1: 50, 2: 0}
    assert pair["a"]["end"] is True and pair["b"]["end"] is True


def test_each_short_pair_once_even_across_bundles(project):
    rows = {"K1": [line(100), line(104)], "K2": [line(101), line(120)]}
    result = report(finished_plan(project("a"), rows), 3, 1)
    pairs = [sorted((p["a"]["row_no"], p["b"]["row_no"])) for p in result["shortfalls"]]
    assert sorted(pairs) == [[1, 2], [1, 3], [2, 3]]
    closest = result["closest"]
    assert {closest["a"]["row_no"], closest["b"]["row_no"]} == {1, 3}
    # The two setbacks overlap by 1 m.
    assert (closest["distance_m"], closest["free_m"], closest["missing_m"]) == (1, 0, 4)


def test_exact_fit_and_one_micrometre_tolerance(project):
    folder = finished_plan(project("a"), [line(100), line(120), line(104)])
    wide = report(folder, 3, 0)
    assert wide["shortfalls"] == [] and wide["closest"]["distance_m"] == 4
    exact = report(folder, 4, 0)
    assert exact["shortfalls"] == []
    assert exact["closest"]["free_m"] == 4 and exact["closest"]["missing_m"] == 0
    assert report(folder, 4.0000005, 0)["shortfalls"] == []
    assert len(report(folder, 4.000002, 0)["shortfalls"]) == 1


def test_small_shortfall_stays_visible(project, capsys):
    # Saved coordinates are rounded to millimetres. Leave 3.9996 m after setbacks.
    folder = finished_plan(project("a"), [line(100), line(105)])
    assert len(report(folder, 4, .5002)["shortfalls"]) == 1
    assert "3.9996" in capsys.readouterr().out


def test_draft_needs_opt_in_and_has_its_own_output(project, tmp_path, capsys):
    folder = finished_plan(project("a"), [line(100), line(110)], ok=False)
    out = tmp_path / "elsewhere"
    assert check(folder, 4, 1, "--plan", "long") == 2
    assert check(folder, 4, 1, "--plan", "long", "--draft", "--out", str(out)) == 0
    result = json.loads((out / "draft-long-alley-width.json").read_text(encoding="utf-8"))
    assert result["draft"] is True and "DRAFT" in capsys.readouterr().out
    assert not list((folder / "result").glob("*-alley-width.json"))


def test_single_row_and_sketch_have_no_alley(project):
    folder = finished_plan(project("a"), [line(100)])
    assert check(folder, 4, 1) == 2
    summary = folder / "result" / "plan.json"
    summary.write_text(json.dumps({"sketch": True, "plans": [], "recommended": None}), encoding="utf-8")
    assert check(folder, 4, 1) == 2
    assert not list(summary.parent.glob("*-alley-width.json"))


@pytest.mark.parametrize("option", ["--width", "--setback"])
def test_both_dimensions_are_required(tmp_path, option):
    with pytest.raises(SystemExit) as error:
        aw.main([str(tmp_path), option, "1"])
    assert error.value.code == 2


def test_bad_dimensions_and_file_errors(project, tmp_path):
    folder = finished_plan(project("a"), [line(100), line(110)])
    for width in (0, -1, "nan", "inf"):
        assert check(folder, width, 1) == 1
    for setback in (-1, "nan", "inf"):
        assert check(folder, 4, setback) == 1
    assert check(tmp_path / "missing", 4, 1) == 1
    assert check(folder, 4, 1, "--out", str(folder / "result" / "plan.json")) == 1
    assert not list((folder / "result").glob("*-alley-width.json"))


def test_subsoiling_report_identifies_ripping_lines(project, capsys):
    folder = finished_plan(project("a"), [line(100), line(105)], use="subsoiling")
    result = report(folder, 4, 1)
    assert result["use"] == "subsoiling" and result["line_kind"] == "ripping_lines"
    out = capsys.readouterr().out
    assert "1 ripping line pairs below the requested width." in out
    assert "Closest pair: ripping lines 1 and 2," in out

    tree_folder = finished_plan(project("b"), [line(100), line(105)], use="silvopasture")
    tree_result = report(tree_folder, 4, 1)
    assert tree_result["use"] == "silvopasture" and tree_result["line_kind"] == "tree_rows"
    tree_out = capsys.readouterr().out
    assert "1 row pairs below the requested width." in tree_out
    assert "Closest pair: rows 1 and 2," in tree_out
