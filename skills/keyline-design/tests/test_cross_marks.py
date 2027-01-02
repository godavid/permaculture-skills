"""cross_marks: the cross marks at the tree places and the planting years of the species file, on synthetic rows."""
import math

import numpy as np
import pytest
import shapely
from shapely import LineString, Point

import cross_marks
import plan_io
from plan_folder import finished_plan
from test_draw_planting import land, line, write_species


def wave(y, x0=0.0, x1=120.0):
    """A curved row with a vertex every 2 m: y + 3 sin(x / 20)."""
    return LineString([(x, y + 3.0 * math.sin(x / 20.0)) for x in np.arange(x0, x1 + 0.5, 2.0)])


def piece_at(row, place):
    """The straight piece of a row that holds a place, as (start, end), and the distance to its nearer end."""
    along = row.line_locate_point(place)
    coordinates = np.array(row.coords)
    steps = np.cumsum(np.r_[0.0, np.hypot(*np.diff(coordinates, axis=0).T)])
    i = min(int(np.searchsorted(steps, along, side="right")) - 1, len(coordinates) - 2)
    return coordinates[i], coordinates[i + 1], min(along - steps[i], steps[i + 1] - along)


def test_every_mark_crosses_a_curved_row_at_its_tree_at_right_angles(project):
    folder = finished_plan(project("a"), [wave(100), wave(150)], tree_spacing_m=5.0)
    plan = plan_io.load(folder)
    trees = plan.trees()
    marks = cross_marks.marks(plan, 3.0, trees)
    assert len(marks) == len(trees) > 40      # one mark per tree
    assert [(m["row_no"], m["row"], m["tree"]) for m in marks] == list(zip(trees.row_no, trees.row, trees.tree))
    rows = dict(zip(plan.rows.row_no, plan.rows.geometry))
    inside = 0
    for m, t in zip(marks, trees.itertuples()):
        row, place, mark = rows[t.row_no], Point(t.x, t.y), LineString(m["xy"])
        assert m["flags"] == [] and mark.length == pytest.approx(3.0, abs=1e-9)
        assert mark.interpolate(0.5, normalized=True).distance(place) <= 1e-9      # centred on the tree place
        meeting = shapely.shortest_line(mark, row)      # the crossing; the row's end for a tree that stands on it
        assert meeting.length <= 1e-6 and Point(meeting.coords[1]).distance(place) <= 0.01
        across = m["xy"][1] - m["xy"][0]
        # The row as it was made: its slope at local x is 3/20 cos(x / 20).
        x = t.x - plan.rows.total_bounds[0]
        tangent = np.array([1.0, 0.15 * math.cos(x / 20.0)])
        angle = math.degrees(math.acos(abs(across @ tangent) / np.hypot(*across) / np.hypot(*tangent)))
        assert abs(angle - 90.0) < 0.5
        # Inside a straight piece of the drawn row the angle is exact.
        start, end, room = piece_at(row, place)
        if room > cross_marks.DIRECTION_M:
            inside += 1
            assert abs(across @ (end - start)) / np.hypot(*across) / np.hypot(*(end - start)) < 1e-9
    assert inside > 30


def test_mark_at_a_vertex_and_at_the_ends_of_a_row(project):
    bent = LineString([(0, 100), (50, 100), (50, 150)])      # a right angle at tree 6
    folder = finished_plan(project("a"), [bent], tree_spacing_m=10.0)
    plan = plan_io.load(folder)
    marks = cross_marks.marks(plan, 2.0, plan.trees())
    assert len(marks) == 11

    def direction(m):
        v = m["xy"][1] - m["xy"][0]
        return v / np.hypot(*v)

    assert abs(direction(marks[0]) @ (1.0, 0.0)) < 1e-9 and abs(direction(marks[10]) @ (0.0, 1.0)) < 1e-9
    # At the corner the mark halves the angle: it is at right angles to the mean of the two pieces.
    assert abs(direction(marks[5]) @ (1.0, 1.0)) < 1e-9
    assert cross_marks.marks(plan, 2.0, plan.trees().iloc[0:0]) == []


def test_mark_that_touches_another_row_or_leaves_the_land_says_so(project):
    p = project("a")
    land(p, -20, 96, 140, 200)
    folder = finished_plan(p, [line(100), line(104, 0, 60), line(150)], tree_spacing_m=20.0)
    plan = plan_io.load(folder)
    trees = plan.trees()
    flags = {(m["row_no"], m["tree"]): m["flags"] for m in cross_marks.marks(plan, 10.0, trees)}
    assert len(flags) == 7 + 4 + 7
    # Row 1 (y = 100) reaches 95…105: out of the land (from 96) everywhere, over row 2 up to x = 60.
    assert flags[1, 1] == flags[1, 4] == ["touches row 2", "leaves the land"]
    assert flags[1, 5] == flags[1, 7] == ["leaves the land"]
    assert all(flags[2, tree] == ["touches row 1"] for tree in range(1, 5))
    assert all(flags[3, tree] == [] for tree in range(1, 8))
    # A mark that only reaches the other row touches it; a shorter one does not.
    assert cross_marks.marks(plan, 8.0, trees[trees.row_no == 2])[0]["flags"] == ["touches row 1"]
    assert cross_marks.marks(plan, 7.9, trees[trees.row_no == 2])[0]["flags"] == []


def test_years_of_the_species_file(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(50, 10, 40), line(60, 10, 30), line(70, 10, 30)], tree_spacing_m=10.0)
    plan = plan_io.load(folder)
    trees = plan.trees()      # 4 + 3 + 3
    result, file = folder / "result", folder / "result" / "long-species.csv"
    assert cross_marks.read_species(result, "long", trees) is None
    write_species(folder, ["OAK"] * 10, {"OAK": "Oak"})
    codes, names, years = cross_marks.read_species(result, "long", trees)
    assert codes == ["OAK"] * 10 and names == {"OAK": "Oak"} and years is None
    with pytest.raises(plan_io.PlanError, match="no column year") as refused:
        cross_marks.rows_of_year(years, trees, "2027", file)
    assert refused.value.code == 1

    write_species(folder, ["OAK", "WAL"] * 5, {"OAK": "Oak", "WAL": "Walnut"}, years={1: "2028", 2: "2027", 3: "2028"})
    codes, names, years = cross_marks.read_species(result, "long", trees)
    assert years == ["2028"] * 4 + ["2027"] * 3 + ["2028"] * 3
    assert cross_marks.rows_of_year(years, trees, "2028", file) == {1, 3}
    assert cross_marks.rows_of_year(years, trees, "2027", file) == {2}
    with pytest.raises(plan_io.PlanError, match=r"No row of the year 2026 .*: 2027, 2028\.") as refused:
        cross_marks.rows_of_year(years, trees, "2026", file)
    assert refused.value.code == 1
    # The list of one year names what the whole list does not.
    (result / "long-planting-list-2027.csv").write_text("species,name,trees,rows\nWAL,Black walnut,1,2\nASH,Ash,0,\n",
                                                        encoding="utf-8")
    assert cross_marks.read_species(result, "long", trees)[1] == {"OAK": "Oak", "WAL": "Walnut"}
    assert cross_marks.read_species(result, "long", trees, "2027")[1] == {"OAK": "Oak", "WAL": "Black walnut",
                                                                           "ASH": "Ash"}


@pytest.mark.parametrize("old, new, said", [
    (",2027\n", ",27\n", "row 2"), (",2027\n", ",\n", "row 2"), (",2027\n", ",2029\n", "row 2"),
    (",2028\n", ", 2028 \n", None)], ids=["two digits", "empty", "two years in a row", "spaces"])
def test_year_that_is_not_one_year_of_four_digits_per_row_is_refused(project, old, new, said):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(50, 10, 40), line(60, 10, 30)], tree_spacing_m=10.0)
    trees = plan_io.load(folder).trees()
    write_species(folder, ["OAK"] * 7, {"OAK": "Oak"}, years={1: "2028", 2: "2027"})
    file = folder / "result" / "long-species.csv"
    file.write_text(file.read_text(encoding="utf-8").replace(old, new, 1), encoding="utf-8")
    if said is None:
        assert cross_marks.read_species(folder / "result", "long", trees)[2] == ["2028"] * 4 + ["2027"] * 3
        return
    with pytest.raises(plan_io.PlanError, match=said):
        cross_marks.read_species(folder / "result", "long", trees)


def test_options_are_checked():
    assert cross_marks.year_of("2027") == "2027" and cross_marks.length_of("2.5") == 2.5
    assert cross_marks.length_of("250", "--strip-width", math.inf) == 250.0
    for text in ("27", "20270", "year", "2027.0", " 2027", ""):
        with pytest.raises(plan_io.PlanError, match="four digits"):
            cross_marks.year_of(text)
    for text in ("0", "-1", "nan", "inf", "wide", "100.5", ""):
        with pytest.raises(plan_io.PlanError, match="--cross-marks"):
            cross_marks.length_of(text)
    with pytest.raises(plan_io.PlanError, match="--strip-width needs a length in metres above 0; got"):
        cross_marks.length_of("inf", "--strip-width", math.inf)
