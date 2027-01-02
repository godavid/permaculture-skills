"""draw_planting: sheet size and scale, row numbers, legend and refusals of the printed drawing, on synthetic rows."""
import csv
import hashlib
import json
import math
import re
import sys
from types import SimpleNamespace

import pytest
from shapely import LineString, Point, box

import common as k
import draw_planting
import plan_io
from plan_folder import finished_plan

SPECIES_HEADER = ["row_no", "row", "tree", "species", "x", "y", "lon", "lat"]
LIST_HEADER = ["species", "name", "trees", "rows"]


def line(y, x0=0.0, x1=120.0):
    return LineString([(x0, y), (x1, y)])


def land(p, x0, y0, x1, y1):
    """Replace the 478 m x 498 m land of the fixture with a smaller rectangle (local coordinates)."""
    k.write_gpkg(p.root_dir / "data" / "boundary.gpkg", "boundary", [{"id": "H1"}],
                 [k.level_geom(box(x0, y0, x1, y1))], p.crs)


def draw(folder, *arguments):
    return draw_planting.main([str(folder), *map(str, arguments)])


def page(folder, name="long"):
    return (folder / "result" / f"{name}-planting.html").read_text(encoding="utf-8")


def sheets(html):
    return re.findall(r"<svg\b.*?</svg>", html, flags=re.S)


def write_species(folder, codes, names, shift=0.0, name="long", years=None):
    """The two files of the species tool, written by hand: one code per tree of the plan, in the
    order of Plan.trees(); "" leaves the position empty. years ({row number: year}) adds the column
    `year`, as the species tool does when the assignment has years."""
    trees = plan_io.load(folder, draft=True).trees()
    with open(folder / "result" / f"{name}-species.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(SPECIES_HEADER + (["year"] if years else []))
        for t, code in zip(trees.itertuples(), codes, strict=True):
            writer.writerow([t.row_no, t.row, t.tree, code, f"{t.x + shift:.3f}", f"{t.y:.3f}",
                             f"{t.lon:.7f}", f"{t.lat:.7f}"] + ([years[t.row_no]] if years else []))
    with open(folder / "result" / f"{name}-planting-list.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(LIST_HEADER)
        for code, title in names.items():
            writer.writerow([code, title, codes.count(code), "1"])


def test_sheet_is_the_paper_in_millimetres(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60), line(80)])
    assert draw(folder) == 0
    html = page(folder)
    assert len(sheets(html)) == 1
    assert 'width="420mm" height="297mm" viewBox="0 0 420 297"' in html      # A3, landscape
    assert "@page{size:420mm 297mm;margin:0}" in html
    assert "Scale 1:500" in html          # 120 m on a 334 mm wide map: 1:250 is too large, 1:500 fits
    assert "Sheet 1 of 1" in html and "Key of sheets" not in html
    assert draw(folder) == 0
    assert page(folder) == html           # no date or time: the same input gives the same file

    assert draw(folder, "--paper", "A4", "--portrait") == 0
    html = page(folder)
    assert 'width="210mm" height="297mm" viewBox="0 0 210 297"' in html
    assert "@page{size:210mm 297mm;margin:0}" in html
    assert "Scale 1:1000" in html         # the map is 124 mm wide: 120 m needs 1:1000


def test_100_m_row_measures_200_mm_at_1_500(project):
    p = project("a")
    land(p, -10, 50, 130, 150)
    folder = finished_plan(p, [line(100, 10, 110)])
    assert draw(folder, "--scale", 500) == 0
    html = page(folder)
    assert len(sheets(html)) == 1
    (d,) = re.findall(r'<path class="row" d="([^"]+)"', html)
    points = [(float(x), float(y)) for x, y in re.findall(r"(-?\d+\.?\d*) (-?\d+\.?\d*)", d)]
    length = sum(math.dist(a, b) for a, b in zip(points, points[1:]))
    assert length == pytest.approx(200.0, abs=0.01)
    assert "Scale 1:500" in html
    assert "20 m = 40 mm on paper" in html
    assert "Print at 100 %" in html
    assert '<rect class="bar" ' in html and 'width="40.000"' in html


def test_default_is_the_largest_standard_scale_that_fits(project):
    folder = finished_plan(project("a"), [line(100)])
    assert draw(folder) == 0
    html = page(folder)
    assert len(sheets(html)) == 1
    assert "Scale 1:2000" in html         # 498 m on a 277 mm high map: 1:1000 is too large


def test_every_row_number_at_both_ends(project):
    rows = {"K10": [line(300), line(325), line(350)], "K2": [line(100), line(150, 0, 50), line(150, 70, 120)]}
    folder = finished_plan(project("a"), rows, k={"K10": [1, -1, 0], "K2": [1, -1, -1]}, tree_spacing_m=10.0,
                           do_not_rip=[line(300, 40, 60)])
    plan = plan_io.load(folder)
    assert draw(folder) == 0
    html = page(folder)
    assert plan.rows.row_no.tolist() == [1, 2, 3, 4, 5, 6]
    for number in plan.rows.row_no:
        assert html.count(f'<text class="no" x=') >= 12
        assert len(re.findall(rf'<text class="no" [^>]*>{number}</text>', html)) == 2
    assert html.count('<path class="row" ') == 6
    assert html.count('<circle class="start" ') == 6 + 1          # one per row and one in the legend
    assert html.count('<path class="tree ') == len(plan.trees()) + 1
    assert "Species are not assigned" in html
    for part in ('<path class="boundary" ', '<path class="norip" ', '<path class="north" ', "Legend",
                 "Do not rip", "Start of row (tree 1)"):
        assert part in html
    # The number is the one of plan_io: row 1 is K2-k-1, whose first piece starts at local x = 0.
    first = re.search(r'<circle class="start" cx="([\d.]+)" cy="([\d.]+)"', html)
    near = [math.dist((float(first[1]), float(first[2])), (float(x), float(y)))
            for x, y in re.findall(r'<text class="no" x="([\d.]+)" y="([\d.]+)">1</text>', html)]
    assert min(near) < 5.0


def test_species_have_symbols_and_legend_counts(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 40), line(80, 10, 30)], tree_spacing_m=10.0)    # 4 + 3 trees
    write_species(folder, ["OAK", "WAL", "OAK", "", "OAK", "WAL", "PEAR"],
                  {"OAK": "Pedunculate oak", "WAL": "Walnut", "PEAR": "Wild pear"})
    assert draw(folder) == 0
    html = page(folder)
    for text in ("OAK – Pedunculate oak: 3", "PEAR – Wild pear: 1", "WAL – Walnut: 2"):
        assert text in html
    # Codes in sorted order get the symbols s0, s1, s2; one more of each is the legend sample.
    assert html.count('<path class="tree s0 ') == 3 + 1
    assert html.count('<path class="tree s1 ') == 1 + 1
    assert html.count('<path class="tree s2 ') == 2 + 1
    assert html.count('class="tree ') == 6 + 3          # the empty position is not drawn
    shapes = {re.search(rf'<path class="tree s{i} (\w)" d="M[\d.]+ [\d.]+([^"]+)"', html).groups() for i in range(3)}
    assert len(shapes) == 3                             # shape or filling differs, not the colour
    assert "Species are not assigned" not in html
    assert "1 position left empty" in html


def test_species_from_another_folder(project, tmp_path):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 30)], tree_spacing_m=10.0)
    write_species(folder, ["OAK", "OAK", "OAK"], {"OAK": "Oak"})
    other = tmp_path / "species"
    other.mkdir()
    for file in (folder / "result").glob("long-*.csv"):
        file.rename(other / file.name)
    assert draw(folder) == 0
    assert "Species are not assigned" in page(folder)
    assert draw(folder, "--species", other) == 0
    assert "OAK – Oak: 3" in page(folder)


def test_stale_species_are_refused(project, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 40)], tree_spacing_m=10.0)
    write_species(folder, ["OAK"] * 4, {"OAK": "Oak"}, shift=1.0)      # the rows have moved since
    assert draw(folder) == 1
    assert not (folder / "result" / "long-planting.html").exists()
    assert "species" in capsys.readouterr().err
    write_species(folder, ["OAK"] * 4, {"OAK": "Oak"})
    finished_plan(p, [line(60, 10, 50)], tree_spacing_m=10.0)          # a redraw: one tree more
    assert draw(folder) == 1
    assert not (folder / "result" / "long-planting.html").exists()


def test_failed_plan_needs_draft(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60), line(80)], ok=False)
    assert draw(folder) == 2              # nothing is recommended
    assert draw(folder, "--plan", "long") == 2
    assert not list((folder / "result").glob("*planting.html"))
    assert draw(folder, "--plan", "long", "--draft", "--scale", 250) == 0
    html = page(folder, "draft-long")
    assert len(sheets(html)) == 2
    assert all(sheet.count('<text class="draft" ') == 1 for sheet in sheets(html))
    # A quarter of the 277 mm high map. As an attribute the size would lose to the stylesheet's rule for `text`.
    assert all(re.search(r'<text class="draft" [^>]*style="font-size:69\.2px"', sheet) for sheet in sheets(html))
    passed = finished_plan(p, [line(60), line(80)])
    assert draw(passed) == 0
    assert '<text class="draft" ' not in page(passed)


def test_scale_that_does_not_fit_gives_numbered_sheets(project):
    folder = finished_plan(project("a"), [line(100), line(300, -200, 200)])
    assert draw(folder, "--scale", 500) == 0
    found = sheets(page(folder))
    assert len(found) == 12               # 478 m x 498 m in windows of 167 m x 138.5 m: 3 x 4
    for number, sheet in enumerate(found, 1):
        assert 'width="420mm" height="297mm" viewBox="0 0 420 297"' in sheet
        assert "Scale 1:500" in sheet and "20 m = 40 mm on paper" in sheet and "Print at 100 %" in sheet
        assert f"Sheet {number} of 12" in sheet
        assert "Key of sheets" in sheet
        assert sheet.count('<rect class="key') == 12 and sheet.count('<rect class="key here"') == 1
        for part in ('<path class="boundary" ', '<path class="north" ', "Legend"):
            assert part in sheet
    # The 400 m row crosses three sheets: each shows its number at both ends of its piece.
    assert sum(len(re.findall(r'<text class="no" [^>]*>2</text>', sheet)) for sheet in found) == 6


def test_windows_overlap_and_cover():
    assert draw_planting.windows((0, 0, 100, 100), 169, 138.5, 5) == [(-34.5, -19.25, 134.5, 119.25)]
    found = draw_planting.windows((0, 0, 478, 498), 167, 138.5, 5)
    assert len(found) == 12
    assert all(e1 - e0 == pytest.approx(167) and n1 - n0 == pytest.approx(138.5) for e0, n0, e1, n1 in found)
    assert found[0][0] <= 0 and found[0][3] >= 498 and found[-1][2] >= 478 and found[-1][1] <= 0
    assert found[0][2] - found[1][0] == pytest.approx(5)      # the neighbour to the east
    assert found[3][3] - found[0][1] == pytest.approx(5)      # the neighbour to the south


def test_texts_from_files_are_escaped(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 30)], tree_spacing_m=10.0)
    file = folder / "result" / "plan.json"
    file.write_text(json.dumps({**json.loads(file.read_text(encoding="utf-8")), "name": 'A <b>&</b> "site"'}),
                    encoding="utf-8")
    write_species(folder, ["O<K", "O<K", "O<K"], {"O<K": "Oak & <i>ash</i>"})
    assert draw(folder) == 0
    html = page(folder)
    assert "<b>" not in html and "<i>" not in html and "O<K" not in html
    assert "A &lt;b&gt;&amp;&lt;/b&gt; &quot;site&quot;" in html
    assert "O&lt;K – Oak &amp; &lt;i&gt;ash&lt;/i&gt;: 3" in html


def test_bad_input_is_exit_1(project, tmp_path):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60)])
    assert draw(tmp_path / "nothing") == 1
    assert draw(folder, "--scale", 0) == 1
    assert draw(folder, "--paper", "B5") == 1
    (folder / "result" / "long-species.csv").write_text("row_no,tree\n1,1\n", encoding="utf-8")
    assert draw(folder) == 1
    assert not (folder / "result" / "long-planting.html").exists()


def many_species(project, count, *, size=(120, 60), spacing=1.0):
    """A row across the land (`size` metres, east x north) with trees of `count` species."""
    p = project("a")
    width, height = size
    land(p, 0, 40, width, 40 + height)
    folder = finished_plan(p, [line(40 + height / 3, 0, width)], tree_spacing_m=spacing)
    codes = [f"S{i:02d}" for i in range(count)]
    trees = len(plan_io.load(folder).trees())
    write_species(folder, [codes[i % count] for i in range(trees)], {code: f"Species {code}" for code in codes})
    return folder


def assert_column_inside_frame(sheet):
    """Nothing that is written in the title and legend column leaves its frame."""
    frames = list(re.finditer(r'<rect class="frame" x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" '
                              r'height="([\d.]+)"/>', sheet))
    left, top, width, height = map(float, frames[1].groups())
    column = sheet[frames[1].end():]
    points = [(float(x), float(y)) for x, y in re.findall(r' c?x1?="([\d.]+)" c?y1?="([\d.]+)"', column)]
    points += [(float(x), float(y)) for d in re.findall(r' d="([^"]+)"', column)
               for x, y in re.findall(r"[ML]([\d.]+) ([\d.]+)", d)]
    points += [(float(x) + float(w), float(y) + float(h)) for x, y, w, h in
               re.findall(r'<rect [^>]*x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"', column)]
    assert points
    xs, ys = zip(*points)
    assert left <= min(xs) and max(xs) <= left + width
    # 1.8 mm: the widest mark reaches that far from its point, and so does the foot of a letter.
    assert top <= min(ys) and max(ys) <= top + height - 1.8


def test_codes_past_the_last_symbol_stand_clear_of_the_row(project):
    folder = many_species(project, 14)
    assert draw(folder) == 0
    html = page(folder)
    assert '<text class="tree s12 code"' in html and '<text class="tree s13 code"' in html
    rule = re.search(r"\.code\{([^}]*)\}", html)
    assert "paint-order:stroke;stroke:#fff;stroke-width:.8" in rule[1]
    assert html.index(".tree{") < rule.start()      # equal weight: the later rule sets the white outline


def test_key_of_sheets_shrinks_to_stay_inside_the_frame(project):
    folder = many_species(project, 14)
    assert draw(folder, "--paper", "A4", "--scale", 250) == 0
    found = sheets(page(folder))
    assert len(found) > 1
    for sheet in found:
        boxes = re.findall(r'<rect class="key[^"]*" x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)"', sheet)
        assert len(boxes) == len(found)
        assert max(float(y) + float(h) for y, h in boxes) <= 200.0      # the frame of an A4 landscape sheet


def test_key_of_4_sheets_and_18_species_stay_inside_the_frame(project):
    folder = many_species(project, 18, size=(200, 180), spacing=5.0)
    assert draw(folder, "--paper", "A4", "--scale", 500) == 0
    found = sheets(page(folder))
    assert len(found) == 4
    for sheet in found:
        assert sheet.count('<rect class="key') == 4 and "S17 – Species S17: 2" in sheet
        assert_column_inside_frame(sheet)


@pytest.mark.parametrize("size, spacing, scale", [((120, 60), 1.0, []), ((200, 180), 5.0, ["--scale", 500])])
def test_refused_legend_names_the_papers_that_hold_it(project, capsys, size, spacing, scale):
    folder = many_species(project, 30, size=size, spacing=spacing)
    assert draw(folder, "--paper", "A4", *scale) == 1
    error = capsys.readouterr().err
    assert "legend does not fit beside the map on A4 landscape" in error
    assert not (folder / "result" / "long-planting.html").exists()
    offered = re.findall(r"--paper (A\d)( --portrait)?", error)
    assert ("A4", " --portrait") in offered and ("A4", "") not in offered
    for paper, upright in offered:
        assert draw(folder, "--paper", paper, *upright.split(), *scale) == 0, (paper, upright)
        for sheet in sheets(page(folder)):
            assert "S29 – Species S29" in sheet
            assert_column_inside_frame(sheet)


def test_legend_that_no_paper_holds_is_refused(project, capsys):
    folder = many_species(project, 300, spacing=0.4)
    assert draw(folder) == 1
    error = capsys.readouterr().err
    assert "No paper size holds it" in error and "fewer species" in error


def test_subsoiling_plan_is_drawn_as_a_ripping_plan(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 40)], tree_spacing_m=10.0)
    write_species(folder, ["OAK"] * 4, {"OAK": "Oak"})      # left behind by an earlier tree plan
    finished_plan(p, [line(60), line(80)], use="subsoiling", do_not_rip=[line(60, 40, 60)])
    assert draw(folder) == 0
    html = page(folder)
    for text in ("– ripping plan 1:", 'aria-label="Ripping plan, sheet 1 of 1', ">Ripping plan</text>",
                 "Ripped line, with its", ">Start of line</text>", ">Do not rip: lift the plough here</text>"):
        assert text in html
    body = html.split("<style>")[0] + html.split("</style>")[1]      # the style sheet names the tree classes
    for text in ("lanting", "Tree", "tree 1", "Species", "OAK", 'class="tree '):
        assert text not in body
    assert html.count('<path class="row" ') == 2 and len(re.findall(r'<text class="no" [^>]*>2</text>', html)) == 2
    assert_column_inside_frame(sheets(html)[0])


def drawn_lines(html, css):
    """The paths of one class as lines in sheet millimetres, in the order of the file."""
    return [LineString([(float(x), float(y)) for x, y in re.findall(r"(-?\d+\.?\d*) (-?\d+\.?\d*)", d)])
            for d in re.findall(rf'<path class="{css}" d="([^"]+)"', html)]


def assert_marks_lie_on_drawn_lines(sheet, count):
    """Every do-not-rip mark of a sheet lies on a row or a plough pass that the same sheet draws."""
    marks, lines = drawn_lines(sheet, "norip"), drawn_lines(sheet, "row") + drawn_lines(sheet, "pass")
    assert len(marks) == count
    for mark in marks:
        assert min(max(line.distance(Point(c)) for c in mark.coords) for line in lines) < 0.01


def pass_labels(html, number):
    return [Point(float(x), float(y))
            for x, y in re.findall(rf'<text class="pn" x="([\d.]+)" y="([\d.]+)">P{number}</text>', html)]


def test_ripping_plan_draws_every_plough_pass(project, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60), line(80)], use="subsoiling", passes=[line(65), line(70), line(75)],
                           do_not_rip=[line(60, 40, 60), line(70, 20, 50), line(75, 90, 110)])
    assert draw(folder) == 0
    html = page(folder)
    assert ">Ripping plan</text>" in html
    assert html.count('<path class="row" ') == 2
    found = drawn_lines(html, "pass")
    assert len(found) == 3
    # The number is the one of export_guidance (PASS001 is the first pass id): P1 is the pass at y = 65,
    # the lowest of the three on the sheet.
    south_first = sorted(found, key=lambda g: -g.coords[0][1])
    for number, drawn in enumerate(south_first, 1):
        labels = pass_labels(html, number)
        assert len(labels) == 2
        assert all(drawn.distance(label) < 5.0 for label in labels)
    assert not pass_labels(html, 4)
    assert "Plough pass" in html and html.count('<line class="pass" ') == 1      # the legend names them
    assert_marks_lie_on_drawn_lines(html, 3)
    assert_column_inside_frame(sheets(html)[0])
    assert "3 plough passes" in capsys.readouterr().out

    assert draw(folder, "--scale", 250) == 0      # on every sheet of a split drawing too
    found = sheets(page(folder))
    assert len(found) == 2
    assert sum(len(drawn_lines(sheet, "pass")) for sheet in found) == 6
    for sheet in found:
        assert_marks_lie_on_drawn_lines(sheet, len(drawn_lines(sheet, "norip")))
        assert "Plough pass" in sheet


def test_planting_drawing_shows_plough_passes_as_light_lines(project, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60), line(80)], tree_spacing_m=10.0, do_not_rip=[line(60, 40, 60)])
    assert draw(folder) == 0
    body = page(folder).split("</style>")[1]
    assert "Plough pass" not in body and 'class="pass"' not in body and 'class="pn"' not in body
    assert "plough pass" not in capsys.readouterr().out

    # One pass, longer than the land is wide: the sheet is laid out around it too.
    finished_plan(p, [line(60), line(80)], tree_spacing_m=10.0, passes=[line(70, -30, 120)],
                  do_not_rip=[line(60, 40, 60), line(70, 30, 50)])
    trees = len(plan_io.load(folder).trees())
    assert draw(folder) == 0
    html = page(folder)
    assert ">Planting drawing</text>" in html and "Scale 1:500" in html
    (drawn,) = drawn_lines(html, "pass")
    assert drawn.length == pytest.approx(300.0, abs=0.01)      # 150 m at 1:500, nothing cut off
    assert len(pass_labels(html, 1)) == 2
    assert "Plough pass" in html and html.count('<line class="pass" ') == 1
    assert_marks_lie_on_drawn_lines(html, 2)
    # The tree rows stay the main mark: a pass is a thinner, broken line and has no start ring and no trees.
    width = {css: float(re.search(rf"\.{css}\{{[^}}]*stroke-width:([\d.]+)", html)[1]) for css in ("row", "pass")}
    assert width["pass"] < width["row"]
    assert "stroke-dasharray" in re.search(r"\.pass\{([^}]*)\}", html)[1]
    assert "stroke-dasharray" not in re.search(r"\.row\{([^}]*)\}", html)[1]
    assert html.count('<path class="row" ') == 2 and html.count('<circle class="start" ') == 2 + 1
    assert html.count('<path class="tree ') == trees + 1
    assert_column_inside_frame(sheets(html)[0])
    assert "1 plough pass" in capsys.readouterr().out


def test_species_folder_without_the_species_file_is_refused(project, tmp_path, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 30)], tree_spacing_m=10.0)
    write_species(folder, ["OAK", "OAK", "OAK"], {"OAK": "Oak"})
    (tmp_path / "empty").mkdir()
    for given in (tmp_path / "empty", tmp_path / "mistyped", folder / "result" / "plan.json"):
        assert draw(folder, "--species", given) == 1, given
        error = capsys.readouterr().err
        assert "long-species.csv" in error and "--species" in error
        assert not (folder / "result" / "long-planting.html").exists()
    (folder / "result" / "long-species.csv").unlink()
    assert draw(folder) == 0              # not asked for: plain dots, as before
    assert "Species are not assigned" in page(folder)


def test_legend_that_does_not_fit_is_refused(project, capsys):
    folder = many_species(project, 60)
    assert draw(folder, "--paper", "A4") == 1
    error = capsys.readouterr().err
    assert "legend does not fit" in error and "--paper" in error and "--portrait" in error
    assert not (folder / "result" / "long-planting.html").exists()
    assert draw(folder, "--paper", "A1") == 0
    texts = re.findall(r'<text[^>]* y="([\d.]+)"', page(folder))
    assert max(map(float, texts)) <= 584.0      # the frame of an A1 landscape sheet


def test_slip_in_the_scale_is_refused(project, capsys):
    folder = finished_plan(project("a"), [line(100)])
    assert draw(folder, "--scale", 0.002) == 1
    assert "500 for 1:500" in capsys.readouterr().err


def test_species_position_that_is_no_number_is_refused(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 40)], tree_spacing_m=10.0)
    write_species(folder, ["OAK"] * 4, {"OAK": "Oak"}, shift=math.nan)
    assert draw(folder) == 1


def test_output_that_cannot_be_written_is_exit_1(project, capsys):
    folder = finished_plan(project("a"), [line(100)])
    (folder / "taken").write_text("a file, not a folder", encoding="utf-8")
    assert draw(folder, "--out", folder / "taken") == 1
    assert "cannot be written" in capsys.readouterr().err


def test_marks_against_formulas_are_not_drawn(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60, 10, 30)], tree_spacing_m=10.0)
    write_species(folder, ["'+C"] * 3, {"'+C": "'+ Crataegomespilus"})      # as the species tool writes them
    assert draw(folder) == 0
    assert "+C – + Crataegomespilus: 3" in page(folder) and "'" not in page(folder).split("<body>")[1]


# --- The options of the field outputs: --year, --cross-marks, --strip-width -----------------------------

# SHA-256 of the drawings of `plain_plan`, written by the tool as it was before these options came.
DRAWING_BEFORE = {"dots, two sheets": "e615d9d0ed118619dfdfdbc76dd59b940e8be6cdbdbe0fbea62ef81ac853df63",
                  "species": "43375c9c78ad7a5b99c3f9df516b2ada25bc9b8c62beb892c54b3d51cb572051"}


def plain_plan(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    rows = {"K1": [line(60), LineString([(10, 70), (60, 75), (110, 90)])], "K2": [line(50, 20, 90)]}
    return finished_plan(p, rows, tree_spacing_m=10.0, passes=[line(65)], do_not_rip=[line(60, 40, 60)])


def test_without_the_new_options_the_drawing_keeps_its_bytes(project):
    folder = plain_plan(project)
    assert draw(folder, "--scale", 250) == 0
    found = {"dots, two sheets": hashlib.sha256(page(folder).encode("utf-8")).hexdigest()}
    count = len(plan_io.load(folder).trees())
    write_species(folder, [("OAK", "WAL", "")[i % 3] for i in range(count)], {"OAK": "Oak", "WAL": "Walnut"})
    assert draw(folder) == 0
    found["species"] = hashlib.sha256(page(folder).encode("utf-8")).hexdigest()
    assert found == DRAWING_BEFORE
    assert [f.name for f in (folder / "result").glob("*.html")] == ["long-planting.html"]


def year_plan(project, years=None):
    """Four rows of 13 trees, two plough passes; rows 1 and 3 are planted in 2027."""
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(50), line(60), line(70), line(80)], tree_spacing_m=10.0,
                           passes=[line(55), line(65)], do_not_rip=[line(60, 40, 60)])
    write_species(folder, ["OAK", "WAL"] * 26, {"OAK": "Oak", "WAL": "Walnut"},
                  years={1: "2027", 2: "2028", 3: "2027", 4: "2029"} if years is None else years)
    return folder


def test_year_draws_only_the_rows_of_that_year_with_their_numbers(project, capsys):
    folder = year_plan(project)
    assert draw(folder, "--year", 2027) == 0
    assert not (folder / "result" / "long-planting.html").exists()      # a year never replaces the whole drawing
    html = (folder / "result" / "long-planting-2027.html").read_text(encoding="utf-8")
    rows = drawn_lines(html, "row")
    assert len(rows) == 2
    # The numbers are those of the whole plan: rows 1 and 3, at y = 50 and y = 70; nothing of rows 2 and 4.
    assert {int(n) for n in re.findall(r'<text class="no" [^>]*>(\d+)</text>', html)} == {1, 3}
    assert len(re.findall(r'<text class="no" ', html)) == 4
    (south, north) = sorted(rows, key=lambda g: -g.coords[0][1])
    assert south.coords[0][1] - north.coords[0][1] == pytest.approx(20.0 * 2.0, abs=0.01)      # 20 m at 1:500
    assert html.count('<circle class="start" ') == 2 + 1
    assert len(re.findall(r'<path class="tree s\d+ [fo]"', html)) == 26 + 2
    assert "OAK – Oak: 14" in html and "WAL – Walnut: 12" in html      # OAK, WAL, OAK … from tree 1 of rows 1 and 3
    assert len(drawn_lines(html, "pass")) == 2 and 'class="norip"' in html      # the plough passes stay
    assert "Planting year 2027: 2 of the 4 rows of the plan" in words(html)
    assert "Planting year 2027: only rows 1, 3 of the plan's 4 rows" in capsys.readouterr().out
    # Another year is another file.
    assert draw(folder, "--year", 2029) == 0
    other = (folder / "result" / "long-planting-2029.html").read_text(encoding="utf-8")
    assert {int(n) for n in re.findall(r'<text class="no" [^>]*>(\d+)</text>', other)} == {4}


def test_year_that_no_row_has_names_the_years_that_exist(project, capsys):
    folder = year_plan(project)
    assert draw(folder, "--year", 2030) == 1
    error = capsys.readouterr().err
    assert "2030" in error and "2027, 2028, 2029" in error
    assert draw(folder, "--year", "27") == 1 and "four digits" in capsys.readouterr().err
    assert not list((folder / "result").glob("*.html"))


def test_year_needs_the_year_column(project, capsys):
    folder = year_plan(project)
    write_species(folder, ["OAK"] * 52, {"OAK": "Oak"})      # assigned without years
    assert draw(folder, "--year", 2027) == 1
    error = capsys.readouterr().err
    assert "year" in error and "long-species.csv" in error and "no planting year exists" in error
    (folder / "result" / "long-species.csv").unlink()
    assert draw(folder, "--year", 2027) == 1
    assert "long-species.csv" in capsys.readouterr().err
    # One row, two years: the file is not the species tool's.
    write_species(folder, ["OAK"] * 52, {"OAK": "Oak"}, years={1: "2027", 2: "2028", 3: "2027", 4: "2029"})
    file = folder / "result" / "long-species.csv"
    file.write_text(file.read_text(encoding="utf-8").replace(",2029\n", ",2031\n", 1), encoding="utf-8")
    assert draw(folder, "--year", 2027) == 1 and "row 4" in capsys.readouterr().err
    assert not list((folder / "result").glob("*.html"))


def ticks(sheet):
    """The cross marks of a sheet as lines in sheet millimetres."""
    (d,) = re.findall(r'<path class="mark" d="([^"]+)"', sheet)
    assert re.findall(r'<path class="halo" d="([^"]+)"', sheet) == [d]
    return [LineString([(float(a), float(b)), (float(c), float(e))])
            for a, b, c, e in re.findall(r"M([\d.]+) ([\d.]+)L([\d.]+) ([\d.]+)", d)]


def test_a_position_left_empty_gets_no_tick(project, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(50)], tree_spacing_m=10.0)
    write_species(folder, ["OAK", ""] * 6 + ["OAK"], {"OAK": "Oak"})
    assert draw(folder, "--cross-marks", 2, "--scale", 500) == 0
    html = page(folder)
    assert len(ticks(html)) == html.count('class="tree ') - 1 == 7      # one tree symbol is the legend's
    assert "Cross mark at every tree: 2 m" in words(html) and "6 positions left empty" in words(html)
    assert "7 cross marks" in capsys.readouterr().out


def test_cross_marks_are_ticks_across_the_row_at_every_tree(project, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(50), LineString([(10, 60), (110, 90)])], tree_spacing_m=10.0)
    trees = len(plan_io.load(folder).trees())
    assert draw(folder, "--cross-marks", 2, "--scale", 500) == 0
    html = page(folder)
    found = ticks(html)
    assert len(found) == trees == 13 + 11
    rows = drawn_lines(html, "row")
    dots = [Point(float(x), float(y)) for x, y in re.findall(r'<path class="tree plain f" d="M([\d.]+) ([\d.]+)', html)]
    for tick in found:
        assert tick.length == pytest.approx(2.0 * 2.0, abs=0.002)      # 2 m at 1:500 is 4 mm
        centre = tick.interpolate(0.5, normalized=True)
        assert min(centre.distance(dot) for dot in dots) < 0.002
        row = min(rows, key=centre.distance)
        (x0, y0), (x1, y1) = row.coords[0], row.coords[-1]
        (a0, b0), (a1, b1) = tick.coords
        assert abs((x1 - x0) * (a1 - a0) + (y1 - y0) * (b1 - b0)) / row.length / tick.length < 1e-3
    assert "Cross mark at every tree place: 2 m across the row" in words(html) and "longer than" not in html
    assert f"{trees} cross marks" in capsys.readouterr().out
    assert_column_inside_frame(sheets(html)[0])

    # A mark that is shorter than 1.5 mm on paper is drawn 1.5 mm long, and the legend says so.
    assert draw(folder, "--cross-marks", 0.5, "--scale", 500) == 0
    html = page(folder)
    assert all(tick.length == pytest.approx(1.5, abs=0.002) for tick in ticks(html))
    assert "0.5 m across the row, drawn 1.5 mm long (longer than to scale)" in words(html)
    for bad in ("0", "-1", "wide", "nan", "1000"):
        assert draw(folder, "--cross-marks", bad) == 1
    assert "--cross-marks" in capsys.readouterr().err


def test_cross_marks_of_a_year_and_marks_that_touch_are_printed(project, capsys):
    folder = year_plan(project)
    assert draw(folder, "--year", 2027, "--cross-marks", 30) == 0      # rows 20 m apart, land 60 m high
    html = (folder / "result" / "long-planting-2027.html").read_text(encoding="utf-8")
    assert len(ticks(html)) == 26
    printed = capsys.readouterr().out
    # Row 1 at y = 50 reaches 35…65: out of the land (from 40) and over row 2; row 3 reaches rows 2 and 4.
    assert "Row 1, tree 1: touches row 2, leaves the land" in printed
    assert "Row 3, tree 13: touches row 2, touches row 4" in printed
    assert "Row 2" not in printed
    assert draw(folder, "--plan", "long", "--cross-marks", 1) == 0
    assert "touches" not in capsys.readouterr().out
    finished_plan(project("a"), [line(60)], use="subsoiling")
    assert draw(folder, "--cross-marks", 1) == 1
    assert "no tree" in capsys.readouterr().err


NOTICE = "This table is not proof of eligibility for any grant. Ask the paying agency."


def stand_in(monkeypatch, result=None, error=None):
    """A module in the place of area_table, with its contract: area_table(plan, strip_width_m), LABELS, NOTICE."""
    calls = []

    def area_table(plan, strip_width_m):
        calls.append((plan.id, strip_width_m))
        if error:
            raise error
        return result or {"parts": {"tree_strips": 1234.4, "alleys": 56789.0, "headlands": 2500.0, "unreached": 310.6},
                          "workable_m2": 60834.0, "excluded": [("road <main>", 166.0)]}

    labels = {"tree_strips": "Tree strips", "alleys": "Alleys", "headlands": "Headlands",
              "unreached": "Ground no machine reaches"}
    monkeypatch.setitem(sys.modules, "area_table", SimpleNamespace(area_table=area_table, LABELS=labels, NOTICE=NOTICE))
    return calls


def words(html):
    """Every text of the drawing, joined: a long sentence is broken into lines."""
    return " ".join(re.findall(r"<text[^>]*>([^<]*)</text>", html))


def test_strip_width_shows_the_area_table_of_the_contract(project, monkeypatch, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60), line(80)], tree_spacing_m=10.0)
    calls = stand_in(monkeypatch)
    assert draw(folder, "--strip-width", "2.5") == 0
    assert calls == [("long", 2.5)]
    html, printed = page(folder), capsys.readouterr().out
    expected = ["Tree strips: 1234 m² (0.12 ha)", "Alleys: 56789 m² (5.68 ha)", "Headlands: 2500 m² (0.25 ha)",
                "Ground no machine reaches: 311 m² (0.03 ha)", "Workable area: 60834 m² (6.08 ha)",
                "2.5 m", "road &lt;main&gt;: 166 m² (0.02 ha)", NOTICE]
    for text in expected:
        assert text in words(html), text
        assert text.replace("&lt;", "<").replace("&gt;", ">") in printed, text
    assert_column_inside_frame(sheets(html)[0])
    for bad in ("0", "-2", "wide", "inf"):
        assert draw(folder, "--strip-width", bad) == 1
    assert "--strip-width" in capsys.readouterr().err and len(calls) == 1


def test_area_table_is_imported_only_with_the_option(project, monkeypatch, capsys):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60), line(80)], tree_spacing_m=10.0)
    monkeypatch.setitem(sys.modules, "area_table", None)      # an import of it fails from here on
    assert draw(folder) == 0
    assert "Workable area" not in page(folder)
    (folder / "result" / "long-planting.html").unlink()
    assert draw(folder, "--strip-width", 3) == 1
    assert "area_table" in capsys.readouterr().err
    # What the table refuses is the tool's refusal, with its exit code.
    stand_in(monkeypatch, error=plan_io.PlanError("The strips are wider than the rows are apart.", 1))
    assert draw(folder, "--strip-width", 30) == 1
    assert "wider than the rows" in capsys.readouterr().err
    assert not (folder / "result" / "long-planting.html").exists()



def test_cross_marks_are_cut_at_the_map_frame(project):
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(70), line(72)], tree_spacing_m=10.0)
    assert draw(folder, "--cross-marks", 5, "--scale", 200) == 0
    found = sheets(page(folder))
    assert len(found) == 4
    for sheet in found:
        left, top, width, height = map(float, re.search(
            r'<rect class="frame" x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"/>', sheet).groups())
        frame = box(left, top, left + width, top + height).buffer(0.001)      # the file rounds to 0.001 mm
        assert all(frame.covers(tick) for tick in ticks(sheet))
    # The northern sheets end at y = 69 in the south, the southern ones at y = 71 in the north. A mark of 5 m
    # is 25 mm at 1:200 and is cut there, and the marks of the row at y = 72, whose tree places are north of
    # the southern sheets, reach them with 1.5 m = 7.5 mm.
    assert sorted(round(tick.length, 1) for tick in ticks(found[2])) == [7.5] * 7 + [17.5] * 7
    assert sorted(round(tick.length, 1) for tick in ticks(found[0])) == [17.5] * 7 + [25.0] * 7


def test_a_species_keeps_its_symbol_in_the_drawing_of_a_year(project):
    folder = year_plan(project)
    codes = ["WAL"] * 13 + ["OAK"] * 13 + ["PEAR"] * 13 + ["OAK"] * 13      # rows 1 and 3 (2027) have no OAK
    write_species(folder, codes, {"OAK": "Oak", "PEAR": "Wild pear", "WAL": "Walnut"},
                  years={1: "2027", 2: "2028", 3: "2027", 4: "2029"})
    assert draw(folder, "--year", 2027) == 0
    html = (folder / "result" / "long-planting-2027.html").read_text(encoding="utf-8")
    # Sorted codes of the whole species file: OAK s0, PEAR s1, WAL s2. One more of each is the legend sample.
    assert [html.count(f'<path class="tree s{i} ') for i in range(3)] == [0, 13 + 1, 13 + 1]
    assert "OAK" not in words(html)
    assert "PEAR – Wild pear: 13" in words(html) and "WAL – Walnut: 13" in words(html)


def test_area_table_of_a_year_says_that_it_covers_the_whole_plan(project, monkeypatch, capsys):
    folder = year_plan(project)
    stand_in(monkeypatch)
    heading = "Areas of the whole plan, with tree strips 2.5 m wide"
    assert draw(folder, "--year", 2027, "--strip-width", 2.5) == 0
    html = (folder / "result" / "long-planting-2027.html").read_text(encoding="utf-8")
    assert heading in words(html) and heading in capsys.readouterr().out
    assert draw(folder, "--strip-width", 2.5) == 0
    assert "Areas, with tree strips 2.5 m wide" in words(page(folder)) and "whole plan" not in words(page(folder))
