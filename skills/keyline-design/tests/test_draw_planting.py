import csv
import json
import math
import re

import pytest
from shapely import LineString, box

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


def write_species(folder, codes, names, shift=0.0, name="long"):
    """The two files of the species tool, written by hand: one code per tree of the plan, in the
    order of Plan.trees(); "" leaves the position empty."""
    trees = plan_io.load(folder, draft=True).trees()
    with open(folder / "result" / f"{name}-species.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(SPECIES_HEADER)
        for t, code in zip(trees.itertuples(), codes, strict=True):
            writer.writerow([t.row_no, t.row, t.tree, code, f"{t.x + shift:.3f}", f"{t.y:.3f}",
                             f"{t.lon:.7f}", f"{t.lat:.7f}"])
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


def many_species(project, count):
    """A 120 m row with 121 trees of `count` species, on 120 m x 60 m of land."""
    p = project("a")
    land(p, 0, 40, 120, 100)
    folder = finished_plan(p, [line(60)], tree_spacing_m=1.0)
    codes = [f"S{i:02d}" for i in range(count)]
    write_species(folder, [codes[i % count] for i in range(121)], {code: f"Species {code}" for code in codes})
    return folder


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
