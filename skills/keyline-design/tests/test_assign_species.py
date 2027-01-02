"""assign_species: the assignment file, the species of every tree and the planting list, on synthetic rows."""
import csv
import hashlib
import json

import pytest
from shapely import LineString

import assign_species
import plan_io
from plan_folder import finished_plan

# Public botanical names with invented codes; the patterns are made up for the tests.
SPECIES = {"QR": {"name": "Quercus robur"}, "CA": {"name": "Corylus avellana"}, "SD": {"name": "Sorbus domestica"}}
NOT_JUDGED = "does not judge whether a species suits the site"


def line(y, x0=0.0, x1=20.0):
    return LineString([(x0, y), (x1, y)])


def three_rows(project, **options):
    """Rows 1, 2, 3 with 5, 3 and 7 trees (5 m spacing)."""
    return finished_plan(project("a"), [line(100), line(125, 0, 10), line(150, 0, 30)], **options)


def assignment(folder, **changes):
    plan = plan_io.load(folder, "long", draft=True)
    return {"plan": plan.family, "fingerprint": plan.fingerprint, "species": SPECIES,
            "rows": {"1-3": ["QR", "CA", "CA"]}, **changes}


def run(folder, content, *arguments):
    file = folder / "species.json"
    file.write_text(content if isinstance(content, str) else json.dumps(content), encoding="utf-8")
    return assign_species.main([str(folder), "--species", str(file), *arguments])


def table(file):
    with open(file, newline="", encoding="utf-8") as f:
        return list(csv.reader(f))


def files(folder):
    return {str(f.relative_to(folder)): hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(folder.rglob("*")) if f.is_file()}


def refused(folder, content, capsys, *arguments):
    """Run, expect exit 1 and no change in the folder. Output: the error text."""
    file = folder / "species.json"
    file.write_text(content if isinstance(content, str) else json.dumps(content), encoding="utf-8")
    before = files(folder)
    capsys.readouterr()
    assert assign_species.main([str(folder), "--species", str(file), *arguments]) == 1
    assert files(folder) == before
    error = capsys.readouterr().err
    assert error.startswith("Error: ")
    return error


def test_pattern_restarts_in_each_row(project, capsys):
    folder = three_rows(project)
    before = files(folder)
    assert run(folder, assignment(folder)) == 0
    rows = table(folder / "result" / "long-species.csv")
    assert rows[0] == ["row_no", "row", "tree", "species", "x", "y", "lon", "lat"]
    trees = plan_io.load(folder).trees()
    assert len(rows) - 1 == len(trees) == 15
    # The same positions in the same order as Plan.trees().
    assert [(int(r[0]), r[1], int(r[2])) for r in rows[1:]] == list(zip(trees.row_no, trees.row, trees.tree))
    assert [r[4:] for r in rows[1:]] == [[f"{t.x:.2f}", f"{t.y:.2f}", f"{t.lon:.7f}", f"{t.lat:.7f}"]
                                         for t in trees.itertuples()]
    by_row = {no: [r[3] for r in rows[1:] if r[0] == str(no)] for no in (1, 2, 3)}
    assert by_row == {1: ["QR", "CA", "CA", "QR", "CA"], 2: ["QR", "CA", "CA"],
                      3: ["QR", "CA", "CA", "QR", "CA", "CA", "QR"]}
    out = capsys.readouterr().out
    assert NOT_JUDGED in out and "DRAFT" not in out
    assert "15" in out and "Quercus robur" in out
    # Only the two output files are new; plan.json and everything else stay as they were.
    after = files(folder)
    assert set(after) - set(before) == {"species.json", "result/long-species.csv", "result/long-planting-list.csv"}
    assert {name: after[name] for name in before} == before


def test_empty_positions_ranges_and_default(project):
    folder = three_rows(project)
    content = assignment(folder, default=["CA"], rows={"1": ["QR", "-"], "3-3": ["SD", "-", "-"]})
    assert run(folder, content) == 0
    rows = table(folder / "result" / "long-species.csv")
    by_row = {no: [r[3] for r in rows[1:] if r[0] == str(no)] for no in (1, 2, 3)}
    assert by_row == {1: ["QR", "", "QR", "", "QR"], 2: ["CA", "CA", "CA"],
                      3: ["SD", "", "", "SD", "", "", "SD"]}
    assert table(folder / "result" / "long-planting-list.csv") == [
        ["species", "name", "trees", "rows"],
        ["CA", "Corylus avellana", "3", "2"],
        ["QR", "Quercus robur", "3", "1"],
        ["SD", "Sorbus domestica", "3", "3"]]


def test_list_counts_equal_the_species_file(project):
    folder = three_rows(project)
    content = assignment(folder, rows={"1-2": ["QR", "CA", "-", "SD"], "3": ["CA", "CA", "QR"]})
    assert run(folder, content) == 0
    species = [r[3] for r in table(folder / "result" / "long-species.csv")[1:]]
    planting = table(folder / "result" / "long-planting-list.csv")
    assert [r[0] for r in planting[1:]] == ["CA", "QR", "SD"]
    assert {r[0]: int(r[2]) for r in planting[1:]} == {code: species.count(code) for code in ("CA", "QR", "SD")}
    assert sum(int(r[2]) for r in planting[1:]) == sum(1 for code in species if code) == 13
    assert {r[0]: r[3] for r in planting[1:]} == {"CA": "1 2 3", "QR": "1 2 3", "SD": "1"}


def test_out_folder(project, tmp_path):
    folder = three_rows(project)
    out = tmp_path / "elsewhere"
    assert run(folder, assignment(folder), "--out", str(out)) == 0
    assert sorted(f.name for f in out.iterdir()) == ["long-planting-list.csv", "long-species.csv"]
    assert not (folder / "result" / "long-species.csv").exists()


def test_fingerprint_of_another_drawing_is_refused(project, capsys):
    p = project("a")
    folder = finished_plan(p, [line(100), line(125)])
    content = assignment(folder, rows={"1-2": ["QR"]})
    finished_plan(p, [line(100), line(126)])    # the plan was redrawn
    assert "fingerprint" in refused(folder, content, capsys)
    del content["fingerprint"]    # the check is not optional
    assert "fingerprint" in refused(folder, content, capsys)


def test_another_plan_is_refused(project, capsys):
    folder = three_rows(project)
    assert '"short"' in refused(folder, assignment(folder, plan="short"), capsys)


@pytest.mark.parametrize("changes, words", [
    ({"rows": {"1-3": ["QR", "XX"]}}, ['"XX"', "unknown species code"]),
    ({"default": ["ZZ"], "rows": {"1": ["QR"]}}, ['"ZZ"', "unknown species code"]),
    ({"rows": {"1-4": ["QR"]}}, ["row 4", "3 rows"]),
    ({"rows": {"0-3": ["QR"]}}, ['"0-3"']),
    ({"rows": {"1-3": ["QR"], "K1-k0": ["CA"]}}, ['"K1-k0"']),
    ({"rows": {"3-1": ["QR"]}}, ['"3-1"']),
    ({"rows": {"1-2": ["QR"], "2-3": ["CA"]}}, ["row 2", "twice"]),
    ({"rows": {"1": ["QR"], "3": ["CA"]}}, ["row 2", "default"]),
    ({"rows": {"1-3": []}}, ["pattern", '"1-3"']),
    ({"rows": {"1-3": "QR"}}, ["pattern", '"1-3"']),
    ({"rows": {"1-3": ["QR", 7]}}, ["pattern", '"1-3"']),
    ({"default": [], "rows": {"1-3": ["QR"]}}, ["pattern", "default"]),
    ({"rows": ["QR"]}, ['"rows"']),
    ({"species": {}}, ['"species"']),
    ({"species": {"-": {"name": "Nothing"}}}, ['"-"']),
    ({"species": {"QR": "Quercus robur"}}, ['"QR"', "name"]),
    ({"species": {"QR": {"name": ""}}}, ['"QR"', "name"]),
    ({"notes": "plant in autumn"}, ['"notes"']),
])
def test_wrong_assignment_is_refused(project, capsys, changes, words):
    folder = three_rows(project)
    error = refused(folder, assignment(folder, **changes), capsys)
    assert all(word in error for word in words), error


@pytest.mark.parametrize("content", ["{not json", "[]", '"QR"'])
def test_malformed_file_is_refused(project, capsys, content):
    folder = three_rows(project)
    assert "species.json" in refused(folder, content, capsys)


def test_key_written_twice_is_refused(project, capsys):
    # json.loads would keep only the last "1-3" and hide a doubly assigned row.
    folder = three_rows(project)
    content = json.dumps(assignment(folder)).replace('"rows": {', '"rows": {"1-3": ["SD"], ')
    assert content.count('"1-3"') == 2
    assert '"1-3"' in refused(folder, content, capsys)


def test_missing_file_is_refused(project, capsys):
    folder = three_rows(project)
    assert assign_species.main([str(folder), "--species", str(folder / "none.json")]) == 1
    assert "none.json" in capsys.readouterr().err


def test_subsoiling_plan_is_refused(project, capsys):
    folder = three_rows(project, use="subsoiling")
    assert "subsoiling" in refused(folder, assignment(folder), capsys)
    template = folder / "template.json"
    assert assign_species.main([str(folder), "--template", str(template)]) == 1
    assert not template.exists()


def test_failed_plan_needs_draft(project, capsys):
    folder = three_rows(project, ok=False)
    content = assignment(folder)
    before = files(folder)
    assert run(folder, content, "--plan", "long") == 2
    assert set(files(folder)) - set(before) == {"species.json"}
    capsys.readouterr()
    assert run(folder, content, "--plan", "long", "--draft") == 0
    assert set(files(folder)) - set(before) == {"species.json", "result/draft-long-species.csv",
                                                "result/draft-long-planting-list.csv"}
    out = capsys.readouterr().out
    assert "DRAFT" in out and "do not order from it" in out and NOT_JUDGED in out
    assert len(table(folder / "result" / "draft-long-species.csv")) == 16


def test_template_round_trip(project, capsys):
    folder = three_rows(project)
    template = folder / "my-species.json"
    assert assign_species.main([str(folder), "--template", str(template)]) == 0
    assert NOT_JUDGED in capsys.readouterr().out
    content = json.loads(template.read_text(encoding="utf-8"))
    assert content["plan"] == "long" and content["fingerprint"] == plan_io.load(folder).fingerprint
    assert list(content["rows"]) == ["1", "2", "3"]
    assert not (folder / "result" / "long-species.csv").exists()
    # Unfilled, the template is refused: nothing is guessed.
    assert assign_species.main([str(folder), "--species", str(template)]) == 1
    capsys.readouterr()
    # Filled in, the tool accepts it.
    content["species"] = SPECIES
    content["rows"] = {no: ["QR", "CA"] for no in content["rows"]}
    template.write_text(json.dumps(content), encoding="utf-8")
    assert assign_species.main([str(folder), "--species", str(template)]) == 0
    assert len(table(folder / "result" / "long-species.csv")) == 16
    # A template never overwrites a file.
    kept = template.read_bytes()
    assert assign_species.main([str(folder), "--template", str(template)]) == 1
    assert template.read_bytes() == kept
    assert "my-species.json" in capsys.readouterr().err


def test_help_says_what_the_tool_does_not_judge(capsys):
    with pytest.raises(SystemExit) as stop:
        assign_species.main(["--help"])
    assert stop.value.code == 0
    assert NOT_JUDGED in " ".join(capsys.readouterr().out.split())


def test_empty_template_name_is_refused(project, capsys):
    folder = three_rows(project)
    assert assign_species.main([str(folder), "--template", ""]) == 1
    assert capsys.readouterr().err.startswith("Error: ")


def test_very_long_row_number_is_refused(project, capsys):
    folder = three_rows(project)
    assert "is not a row number" in refused(folder, assignment(folder, rows={"9" * 5000: ["QR"]}), capsys)


def test_text_that_cannot_be_written_leaves_no_file(project, capsys):
    folder = three_rows(project)
    content = assignment(folder, species={**SPECIES, "QR": {"name": "Quercus \ud800"}})
    assert "cannot be written" in refused(folder, content, capsys)


def test_the_two_files_always_belong_together(project, capsys):
    folder = three_rows(project)
    assert run(folder, assignment(folder)) == 0
    listing = folder / "result" / "long-planting-list.csv"
    listing.unlink()
    listing.mkdir()      # stands for a list that is open and locked in a spreadsheet
    assert "cannot be written" in refused(folder, assignment(folder, rows={"1-3": ["SD"]}), capsys)
    assert "SD" not in (folder / "result" / "long-species.csv").read_text(encoding="utf-8")


def test_species_texts_do_not_become_formulas(project):
    folder = three_rows(project)
    species = {"=QR": {"name": '=HYPERLINK("http://example.org")'}, "CA": {"name": "Corylus;@SUM(1)"}}
    assert run(folder, assignment(folder, species=species, rows={"1-3": ["=QR", "CA"]})) == 0
    cells = [cell for name in ("species", "planting-list")
             for row in table(folder / "result" / f"long-{name}.csv")[1:] for cell in row]
    assert "'=QR" in cells and "Corylus;'@SUM(1)" in cells
    assert not any(part.startswith(("=", "+", "-", "@")) for cell in cells for part in cell.split(";"))


@pytest.mark.parametrize("species", [{"Q\x1b[2J": {"name": "Quercus robur"}}, {"QR": {"name": "Quercus\nrobur"}}])
def test_control_characters_are_refused(project, capsys, species):
    folder = three_rows(project)
    error = refused(folder, assignment(folder, species=species, rows={"1-3": list(species)}), capsys)
    assert "control character" in error and "\x1b" not in error


def test_a_file_of_many_keys_is_read_at_once():
    class Key(str):
        compared = 0
        __hash__ = str.__hash__

        def __eq__(self, other):
            Key.compared += 1
            return str.__eq__(self, other)

    pairs = [(Key(i), i) for i in range(2000)]
    assert len(assign_species._no_duplicates(pairs)) == 2000
    assert Key.compared < 20000      # not every key with every other


def test_absurd_tree_spacing_is_exit_1(project, capsys):
    folder = three_rows(project)
    content = assignment(folder)
    file = folder / "result" / "plan.json"
    summary = json.loads(file.read_text(encoding="utf-8"))
    summary["plans"][0]["tree_spacing_m"] = 1e-13
    file.write_text(json.dumps(summary), encoding="utf-8")
    assert "tree spacing" in refused(folder, content, capsys)


# --- Planting years -----------------------------------------------------------------------

def mixed(folder, **changes):
    """Row 1: QR and empty places; row 2: the default CA; row 3: SD, QR and empty places."""
    return assignment(folder, default=["CA"], rows={"1": ["QR", "-"], "3": ["SD", "QR", "-"]}, **changes)


# The two files of `mixed` on `three_rows`, as the tool wrote them before it knew planting years.
SPECIES_BYTES = (
    b"row_no,row,tree,species,x,y,lon,lat\r\n"
    b"1,K1-k0,1,QR,650000.00,250100.00,19.0474427,47.5947782\r\n"
    b"1,K1-k0,2,,650005.00,250100.00,19.0475092,47.5947782\r\n"
    b"1,K1-k0,3,QR,650010.00,250100.00,19.0475757,47.5947782\r\n"
    b"1,K1-k0,4,,650015.00,250100.00,19.0476422,47.5947782\r\n"
    b"1,K1-k0,5,QR,650020.00,250100.00,19.0477087,47.5947782\r\n"
    b"2,K1-k+1,1,CA,650000.00,250125.00,19.0474427,47.5950030\r\n"
    b"2,K1-k+1,2,CA,650005.00,250125.00,19.0475092,47.5950031\r\n"
    b"2,K1-k+1,3,CA,650010.00,250125.00,19.0475757,47.5950031\r\n"
    b"3,K1-k+2,1,SD,650000.00,250150.00,19.0474427,47.5952279\r\n"
    b"3,K1-k+2,2,QR,650005.00,250150.00,19.0475092,47.5952279\r\n"
    b"3,K1-k+2,3,,650010.00,250150.00,19.0475757,47.5952279\r\n"
    b"3,K1-k+2,4,SD,650015.00,250150.00,19.0476422,47.5952279\r\n"
    b"3,K1-k+2,5,QR,650020.00,250150.00,19.0477087,47.5952279\r\n"
    b"3,K1-k+2,6,,650025.00,250150.00,19.0477751,47.5952279\r\n"
    b"3,K1-k+2,7,SD,650030.00,250150.00,19.0478416,47.5952279\r\n"
)
LIST_BYTES = (
    b"species,name,trees,rows\r\n"
    b"CA,Corylus avellana,3,2\r\n"
    b"QR,Quercus robur,5,1 3\r\n"
    b"SD,Sorbus domestica,3,3\r\n"
)


def yearly(folder, name="long"):
    return sorted(f.name for f in (folder / "result").glob(f"{name}-planting-list-*.csv"))


def test_without_years_the_files_stay_byte_for_byte(project):
    folder = three_rows(project)
    (folder / "result" / "long-planting-list-2026.csv").write_text("kept\n", encoding="utf-8")
    assert run(folder, mixed(folder)) == 0
    assert (folder / "result" / "long-species.csv").read_bytes() == SPECIES_BYTES
    assert (folder / "result" / "long-planting-list.csv").read_bytes() == LIST_BYTES
    # No yearly list is written, and the one of an earlier run is not touched.
    assert yearly(folder) == ["long-planting-list-2026.csv"]
    assert (folder / "result" / "long-planting-list-2026.csv").read_text(encoding="utf-8") == "kept\n"


def test_years_add_a_column_and_one_list_per_year(project, capsys):
    folder = three_rows(project)
    assert run(folder, mixed(folder, years={"1-2": 2027, "3": 2028})) == 0
    rows = table(folder / "result" / "long-species.csv")
    assert rows[0] == ["row_no", "row", "tree", "species", "x", "y", "lon", "lat", "year"]
    assert {(r[0], r[8]) for r in rows[1:]} == {("1", "2027"), ("2", "2027"), ("3", "2028")}
    # The column is the only change: the other cells and the total list are those of a run without years.
    assert [r[:8] for r in rows] == list(csv.reader(SPECIES_BYTES.decode("utf-8").splitlines()))
    assert (folder / "result" / "long-planting-list.csv").read_bytes() == LIST_BYTES
    assert yearly(folder) == ["long-planting-list-2027.csv", "long-planting-list-2028.csv"]
    lists = {year: table(folder / "result" / f"long-planting-list-{year}.csv") for year in ("2027", "2028")}
    assert lists == {
        "2027": [["species", "name", "trees", "rows"],
                 ["CA", "Corylus avellana", "3", "2"],
                 ["QR", "Quercus robur", "3", "1"]],
        "2028": [["species", "name", "trees", "rows"],
                 ["QR", "Quercus robur", "2", "3"],
                 ["SD", "Sorbus domestica", "3", "3"]]}
    # The yearly lists add up to the total, species by species ...
    total = {r[0]: int(r[2]) for r in table(folder / "result" / "long-planting-list.csv")[1:]}
    summed = dict.fromkeys(total, 0)
    for listing in lists.values():
        for r in listing[1:]:
            summed[r[0]] += int(r[2])
    assert summed == total == {"CA": 3, "QR": 5, "SD": 3}
    # ... and each of them is what a count of the year column gives.
    for year, listing in lists.items():
        planted = [r[3] for r in rows[1:] if r[8] == year and r[3]]
        assert {r[0]: int(r[2]) for r in listing[1:]} == {code: planted.count(code) for code in set(planted)}
    out = capsys.readouterr().out
    assert "2027: 6 trees" in out and "2028: 5 trees" in out
    assert "long-planting-list-2027.csv" in out and "long-planting-list-2028.csv" in out


def test_a_year_of_empty_places_has_an_empty_list(project):
    folder = three_rows(project)
    content = assignment(folder, rows={"1-2": ["QR"], "3": ["-"]}, years={"1-2": 2027, "3": 2028})
    assert run(folder, content) == 0
    assert table(folder / "result" / "long-planting-list-2028.csv") == [["species", "name", "trees", "rows"]]
    assert {r[8] for r in table(folder / "result" / "long-species.csv")[1:] if r[0] == "3"} == {"2028"}


@pytest.mark.parametrize("years, words", [
    ({"1-2": 2027, "2-3": 2028}, ["row 2", "two years", '"1-2"', '"2-3"']),
    ({"1-3": 2027, "4": 2028}, ["row 4", "3 rows"]),
    ({"1": 2027, "3": 2028}, ["No year for row 2"]),
    ({"1": 2027}, ["No year for rows 2, 3"]),
    ({}, ["No year for rows 1, 2, 3"]),
    ({"1-3": 27}, ['"1-3"', "four-digit"]),
    ({"1-3": 12027}, ['"1-3"', "four-digit"]),
    ({"1-3": "2027"}, ['"1-3"', "four-digit"]),
    ({"1-3": 2027.0}, ['"1-3"', "four-digit"]),
    ({"1-3": True}, ['"1-3"', "four-digit"]),
    ({"1-3": None}, ['"1-3"', "four-digit"]),
    ({"0-3": 2027}, ['"0-3"', "is not a row number"]),
    ({"3-1": 2027}, ['"3-1"', "is not a row number"]),
    ({"K1-k0": 2027}, ['"K1-k0"', "is not a row number"]),
    ([2027], ['"years"']),
    (2027, ['"years"']),
])
def test_wrong_years_are_refused(project, capsys, years, words):
    folder = three_rows(project)
    error = refused(folder, mixed(folder, years=years), capsys)
    assert all(word in error for word in words), error


def test_year_key_written_twice_is_refused(project, capsys):
    folder = three_rows(project)
    content = json.dumps(mixed(folder, years={"1-3": 2027})).replace('"years": {', '"years": {"1-3": 2028, ')
    assert content.count('"1-3"') == 2
    assert '"1-3"' in refused(folder, content, capsys)


def test_fingerprint_is_checked_before_the_years(project, capsys):
    p = project("a")
    folder = finished_plan(p, [line(100), line(125)])
    content = assignment(folder, rows={"1-2": ["QR"]}, years={"1-9": "soon"})
    finished_plan(p, [line(100), line(126)])    # the plan was redrawn
    error = refused(folder, content, capsys)
    assert "fingerprint" in error and "year" not in error


def test_fewer_years_leave_no_stale_list(project, capsys):
    folder = three_rows(project)
    result = folder / "result"
    assert run(folder, mixed(folder, years={"1": 2027, "2": 2028, "3": 2029})) == 0
    assert yearly(folder) == [f"long-planting-list-{year}.csv" for year in (2027, 2028, 2029)]
    # Files that are no yearly list of this plan: they stay.
    others = ["draft-long-planting-list-2029.csv", "long-planting-list-20290.csv", "long-planting-list-2029.csv.bak",
              "long-planting-list-year.csv", "short-planting-list-2029.csv"]
    for name in others:
        (result / name).write_text("kept\n", encoding="utf-8")
    capsys.readouterr()
    assert run(folder, mixed(folder, years={"1-2": 2027, "3": 2028})) == 0
    # Each removed list is named in one line of the output.
    removed = [line for line in capsys.readouterr().out.splitlines() if line.startswith("Removed the planting list")]
    assert removed == ["Removed the planting list of a year that is no longer in the file: "
                       "long-planting-list-2029.csv"]
    assert sorted(f.name for f in result.glob("*-planting-list-*")) == sorted(
        ["long-planting-list-2027.csv", "long-planting-list-2028.csv", *others])
    assert all((result / name).read_text(encoding="utf-8") == "kept\n" for name in others)
    # The lists that stay are those of the second run.
    assert table(result / "long-planting-list-2027.csv")[1:] == [["CA", "Corylus avellana", "3", "2"],
                                                                 ["QR", "Quercus robur", "3", "1"]]
    species = table(result / "long-species.csv")
    assert {r[8] for r in species[1:]} == {"2027", "2028"}


def test_a_list_with_other_columns_is_the_users_and_stays(project, capsys):
    folder = three_rows(project)
    own = folder / "result" / "long-planting-list-2026.csv"
    own.write_text("supplier,price\n", encoding="utf-8")
    assert run(folder, mixed(folder, years={"1-3": 2027})) == 0
    assert own.read_text(encoding="utf-8") == "supplier,price\n"
    assert "do not order from it: long-planting-list-2026.csv" in capsys.readouterr().out


def test_without_years_a_leftover_yearly_list_is_named(project, capsys):
    folder = three_rows(project)
    assert run(folder, mixed(folder, years={"1-3": 2027})) == 0
    capsys.readouterr()
    assert run(folder, mixed(folder)) == 0
    assert yearly(folder) == ["long-planting-list-2027.csv"]
    assert "do not order from it: long-planting-list-2027.csv" in capsys.readouterr().out


@pytest.mark.parametrize("years, code", [(None, 0), ({"1-3": 2027}, 1)])
def test_a_folder_that_cannot_be_listed(project, monkeypatch, capsys, years, code):
    folder = three_rows(project)
    content = mixed(folder, **({"years": years} if years else {}))

    def locked(self):
        raise PermissionError(13, "Permission denied", str(self))

    monkeypatch.setattr(assign_species.Path, "iterdir", locked)
    assert run(folder, content) == code
    printed = capsys.readouterr()
    assert (folder / "result" / "long-species.csv").is_file()
    if years:
        assert "cannot be removed" in printed.err
    else:
        assert "cannot be searched for planting lists" in printed.out and "trees on" in printed.out


def test_a_refused_run_removes_no_yearly_list(project, capsys):
    folder = three_rows(project)
    assert run(folder, mixed(folder, years={"1-2": 2027, "3": 2028})) == 0
    # A wrong file: nothing changes (`refused` compares the whole folder).
    assert "row 4" in refused(folder, mixed(folder, years={"1-4": 2027}), capsys)
    # A list that cannot be written: the earlier files come back and the list of 2028 stays.
    listing = folder / "result" / "long-planting-list.csv"
    listing.unlink()
    listing.mkdir()      # stands for a list that is open and locked in a spreadsheet
    assert "cannot be written" in refused(folder, mixed(folder, years={"1-3": 2027}), capsys)
    assert yearly(folder) == ["long-planting-list-2027.csv", "long-planting-list-2028.csv"]


def test_years_in_another_out_folder(project, tmp_path):
    folder = three_rows(project)
    out = tmp_path / "elsewhere"
    assert run(folder, mixed(folder, years={"1": 2027, "2-3": 2028}), "--out", str(out)) == 0
    assert run(folder, mixed(folder, years={"1-3": 2028}), "--out", str(out)) == 0
    assert sorted(f.name for f in out.iterdir()) == ["long-planting-list-2028.csv", "long-planting-list.csv",
                                                     "long-species.csv"]
    assert not (folder / "result" / "long-species.csv").exists()


def test_years_of_a_draft(project):
    folder = three_rows(project, ok=False)
    stale = folder / "result" / "draft-long-planting-list-2031.csv"
    stale.write_text("species,name,trees,rows\n", encoding="utf-8")
    assert run(folder, mixed(folder, years={"1-3": 2030}), "--plan", "long", "--draft") == 0
    assert yearly(folder, "draft-long") == ["draft-long-planting-list-2030.csv"]
    assert table(folder / "result" / "draft-long-species.csv")[1][8] == "2030"


def test_template_tells_about_years_and_holds_none(project, capsys):
    folder = three_rows(project)
    template = folder / "my-species.json"
    assert assign_species.main([str(folder), "--template", str(template)]) == 0
    out = capsys.readouterr().out
    assert '"years"' in out and "2027" in out
    assert "years" not in json.loads(template.read_text(encoding="utf-8"))
