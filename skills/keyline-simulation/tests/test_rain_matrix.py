"""The rain matrix: its task, the equal ripping length and the table of cases."""
from copy import deepcopy
import hashlib
import json
import re

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely import LineString, box

import compare_plans as c
import plan
import rain_matrix as r
import simulate

CRS = "EPSG:32633"
ROWS = (14.6, 22.6, 30.6, 38.6)
# SHA-256 of the task.json of the two commands of the matrix run below (all plans, and fixed length), pinned so that
# a change of the matrix shows up.
TASK_ALL = "f47e308c3bbe8b0be1faba8fe1f8af4205aee46ba9ac2e40a869dba0c4b6e285"
TASK_BUDGET = "823c54bcdda19518c744621e8194f714f7eba84a387b81fe3739719b662223dd"
JUDGING = (r"\b(ahead|behind|leads?|order changes|no clear difference|better|worse|best|worst|verdict|ties?"
           r"|rank\w*|judg\w*|recommend\w*|wins?)\b")


def design(path, plans, *, skip=(), valley=False):
    """An invented design folder: a tilted plane of 40 m by 40 m, rows along the contour. Or a tilted valley."""
    for name in ("result", "raster", "data"):
        (path / name).mkdir(parents=True)
    y, x = np.mgrid[52:0:-1, 0:52]
    with rasterio.open(path / "raster" / "work-dem.tif", "w", driver="GTiff", width=52, height=52, count=1,
                       dtype="float32", crs=CRS, transform=from_origin(0, 52, 1, 1)) as dst:
        dst.write((.05 * y + (.002 * (x - 26) ** 2 if valley else .01 * x)).astype("float32"), 1)
    gpd.GeoDataFrame(geometry=[box(6, 6, 46, 46)], crs=CRS).to_file(
        path / "data" / "boundary.gpkg", layer="boundary", driver="GPKG")
    for name, rows in plans.items():
        (path / "plans" / name).mkdir(parents=True)
        gpd.GeoDataFrame({"id": [f"r{i}" for i in range(len(rows))]},
                         geometry=[LineString([(8, north), (44, north)]) for north in rows], crs=CRS).to_file(
            path / "plans" / name / "pattern.gpkg", layer="rows", driver="GPKG")
        if name in skip:
            gpd.GeoDataFrame(geometry=[box(6, 6, 26, 46)], crs=CRS).to_file(
                path / "plans" / name / "no-rip.gpkg", layer="do_not_rip_area", driver="GPKG")
    (path / "result" / "plan.json").write_text(json.dumps({"sketch": False, "area_ha": .16, "plans": [
        {"id": name, "title": name.capitalize(), "ok": True, "tree_spacing_m": 4, "passes_m": None}
        for name in plans]}), encoding="utf-8")
    return path


def outcome(gains, base=10.):
    """A hand-made result. gains: plan -> case -> water gained over untreated land, m³."""
    cases = list(next(iter(gains.values())))
    def case(water):
        return {"infiltration_m3": water, "influx_m3": 0.}

    plans = [{"id": "untreated", "cases": {name: case(base) for name in cases}}]
    plans += [{"id": plan, "cases": {name: case(base + g) for name, g in own.items()}} for plan, own in gains.items()]
    return {"plans": plans}


def test_neighbours_are_the_next_coarser_and_finer_class():
    assert r.neighbours("loam") == ["silt-loam", "loam", "sandy-clay-loam"]
    assert r.neighbours("sand") == ["sand", "loamy-sand"]
    assert r.neighbours("clay") == ["silty-clay", "clay"]
    # Two classes share 0.10 cm/h. A neighbour has another conductivity.
    assert r.neighbours("clay-loam") == ["sandy-clay-loam", "clay-loam", "sandy-clay"]
    assert r.neighbours("silty-clay-loam") == ["sandy-clay-loam", "silty-clay-loam", "sandy-clay"]
    for soil in c.SOILS:
        rates = [c.SOILS[name][0] for name in r.neighbours(soil)]
        assert rates == sorted(rates, reverse=True) and len(set(rates)) == len(rates)


def test_task_holds_every_soil_moisture_and_ripping_assumption_per_storm(tmp_path, monkeypatch):
    path = design(tmp_path, {"full": ROWS, "half": ROWS[::2]})
    k, titles = r.matrix(path, "loam", [40, 60], 60)
    assert titles == {"full": "Full", "half": "Half"}
    assert set(k["states"]) == {f"{soil}-{state}{slot}" for soil in ("silt-loam", "loam", "sandy-clay-loam")
                                for state in ("moist", "wet") for slot in ("", "-slot")}
    one, _ = c.task(path, "silt-loam", 40, 60, sensitivity=True)
    for state in ("moist", "wet", "moist-slot", "wet-slot"):
        assert k["states"][f"silt-loam-{state}"] == one["states"][state]
    assert k["states"]["loam-wet-slot"]["multiplier"] == 1 and k["states"]["loam-wet"]["multiplier"] == 2
    assert list(k["rains"]) == ["storm-40", "storm-60"]
    assert [sum(mm for _, mm in rain["rain"]) for rain in k["rains"].values()] == pytest.approx([40, 60])
    assert [rain["starts"] for rain in k["rains"].values()] == ["2000-01-01T00:00:00Z", "2000-01-02T00:00:00Z"]
    assert {**k, "states": one["states"], "rains": one["rains"]} == one
    monkeypatch.chdir(path)
    before = deepcopy(k)
    plan.inputs(k)
    assert k == before


def test_long_storms_do_not_overlap_and_a_repeated_depth_is_refused(tmp_path):
    path = design(tmp_path, {"full": ROWS})
    k, _ = r.matrix(path, "sand", [12.5, 30], 2880)
    assert list(k["rains"]) == ["storm-12-5", "storm-30"]
    assert k["rains"]["storm-30"]["starts"] == "2000-01-04T00:00:00Z"
    plan.events(k["rains"])
    assert len(k["states"]) == 8
    with pytest.raises(ValueError, match="twice"):
        r.matrix(path, "loam", [40, 40], 60)
    with pytest.raises(ValueError, match="1 to 500"):
        r.matrix(path, "loam", [0], 60)


def test_geometry_only_drops_skip_from_every_plan(tmp_path):
    path = design(tmp_path, {"full": ROWS}, skip=("full",))
    k, _ = r.matrix(path, "loam", [40], 60)
    assert [p["id"] for p in k["plans"] if "skip" in p] == ["full"]
    bare, _ = r.matrix(path, "loam", [40], 60, geometry_only=True)
    assert not any("skip" in p for p in bare["plans"])
    for p in k["plans"]:
        p.pop("skip", None)
    assert bare == k


def test_equal_length_leaves_out_and_names_every_shorter_plan(tmp_path, monkeypatch):
    path = design(tmp_path, {"full": ROWS, "half": ROWS[::2], "cut": ROWS}, skip=("cut",))
    k, _ = r.matrix(path, "loam", [40], 60)
    monkeypatch.chdir(path)
    lengths = r.rippable(k)
    assert lengths == pytest.approx({"full": 144, "half": 72, "cut": 72})
    left_out = r.equal_length(k, lengths, 100)
    assert left_out == [("half", lengths["half"]), ("cut", lengths["cut"])]
    assert k["plans"] == [{"id": "untreated", "subsoiling": "none"},
                          {"id": "full", "subsoiling": "tree_row", "rows": "plans/full/pattern.gpkg|rows",
                           "tree_spacing_m": 4, "rip_budget_m": 100}]
    plan.inputs(k)
    with pytest.raises(ValueError, match="No plan"):
        r.equal_length(k, lengths, 200)
    for bad in (0, -1, float("nan")):
        with pytest.raises(ValueError):
            r.equal_length(k, lengths, bad)
    text = r.report(r.case_table(outcome({"full": {"a.storm": 1.}})), {}, rip_budget_m=100, lengths=lengths,
                    too_short=left_out)
    assert "half: 72.0 m" in text and "cut: 72.0 m" in text and "100 m" in text
    # A printed length is rounded down: it is always a budget that the plan can give.
    assert r.metres(4321.68) == "4,321.6 m" and r.metres(72) == "72.0 m"


def test_table_holds_every_case_and_marks_a_loss_in_words():
    values = outcome({"one": {"loam-wet.storm-40": 2., "loam-wet-slot.storm-40": -1.5},
                      "two": {"loam-wet.storm-40": 3., "loam-wet-slot.storm-40": -.0001}})
    main = {"conducts": True, "cross_section_m2": .01, "multiplier": 2}
    result = r.case_table(values, {"loam-wet": main, "loam-wet-slot": dict(main, multiplier=1.)})
    assert result["base"] == "untreated"
    assert [[row[key] for key in ("case", "soil", "moisture", "storm", "ripping")] for row in result["cases"]] == [
        ["loam-wet.storm-40", "loam", "wet", "storm-40", "slot and faster infiltration"],
        ["loam-wet-slot.storm-40", "loam", "wet", "storm-40", "slot alone"]]
    assert result["cases"][1]["gain_m3"] == pytest.approx({"one": -1.5, "two": -.0001})
    assert result["plans"]["one"]["gain_m3"] == {"min": -1.5, "min_case": "loam-wet-slot.storm-40",
                                                 "max": 2., "max_case": "loam-wet.storm-40"}
    text = r.report(result, {"one": "North"})
    assert "| Soil | Moisture | Storm | Ripping | North | two |" in text
    # A gain that prints as zero is not called a loss.
    assert "| loam | wet | storm-40 | slot alone | -1.500 m³ (less than untreated land) | +0.000 m³ |" in text
    assert "| North | -1.500 m³ (less than untreated land) | loam-wet-slot.storm-40 | +2.000 m³ |" in text
    assert "names no winner" in text and not re.search(JUDGING, text, re.IGNORECASE)
    values["plans"][1]["cases"]["dry.storm"] = {"infiltration_m3": 1.}
    with pytest.raises(ValueError, match="same cases"):
        r.case_table(values)


@pytest.mark.parametrize("conducts", [True, False])
@pytest.mark.parametrize("cross_section, multiplier, label", [
    (.01, 2., "slot and faster infiltration"), (.01, 1., "slot alone"), (.01, .5, "slot and slower infiltration"),
    (0., 2., "faster infiltration alone"), (0., 1., "both effects off"), (0., .5, "slower infiltration alone")])
def test_ripping_is_labelled_by_what_the_state_switches_on(cross_section, conducts, multiplier, label):
    """A strip without a cross-section holds and carries nothing, whatever "conducts" says."""
    assert r.ripping("a", {"conducts": conducts, "cross_section_m2": cross_section, "multiplier": multiplier}) == label


def test_without_task_json_only_the_names_of_compare_plans_label_a_state():
    assert [r.ripping(name, None) for name in ("wet-slot", "wet-none", "wet")] == [
        "slot alone", "both effects off", "not known"]


def test_a_sensitivity_run_of_compare_plans_keeps_every_state(tmp_path, monkeypatch, capsys):
    path = design(tmp_path / "run", {"full": ROWS, "half": ROWS[::2]})
    monkeypatch.chdir(tmp_path)
    first = tmp_path / "first"
    assert c.main([str(path), "--soil", "loam", "--sensitivity", "--out", str(first)]) == 0, capsys.readouterr().err
    out = tmp_path / "table"
    assert r.main(["--outcome", str(first / "outcome.json"), "--out", str(out)]) == 0, capsys.readouterr().err
    rows = json.loads((out / "cases.json").read_text(encoding="utf-8"))["cases"]
    assert {row["case"]: row["ripping"] for row in rows} == {
        f"{moisture}{end}.storm": label for moisture in ("moist", "wet") for end, label in (
            ("", "slot and faster infiltration"), ("-slot", "slot alone"), ("-none", "both effects off"))}
    assert all(row["soil"] is None and row["moisture"] in ("moist", "wet") for row in rows)
    text = (out / "cases.md").read_text(encoding="utf-8")
    assert "| – | moist | storm | both effects off | +0.000 m³ | +0.000 m³ |" in text
    assert "No design folder was given" in text and "is missing" not in text
    # The states come from the task.json beside the outcome. A task of another run is refused.
    task = json.loads((first / "task.json").read_text(encoding="utf-8"))
    task["states"]["wet-none"]["conducts"] = True
    (first / "task.json").write_text(json.dumps(task), encoding="utf-8")
    assert r.main(["--outcome", str(first / "outcome.json"), "--out", str(tmp_path / "other")]) == 1
    assert "another run" in capsys.readouterr().err


def test_report_names_the_outside_water_left_out(tmp_path):
    result = r.case_table(outcome({"one": {"wet.storm": 2.}, "two": {"wet.storm": 1.}}))
    assert r.inflow(tmp_path) is None
    text = r.report(result, {"one": "North"}, segments=None)
    assert "base/report/02-landform.json is missing" in text
    text = r.report(result, {"one": "North"}, segments=None, checked=False)
    assert "No design folder was given" in text and "is missing" not in text
    (tmp_path / "base" / "report").mkdir(parents=True)
    (tmp_path / "base" / "report" / "02-landform.json").write_text(
        json.dumps({"catchments": {"n_items": 3, "possible_inflow_segments": ["V2", "V10"]}}), encoding="utf-8")
    assert r.inflow(tmp_path) == ["V2", "V10"]
    text = r.report(result, {}, segments=["V2", "V10"])
    assert "V2, V10" in text and "left out" in text and "is missing" not in text and "was given" not in text
    text = r.report(result, {}, segments=[])
    assert "lists no valley segment" in text
    assert "model comparison, not a ripping plan" not in text
    assert "model comparison, not a ripping plan" in r.report(result, {}, geometry_only=True)


def test_matrix_run_tables_every_case(tmp_path, monkeypatch, capsys):
    """The simulation inputs are pinned to those of earlier commits."""
    moved = [north + .5 for north in ROWS]
    path = design(tmp_path / "run", {"full": ROWS, "copy": ROWS, "half": ROWS[::2], "moved": moved})
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "rain"
    assert r.main([str(path), "--soil", "loam", "--out", str(out)]) == 0, capsys.readouterr().err
    assert hashlib.sha256((out / "task.json").read_bytes()).hexdigest() == TASK_ALL
    result = json.loads((out / "cases.json").read_text(encoding="utf-8"))
    assert len(result["cases"]) == 12
    assert list(result["plans"]) == ["full", "copy", "half", "moved"]
    assert all(list(row["gain_m3"]) == list(result["plans"]) for row in result["cases"])
    assert all(row["gain_m3"]["full"] == row["gain_m3"]["copy"] for row in result["cases"])
    assert result["outside_water"] == {"file": "base/report/02-landform.json", "checked": True, "segments": None}
    text = (out / "cases.md").read_text(encoding="utf-8")
    assert "names no winner" in text and text.count("winner") == 1 and "is missing" in text
    assert not re.search(JUDGING, text, re.IGNORECASE)
    assert "| silt-loam | moist | storm-40 | slot and faster infiltration |" in text
    assert text in capsys.readouterr().out
    saved = json.loads((out / "outcome.json").read_text(encoding="utf-8"))

    # Any finished simulate run can be tabled again.
    again = tmp_path / "again"
    assert r.main(["--outcome", str(out / "outcome.json"), "--out", str(again)]) == 0
    assert json.loads((again / "cases.json").read_text(encoding="utf-8"))["cases"] == result["cases"]
    # The matrix run looked for the landform report; the table written again does not forget that.
    assert "is missing" in (again / "cases.md").read_text(encoding="utf-8")
    for option in (["--soil", "loam"], ["--rain", "60"], ["--minutes", "30"],
                   ["--rip-budget-m", "100"], ["--geometry-only"]):
        assert r.main(["--outcome", str(out / "outcome.json"), *option, "--out", str(tmp_path / "refused")]) == 1
        assert f"{option[0]} cannot be used with --outcome" in capsys.readouterr().err
    saved["plans"][1]["cases"]["loam-wet.storm-40"]["infiltration_m3"] += 1
    (tmp_path / "changed.json").write_text(json.dumps(saved), encoding="utf-8")
    assert r.main(["--outcome", str(tmp_path / "changed.json"), "--out", str(tmp_path / "third")]) == 1
    assert "changed" in capsys.readouterr().err

    # The same length of ripping on every plan; the shorter ones are named.
    budget = tmp_path / "budget"
    assert r.main([str(path), "--soil", "loam", "--rip-budget-m", "100", "--geometry-only",
                   "--out", str(budget)]) == 0
    printed = capsys.readouterr().out
    assert "half: 72.0 m" in printed and "full: 144.0 m" in printed
    assert hashlib.sha256((budget / "task.json").read_bytes()).hexdigest() == TASK_BUDGET
    result = json.loads((budget / "cases.json").read_text(encoding="utf-8"))
    assert [name for name, _ in result["too_short"]] == ["half"]
    assert list(result["plans"]) == ["full", "copy", "moved"]
    # Read again, the run keeps its mark, its fixed length and what it left out.
    assert r.main(["--outcome", str(budget / "outcome.json"), "--out", str(tmp_path / "marked")]) == 0
    marked = json.loads((tmp_path / "marked" / "cases.json").read_text(encoding="utf-8"))
    for key in ("geometry_only", "rip_budget_m", "rippable_m", "too_short"):
        assert marked[key] == result[key] and result[key]
    text = (tmp_path / "marked" / "cases.md").read_text(encoding="utf-8")
    for part in ("model comparison, not a ripping plan", "uses 100 m of ripping",
                 "shorter than that: half: 72.0 m."):
        assert part in text
    capsys.readouterr()
    assert r.main([str(path), "--soil", "loam", "--out", str(budget)]) == 1
    assert "already exists" in capsys.readouterr().err


def test_water_let_in_from_outside_is_named_and_not_called_left_out(tmp_path, monkeypatch, capsys):
    path = design(tmp_path / "run", {"full": ROWS})
    monkeypatch.chdir(path)
    k, _ = c.task(path, "loam", 40, 60)
    k["terrain"] |= {"outer": [[26.5, 45.5, 1500]], "fitting_m": 3}
    k["states"]["moist"]["outer_fraction"] = .5
    simulate.run_it(k, tmp_path / "first")
    out = tmp_path / "table"
    assert r.main(["--outcome", str(tmp_path / "first" / "outcome.json"), "--out", str(out)]) == 0, \
        capsys.readouterr().err
    rows = json.loads((out / "cases.json").read_text(encoding="utf-8"))["cases"]
    assert {row["case"]: row["influx_m3"] for row in rows} == pytest.approx({"moist.storm": 30, "wet.storm": 0})
    text = (out / "cases.md").read_text(encoding="utf-8")
    assert ("in these cases: moist.storm. Their gains include it. "
            "In all other cases the model let none in.") in text
    for claim in ("left out", "no water in", "Whether this covers"):
        assert claim not in text


def test_inflow_in_only_some_cases_says_what_was_not_checked():
    values = outcome({"one": {"moist.storm": 1., "wet.storm": 1.}})
    values["plans"][1]["cases"]["moist.storm"]["influx_m3"] = 30.
    result = r.case_table(values)
    others = "In all other cases the model let none in."
    unchecked = " Whether this covers the segments below was not checked."
    text = r.report(result, {}, segments=["V2"])
    assert f"Their gains include it. {others}{unchecked}" in text and "valley segments V2" in text
    for segments, checked in ((None, True), ([], True), (None, False)):
        text = r.report(result, {}, segments=segments, checked=checked)
        assert others in text and unchecked not in text
    values["plans"][1]["cases"]["wet.storm"]["influx_m3"] = 1.
    assert others not in r.report(r.case_table(values), {}, segments=["V2"])


def test_a_table_written_again_keeps_the_facts_of_its_own_run(tmp_path, monkeypatch, capsys):
    path = design(tmp_path / "run", {"full": ROWS})
    plan_json = path / "result" / "plan.json"
    plan_json.write_text(plan_json.read_text(encoding="utf-8").replace('"ok": true', '"ok": false'), encoding="utf-8")
    (path / "base" / "report").mkdir(parents=True)
    (path / "base" / "report" / "02-landform.json").write_text(
        json.dumps({"catchments": {"possible_inflow_segments": ["V2"]}}), encoding="utf-8")
    monkeypatch.setattr(c, "fit_grid", lambda task: "All plans use a shifted grid.")
    monkeypatch.chdir(tmp_path)
    first, again = tmp_path / "first", tmp_path / "again"
    assert r.main([str(path), "--soil", "loam", "--out", str(first)]) == 0, capsys.readouterr().err
    outcome_file = str(first / "outcome.json")
    assert r.main(["--outcome", outcome_file, "--out", str(again)]) == 0, capsys.readouterr().err
    for out in (first, again):
        text = (out / "cases.md").read_text(encoding="utf-8")
        for part in ("| Full (draft) |", "valley segments V2", "All plans use a shifted grid."):
            assert part in text

    # A design folder that is not there is refused, not read as one without a landform report.
    capsys.readouterr()
    assert r.main([str(tmp_path / "nosuch"), "--outcome", outcome_file, "--out", str(tmp_path / "typo")]) == 1
    assert "No such design folder" in capsys.readouterr().err

    # cases.json of another run beside the outcome is refused.
    facts = json.loads((first / "cases.json").read_text(encoding="utf-8"))
    assert facts["outcome_id_value"] == json.loads((first / "outcome.json").read_text(encoding="utf-8"))["id_value"]
    (first / "cases.json").write_text(json.dumps(dict(facts, outcome_id_value="0" * 64)), encoding="utf-8")
    assert r.main(["--outcome", outcome_file, "--out", str(tmp_path / "foreign")]) == 1
    assert "belongs to another run" in capsys.readouterr().err
    assert not (tmp_path / "foreign").exists()

    # cases.json that is no JSON object is refused without a traceback.
    (first / "cases.json").write_text("[]", encoding="utf-8")
    assert r.main(["--outcome", outcome_file, "--out", str(tmp_path / "list")]) == 1
    assert "cases.json is not a JSON object" in capsys.readouterr().err
    assert not (tmp_path / "list").exists()


def test_a_design_folder_does_not_erase_the_checked_inflow_segments(tmp_path, monkeypatch, capsys):
    path = design(tmp_path / "run", {"full": ROWS})
    landform = path / "base" / "report" / "02-landform.json"
    landform.parent.mkdir(parents=True)
    landform.write_text(json.dumps({"catchments": {"possible_inflow_segments": ["V2"]}}), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    assert r.main([str(path), "--soil", "loam", "--out", str(tmp_path / "first")]) == 0, capsys.readouterr().err
    outcome_file = str(tmp_path / "first" / "outcome.json")

    # A folder without a landform report keeps the carried segments.
    landform.unlink()
    kept = tmp_path / "kept"
    assert r.main([str(path), "--outcome", outcome_file, "--out", str(kept)]) == 0, capsys.readouterr().err
    facts = json.loads((kept / "cases.json").read_text(encoding="utf-8"))
    assert facts["outside_water"] == {"file": "base/report/02-landform.json", "checked": True, "segments": ["V2"]}
    assert "valley segments V2" in (kept / "cases.md").read_text(encoding="utf-8")

    # A folder whose landform report disagrees with them is refused.
    landform.write_text(json.dumps({"catchments": {"possible_inflow_segments": []}}), encoding="utf-8")
    capsys.readouterr()
    assert r.main([str(path), "--outcome", outcome_file, "--out", str(tmp_path / "other")]) == 1
    assert "other inflow segments" in capsys.readouterr().err
    assert not (tmp_path / "other").exists()
