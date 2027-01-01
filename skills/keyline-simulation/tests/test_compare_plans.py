"""The task that compare_plans builds from a design folder, and its table."""
import hashlib
import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely import LineString, box

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import compare_plans as c


def folder(tmp_path, **plan):
    (tmp_path / "result").mkdir()
    (tmp_path / "raster").mkdir()
    with rasterio.open(tmp_path / "raster" / "work-dem.tif", "w", driver="GTiff", width=4, height=4, count=1,
                       dtype="float32", crs="EPSG:32633", transform=from_origin(0, 4, 1, 1)) as dst:
        dst.write(np.zeros((1, 4, 4), "float32"))
    data = {"sketch": False, "area_ha": 100, "plans": [
        {"id": "long", "title": "Long rows", "ok": True, "tree_spacing_m": 4, "passes_m": None},
        {"id": "wide", "title": "Wider alleys", "ok": False, "tree_spacing_m": 4, "passes_m": 100}], **plan}
    (tmp_path / "result" / "plan.json").write_text(json.dumps(data), encoding="utf-8")
    return tmp_path


def test_task(tmp_path):
    k, titles = c.task(folder(tmp_path), "loam", 30, 60)
    assert [p["id"] for p in k["plans"]] == ["untreated", "long", "wide"]
    assert [p["subsoiling"] for p in k["plans"]] == ["none", "tree_row", "everything"]
    assert sum(mm for _, mm in k["rains"]["storm"]["rain"]) == pytest.approx(30)
    assert sum(s for s, _ in k["rains"]["storm"]["rain"]) == 3600
    assert k["states"]["wet"]["suction_mm"] < k["states"]["moist"]["suction_mm"]
    assert 1e6 / k["terrain"]["merging"] ** 2 <= c.MAX_CELLS
    assert "draft" in titles["wide"] and "draft" not in titles["long"]


@pytest.mark.parametrize("budget", [None, 10.])
@pytest.mark.parametrize("risk", [{"risk_share": .001}, {"steep_m": 0., "to_valley_m": 5.},
                                  {"steep_m": 3., "to_valley_m": 0.}])
def test_missing_no_rip_area_stops_comparison_even_on_an_older_run(tmp_path, budget, risk):
    p = dict(id="water", title="Water", ok=True, tree_spacing_m=5, passes_m=None, **risk)
    path = folder(tmp_path, plans=[p])
    with pytest.raises(ValueError, match="no-rip.gpkg"):
        c.task(path, "loam", 30, 60, rip_budget_m=budget)
    mask = path / "plans/water/no-rip.gpkg"
    mask.parent.mkdir(parents=True)
    mask.write_bytes(b"old run")
    k, _ = c.task(path, "loam", 30, 60, rip_budget_m=budget)
    assert k["plans"][1]["skip"] == "plans/water/no-rip.gpkg|do_not_rip_area"


@pytest.mark.parametrize("file", ["pattern.gpkg", "passes.gpkg", "no-rip.gpkg"])
def test_check_every_measured_ripping_input_before_the_rain_run(tmp_path, file):
    files = tmp_path / "plans/long"
    files.mkdir(parents=True)
    checks = {}
    for name in ("pattern.gpkg", "passes.gpkg", "no-rip.gpkg"):
        (files / name).write_bytes(name.encode())
        checks[name] = c.sha(files / name)
    p = dict(id="long", title="Rows", ok=False, tree_spacing_m=5, passes_m=11, file_sha256=checks)
    path = folder(tmp_path, plans=[p])
    c.task(path, "loam", 30, 60)
    (files / file).write_bytes(b"different drawing")
    with pytest.raises(ValueError, match=file):
        c.task(path, "loam", 30, 60)
    (files / file).unlink()
    with pytest.raises((OSError, ValueError), match=file):
        c.task(path, "loam", 30, 60)


def test_missing_exclusion_layer_cannot_silently_shrink_the_avoid_list(tmp_path):
    path = folder(tmp_path, avoided=["Road", "Pond"])
    avoid = path / "data/avoid.gpkg"
    avoid.parent.mkdir()
    shape = gpd.GeoDataFrame(geometry=[box(1, 1, 2, 2)], crs="EPSG:32633")
    for name in ("avoid_1", "avoid_3"):  # An unused input can leave a gap in the layer numbers.
        with pytest.raises(ValueError, match="avoid.gpkg"):
            c.task(path, "loam", 30, 60)
        shape.to_file(avoid, layer=name)
    k, _ = c.task(path, "loam", 30, 60)
    assert set(k["terrain"]["exclude"]) == {"data/avoid.gpkg|avoid_1", "data/avoid.gpkg|avoid_3"}


def test_a_stray_skip_file_cannot_change_a_measured_plan(tmp_path):
    files = tmp_path / "plans/long"
    files.mkdir(parents=True)
    rows = files / "pattern.gpkg"
    rows.write_bytes(b"rows")
    p = dict(id="long", title="Rows", ok=True, tree_spacing_m=5, passes_m=None,
             risk_share=0., file_sha256={rows.name: c.sha(rows)})
    path = folder(tmp_path, plans=[p])
    k, _ = c.task(path, "loam", 30, 60)
    assert "skip" not in k["plans"][1]
    (files / "no-rip.gpkg").write_bytes(b"from another drawing")
    with pytest.raises(ValueError, match="no-rip.gpkg"):
        c.task(path, "loam", 30, 60)


@pytest.mark.parametrize("budget", [None, 3.5])
def test_rain_comparison_uses_the_measured_site(tmp_path, budget, capsys):
    def save(layer, geom, file):
        if file.exists():
            file.unlink()
        gpd.GeoDataFrame(geometry=[geom], crs="EPSG:32633").to_file(file, layer=layer)

    def fingerprint(g):
        return hashlib.sha256(g.normalize().wkb).hexdigest()

    p = dict(id="water", title="Water", ok=True, tree_spacing_m=5, passes_m=None)
    site = folder(tmp_path, plans=[p], avoided=["Road"])
    data = site / "data"
    data.mkdir()
    rows = site / "plans/water"
    rows.mkdir(parents=True)
    dem = site / "raster/work-dem.tif"
    land, road = box(0, 0, 4, 4), box(0, 1, 1, 2)
    save("boundary", land, data / "boundary.gpkg")
    save("road", road, data / "avoid.gpkg")
    save("rows", LineString([(2, 1), (2, 3)]), rows / "pattern.gpkg")
    files = {"pattern.gpkg": c.sha(rows / "pattern.gpkg")}
    m = dict(boundary_sha256=fingerprint(land), exclude_sha256=fingerprint(road),
             sha256={"work-dem.tif": c.sha(dem)}, tree_spacing_m=5, file_sha256=files)
    report = rows / "summary.json"
    report.write_text(json.dumps(m))

    def run():
        return c.task(site, "loam", 30, 60, rip_budget_m=budget)[0]

    old = run()  # The first planner stored the measurement but no file checks in plan.json.
    assert "metrics" not in old["plans"][1]
    save("road", box(1, 1, 2, 2), data / "avoid.gpkg")
    with pytest.raises(ValueError, match="exclusions"):
        run()
    save("road", road.reverse(), data / "avoid.gpkg")
    assert run() == old
    p["file_sha256"] = {**files, "summary.json": c.sha(report)}
    index = site / "result/plan.json"

    def update():
        index.write_text(json.dumps(dict(sketch=False, area_ha=100, avoided=["Road"], plans=[p])))

    update()
    assert run() == old
    report.write_text(json.dumps(m) + " ")
    with pytest.raises(ValueError, match="summary.json"):
        run()
    report.unlink()
    with pytest.raises(ValueError, match="summary.json"):
        run()
    report.write_text(json.dumps(m))
    p["tree_spacing_m"] = 5.000049
    update()
    assert run()["plans"][1]["tree_spacing_m"] == 5.000049
    p["tree_spacing_m"] = 5.000051
    update()
    with pytest.raises(ValueError, match="tree spacing"):
        run()
    p["tree_spacing_m"] = 5
    update()
    save("boundary", box(0, 0, 4, 5), data / "boundary.gpkg")
    with pytest.raises(ValueError, match="boundary"):
        run()
    save("boundary", land, data / "boundary.gpkg")
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"), rasterio.open(dem, "r+") as dst:
        dst.write_mask(np.eye(4, dtype=bool))
    assert c.sha(dem) == m["sha256"]["work-dem.tif"]
    with pytest.raises(ValueError, match="external mask"):
        run()
    Path(str(dem) + ".msk").unlink()
    assert run() == old
    with rasterio.open(dem, "r+") as dst:
        dst.write(np.ones((4, 4), dtype="float32"), 1)
    with pytest.raises(ValueError, match="terrain"):
        run()
    del p["file_sha256"]
    report.unlink()
    update()
    assert run() == old
    assert "no plans/water/summary.json" in capsys.readouterr().err


def test_sketch_is_refused(tmp_path):
    with pytest.raises(ValueError, match="sketch"):
        c.task(folder(tmp_path, sketch=True, plans=[]), "loam", 30, 60)


def test_soils_get_tighter_with_clay():
    k = [c.SOILS[s][0] for s in ("sand", "loamy-sand", "sandy-loam", "loam", "clay-loam", "clay")]
    assert k == sorted(k, reverse=True)


def test_gain_per_km_uses_the_simulated_rip_length():
    def plan(name, length, soaked):
        base = dict(subsoiling_m=length, infiltration_m3=soaked, outflow_m3=0.,
                    lower_quarter_mm=0., cv=0., peak_l_s=0.)
        return dict(id=name, cases={"moist.storm": base, "wet.storm": dict(base, infiltration_m3=0.)})

    outcome = dict(area_m2=1000, cell_m=1,
                   plans=[plan("untreated", 0, 40), plan("short", 500, 43),
                          plan("long", 2000, 38), plan("none", 0, 40)])
    text = c.table(outcome, {"short": "Short", "long": "Long", "none": "All skipped"}, "loam", 40, 60)
    assert "| 500 m | +6.00 m³/km |" in text
    assert "| 2,000 m | -1.00 m³/km |" in text
    assert "| 0 m | – |" in text
    assert "inf%" not in text and "nan" not in text.lower()
    assert "| All skipped | 0.0 mm | +0.0 m³ |" in text
    assert "Slot alone" not in text
    assert "Modelled rip pieces" not in text  # Earlier results did not record individual pieces.
    for length in (12.5, .001):
        outcome["plans"] = [plan("untreated", 0, 1), plan("short", length, 2)]
        text = c.table(outcome, {"short": "Short"}, "loam", 40, 60, rip_budget_m=length)
        assert "each eligible stretch of that plan" in text
        assert f"uses {length} m of ripping" in text
        assert text.count(f"| {length} m |") == 2


def test_table_does_not_describe_mixed_rules_as_one_treatment():
    plans = [dict(id="untreated"), dict(id="one", fewest_rip_pieces=True)]
    outcome = dict(area_m2=1000, cell_m=1, plans=plans)
    with pytest.raises(ValueError, match="fixed length"):
        c.table(outcome, {}, "loam", 40, 60)
    plans.append(dict(id="two"))
    with pytest.raises(ValueError, match="same ripping rule"):
        c.table(outcome, {}, "loam", 40, 60, rip_budget_m=42)


def test_controls_keep_soil_and_rain_fixed(tmp_path):
    path = folder(tmp_path)
    normal, _ = c.task(path, "loam", 40, 60)
    controls, _ = c.task(path, "loam", 40, 60, sensitivity=True)
    assert {**controls, "states": normal["states"]} == normal
    assert set(normal["states"]) == {"moist", "wet"}
    for name, soil in normal["states"].items():
        assert controls["states"][name] == soil
        assert controls["states"][name + "-slot"] == dict(soil, multiplier=1)
        assert controls["states"][name + "-none"] == dict(soil, multiplier=1, cross_section_m2=0, conducts=False)


def test_same_budget_for_rows_and_plans_with_passes(tmp_path):
    path = folder(tmp_path)
    original, _ = c.task(path, "loam", 40, 60, sensitivity=True)
    limited, _ = c.task(path, "loam", 40, 60, sensitivity=True, rip_budget_m=42)
    assert limited["plans"][0] == {"id": "untreated", "subsoiling": "none"}
    for p in limited["plans"][1:]:
        assert p.pop("rip_budget_m") == 42
    assert limited == original
    few, _ = c.task(path, "loam", 40, 60, rip_budget_m=42, fewest_rip_pieces=True)
    assert "fewest_rip_pieces" not in few["plans"][0]
    assert all(p["fewest_rip_pieces"] and p["rip_budget_m"] == 42 for p in few["plans"][1:])
    with pytest.raises(ValueError, match="needs --rip-budget-m"):
        c.task(path, "loam", 40, 60, fewest_rip_pieces=True)
    for bad in (True, 0, -1, .0001, np.nan, np.inf):
        with pytest.raises(ValueError):
            c.task(path, "loam", 40, 60, rip_budget_m=bad)


@pytest.mark.parametrize("budget, expected", [
    ([], "0.4 m² (10.0%)"),
    (["--rip-budget-m", "0.5"], "0.2 m² (5.0%)"),
    (["--rip-budget-m", "0.5", "--fewest-rip-pieces"], "0.2 m² (5.0%)"),
])
def test_rain_report_measures_the_fitted_strip_on_the_water_grid(tmp_path, monkeypatch, budget, expected):
    path = folder(tmp_path, area_ha=.000324, plans=[
        dict(id="one", title="Rows", ok=True, tree_spacing_m=4, passes_m=None)])
    monkeypatch.chdir(path)
    rows = path / "plans" / "one"
    rows.mkdir(parents=True)
    (path / "data").mkdir()

    def write(file, layer, geometry):
        gpd.GeoDataFrame({"id": [1]}, geometry=[geometry], crs="EPSG:32633").to_file(file, layer=layer)

    # The polygon covers 3.24 m², but the four water cells cover 4 m².
    # The strip straddles two rows of cells. Skipping the middle leaves 1 m.
    write(path / "data/boundary.gpkg", "boundary", box(1.1, 1.1, 2.9, 2.9))
    write(rows / "pattern.gpkg", "rows", LineString([(1.25, 2), (2.75, 2)]))
    write(rows / "no-rip.gpkg", "do_not_rip_area", box(1.75, 1, 2.25, 3))
    assert c.main([str(path), "--soil", "loam", "--sensitivity", "--out", "rain", *budget]) == 0
    text = (path / "rain/rain.md").read_text(encoding="utf-8")
    assert "The grid covers 4.0 m²" in text
    assert "| Highest 5-minute average outflow |" in text
    assert "assumes no inflow from outside" in text
    assert text.count("## Modelled rip pieces") == 1
    assert text.count("| No ripping | 0 m | 0 | – | – |") == 1
    pieces = "0.5 m | 2 | 0.25 m | 0.25 m" if budget else "1 m | 2 | 0.5 m | 0.5 m"
    if "--fewest-rip-pieces" in budget:
        pieces = "0.5 m | 1 | 0.5 m | 0.5 m"
        assert "Fewest pieces" in text and "each eligible stretch" not in text
    else:
        assert "Fewest pieces" not in text
    assert text.count(f"| Rows | {pieces} |") == 1
    for run in ("Main run", "Slot alone"):
        assert text.count(f"| {run} | Rows | {expected} |") == 2
    assert text.count("| Both effects off | Rows | 0 m² (0.0%) |") == 2
    assert text.count("| No ripping | 0 m² (0.0%) |") == 6


def test_nominal_pieces_distinguish_tiny_lengths_from_no_ripping():
    case = dict(subsoiling_m=0., infiltration_m3=1., outflow_m3=0., lower_quarter_mm=0., cv=0., peak_l_s=0.)
    base = dict(id="untreated", cases={s + ".storm": case for s in c.EMPTY_PORES},
                nominal_subsoiling_m=0., nominal_piece_count=0, nominal_shortest_piece_m=None, nominal_median_piece_m=None)
    rows = dict(id="rows", cases={s + ".storm": dict(case, subsoiling_m=.001) for s in c.EMPTY_PORES},
                nominal_subsoiling_m=.001, nominal_piece_count=4, nominal_shortest_piece_m=.0001, nominal_median_piece_m=.0002)
    outcome = dict(area_m2=1000, cell_m=1, plans=[base, rows])
    text = c.table(outcome, {"rows": "Rows (draft)"}, "loam", 40, 60, rip_budget_m=.001)
    assert "| Rows (draft) | 0.001 m | 4 | <0.001 m | <0.001 m |" in text


def test_outflow_uses_matching_unrounded_reference_and_strip_width(tmp_path):
    task, _ = c.task(folder(tmp_path), "loam", 40, 60, sensitivity=True)
    states = task["states"]
    states["wet"]["width_m"] = .8
    states["moist-slot"]["width_m"] = .2
    base, rows = [dict(id=name, cases={}, subsoiling_m=999, nominal_subsoiling_m=999)
                  for name in ("untreated", "one")]
    for state, before, after in [("moist", 10.4, 7.8), ("moist-slot", 40, 50), ("moist-none", 12, 12),
                                 ("wet", 0, 2), ("wet-slot", .49, 4), ("wet-none", .5, .5)]:
        case = dict(infiltration_m3=10, subsoiling_m=0, outflow_m3=before, lower_quarter_mm=0, cv=0, peak_l_s=0)
        base["cases"][state + ".storm"] = case
        rows["cases"][state + ".storm"] = dict(case, subsoiling_m=50 if state == "wet" else 100, outflow_m3=after)
    outcome = dict(area_m2=1000, outer_m2=1234, cell_m=1, plans=[base, rows])
    text = c.table(outcome, {"one": "Rows"}, "loam", 40, 60, states=states)
    assert "1,234.0 m² of outside catchments" in text and "assumes no inflow" not in text
    assert "| Main run | No ripping | 0 m² (0.0%) | 10 m³ | – |" in text
    assert "| Main run | Rows | 40.0 m² (4.0%) | 8 m³ | -25.0% |" in text
    assert "| Slot alone | Rows | 20.0 m² (2.0%) | 50 m³ | +25.0% |" in text
    assert "| Both effects off | Rows | 0 m² (0.0%) | 12 m³ | 0.0% |" in text
    assert "| Main run | Rows | 40.0 m² (4.0%) | 2 m³ | – |" in text
    assert "| Slot alone | Rows | 40.0 m² (4.0%) | 4 m³ | – |" in text
    assert "| Both effects off | Rows | 0 m² (0.0%) | <1 m³ | – |" in text


def test_gain_uses_matching_control_for_each_soil_and_effect():
    def plan(name, shift):
        cases = {}
        for i, state in enumerate(c.EMPTY_PORES, 1):
            for effect, base, delta in [("", 10, 2), ("-slot", 11, -1), ("-none", 12, 0)]:
                cases[state + effect + ".storm"] = dict(infiltration_m3=base + delta * shift * i,
                    subsoiling_m=shift * 250, outflow_m3=0, lower_quarter_mm=0, cv=0, peak_l_s=0)
        return dict(id=name, cases=cases)

    result = dict(area_m2=1000, cell_m=1, plans=[plan("untreated", 0), plan("one", 1)])
    text = c.table(result, {"one": "Rows"}, "loam", 40, 60)
    assert "| Rows | +2.000 m³ | -1.000 m³ | +0.000 m³ |" in text
    assert "| Rows | +4.000 m³ | -2.000 m³ | +0.000 m³ |" in text
    assert text.count("The gain changes sign with the slot alone for Rows.") == 2
    assert "New flow along a ripped strip" not in text
    assert "The run with both effects off differs" not in text
    result["plans"][1]["cases"]["wet-none.storm"]["infiltration_m3"] += .1
    result["plans"][1]["cases"]["wet-slot.storm"]["infiltration_m3"] = 11.0001
    text = c.table(result, {"one": "Rows"}, "loam", 40, 60)
    assert text.count("The gain changes sign with the slot alone for Rows.") == 1
    assert text.count("The run with both effects off differs from untreated land for Rows.") == 1


def test_strip_warning_is_specific_to_plan_soil_and_reference():
    def plan(name):
        record = dict(infiltration_m3=10., subsoiling_m=0., outflow_m3=0., lower_quarter_mm=0., cv=0., peak_l_s=0.)
        return dict(id=name, cases={f"{state}{tag}.storm": record for state in c.EMPTY_PORES
                                   for tag in ("", "-slot", "-none")})

    def load(base, name, key):
        return dict(base=base, candidate=name, load={key: {"new_strip": {"max_strip_peak_l_s": 1.2}}})

    first = load("untreated", "one", "moist.storm")
    second = load("untreated", "two", "wet-slot.storm")
    log = [dict(vs_base=first, vs_previous=first, vs_earthwork=None),
           dict(vs_base=second, vs_previous=load("one", "two", "moist.storm"), vs_earthwork=None)]
    result = dict(area_m2=1000, cell_m=1, plans=list(map(plan, ["untreated", "one", "two"])), log=log)
    text = c.table(result, {"one": "North", "two": "South (draft)"}, "loam", 40, 60)
    moist, wet = text.split("## Wet soil")
    assert moist.count("- North (main run)") == 1 and "- South" not in moist
    assert wet.count("- South (draft) (slot alone)") == 1 and "- North" not in wet
    assert "receiving ground" in text
