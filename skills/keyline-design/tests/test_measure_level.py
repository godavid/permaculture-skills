"""measure_level: how far the drawn rows depart from level, on a synthetic plane.

Surface "b" is the plane z = 100 + 0.09 * (y - 250) in local coordinates: the contour of 104.5 m
is the line y = 300, and a row moved d metres uphill lies 0.09 * d metres above that level.
"""
import csv
import hashlib
import json

from affine import Affine
import numpy as np
import pytest
import rasterio
from shapely import LineString

import common
import measure_level
import plan_io
from conftest import write_raster, write_valley_distance
from plan_folder import finished_plan, listener, remote_raster

SLOPE = 0.09
LEVEL = 104.5          # the height of the plane on y = 300
HEADER = ["row_no", "row", "kind", "length_m", "planned_level_m", "max_dev_m", "p90_dev_m", "mean_abs_dev_m",
          "within_tol_share", "worst_at_m"]


def line(y, x0=0.0, x1=120.0):
    return LineString([(x0, y), (x1, y)])


def measure(folder, capsys, *arguments, name="long"):
    """Run the tool. Output: (exit code, printed text, CSV rows by row id, the JSON report)."""
    code = measure_level.main([str(folder), *map(str, arguments)])
    text = capsys.readouterr().out
    out = folder / "result"
    with open(out / f"{name}-level.csv", newline="", encoding="utf-8") as f:
        table = list(csv.DictReader(f))
    report = json.loads((out / f"{name}-level.json").read_text(encoding="utf-8"))
    return code, text, {r["row"]: r for r in table}, report


def files(folder):
    return {str(f.relative_to(folder)): hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(folder.rglob("*")) if f.is_file()}


def test_row_on_its_contour_departs_zero(project, capsys):
    folder = finished_plan(project("b"), [line(300)], level_m=LEVEL)
    before = files(folder)
    code, text, rows, report = measure(folder, capsys)
    assert code == 0
    with open(folder / "result" / "long-level.csv", newline="", encoding="utf-8") as f:
        assert next(csv.reader(f)) == HEADER
    row = rows["K1-k0"]
    assert (row["row_no"], row["kind"]) == ("1", "guide")
    assert float(row["length_m"]) == pytest.approx(120.0)
    assert float(row["planned_level_m"]) == pytest.approx(LEVEL)
    assert float(row["max_dev_m"]) == pytest.approx(0.0, abs=1e-3)
    assert float(row["mean_abs_dev_m"]) == pytest.approx(0.0, abs=1e-3)
    assert float(row["within_tol_share"]) == 1.0
    assert report["guide"]["rows"] == 1 and report["guide"]["rows_beyond_tolerance"] == 0
    assert report["guide"]["missing_samples"] == 0
    # The surface, the tolerance and the assumptions are named.
    assert report["surface"].endswith("work-dem.tif") and "work-dem.tif" in text
    assert report["tolerance_m"] == 0.05 and report["tolerance_source"] == "guidelines.contour_tol_m"
    assert report["assumptions"]
    assert "not a level in the field" in text
    assert any("not a level in the field" in t for t in report["assumptions"])
    # Nothing but the two tables is written.
    after = files(folder)
    assert set(after) - set(before) == {"result/long-level.csv", "result/long-level.json"}
    assert all(after[name] == before[name] for name in before)


def test_row_moved_uphill_departs_slope_times_distance(project, capsys):
    rows = {"K1": [line(302)], "K2": [line(298)], "K3": [LineString([(0, 300), (60, 300), (120, 303)])]}
    folder = finished_plan(project("b"), rows, level_m=LEVEL)
    code, _, table, report = measure(folder, capsys)
    assert code == 0                                    # informational: above the tolerance is no failure
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(SLOPE * 2, abs=1e-3)
    assert float(table["K1-k0"]["p90_dev_m"]) == pytest.approx(SLOPE * 2, abs=1e-3)
    assert float(table["K1-k0"]["mean_abs_dev_m"]) == pytest.approx(SLOPE * 2, abs=1e-3)
    assert float(table["K1-k0"]["within_tol_share"]) == 0.0
    # Below the level the departure is negative.
    assert float(table["K2-k0"]["max_dev_m"]) == pytest.approx(-SLOPE * 2, abs=1e-3)
    # The worst place is a chainage: the end of the row that climbs 3 m over its second half.
    bent = table["K3-k0"]
    assert float(bent["max_dev_m"]) == pytest.approx(SLOPE * 3, abs=1e-3)
    assert float(bent["worst_at_m"]) == pytest.approx(float(bent["length_m"]), abs=0.01)
    assert float(bent["length_m"]) == pytest.approx(60 + np.hypot(60, 3), abs=0.01)
    assert report["guide"]["rows"] == 3 and report["guide"]["rows_beyond_tolerance"] == 3
    assert report["guide"]["max_dev_m"] == pytest.approx(SLOPE * 3, abs=1e-3)
    assert report["guide"]["worst_row_no"] == 3


def test_guide_and_offset_rows_are_summarised_separately(project, capsys):
    # The offset row climbs 6 m of ground distance: it is not level, and it must not count as an error.
    rows = [line(300), LineString([(0, 325), (120, 331)]), line(275)]
    folder = finished_plan(project("b"), rows, k=[0, 1, -1], level_m=LEVEL, settings={"bundle.straightness_m": 0.0})
    code, text, table, report = measure(folder, capsys)
    assert code == 0
    assert [table[i]["kind"] for i in ("K1-k-1", "K1-k0", "K1-k+1")] == ["offset", "guide", "offset"]
    assert [table[i]["row_no"] for i in ("K1-k-1", "K1-k0", "K1-k+1")] == ["1", "2", "3"]
    # An offset row has no planned level; its departure is from its own median height.
    assert table["K1-k+1"]["planned_level_m"] == ""
    # (The row is 120.15 m long: the samples at 120 m and at the end move the median by half a step.)
    assert abs(float(table["K1-k+1"]["max_dev_m"])) == pytest.approx(SLOPE * 3, abs=5e-3)
    assert float(table["K1-k-1"]["max_dev_m"]) == pytest.approx(0.0, abs=1e-3)
    assert report["guide"]["rows"] == 1 and report["offset"]["rows"] == 2
    assert report["guide"]["max_dev_m"] == pytest.approx(0.0, abs=1e-3)
    assert abs(report["offset"]["max_dev_m"]) == pytest.approx(SLOPE * 3, abs=5e-3)
    assert report["guide"]["rows_beyond_tolerance"] == 0
    assert "rows_beyond_tolerance" not in report["offset"]
    assert {(r["row_no"], r["kind"]) for r in report["rows"]} == {(1, "offset"), (2, "guide"), (3, "offset")}
    guide_at, offset_at = text.index("Guide rows"), text.index("Offset rows")
    assert guide_at < offset_at
    assert "not level by design" in text[offset_at:]
    assert "never counted as beyond the tolerance" in text[offset_at:] and "no tolerance applies" not in text
    assert "straightened on purpose" not in text and report["guide"]["straightened_on_purpose"] is False
    # The tolerance belongs to the guide rows only: no share of an offset row or of the offset group.
    assert [table[i]["within_tol_share"] for i in ("K1-k-1", "K1-k+1")] == ["", ""]
    assert float(table["K1-k0"]["within_tol_share"]) == 1.0
    assert report["offset"]["within_tol_share"] is None and report["guide"]["within_tol_share"] == 1.0
    offset_section = text[offset_at:text.index("The raw contour")]
    assert "%" not in offset_section and "100 % of the samples within" in text[guide_at:offset_at]


def test_tolerance_share_and_override(project, capsys):
    # The row climbs 2 m of ground distance over 200 m: the departure grows evenly from 0 to 0.18 m.
    folder = finished_plan(project("b"), [LineString([(0, 300), (200, 302)])], level_m=LEVEL,
                           settings={"guidelines.contour_tol_m": 0.1})
    _, _, table, report = measure(folder, capsys)
    assert report["tolerance_m"] == 0.1 and report["tolerance_source"] == "guidelines.contour_tol_m"
    assert float(table["K1-k0"]["within_tol_share"]) == pytest.approx(0.1 / 0.18, abs=0.02)
    assert report["guide"]["within_tol_share"] == pytest.approx(0.1 / 0.18, abs=0.02)
    assert report["guide"]["rows_beyond_tolerance"] == 1

    _, _, table, report = measure(folder, capsys, "--tolerance", 0.05)
    assert report["tolerance_m"] == 0.05 and report["tolerance_source"] == "--tolerance"
    assert float(table["K1-k0"]["within_tol_share"]) == pytest.approx(0.05 / 0.18, abs=0.02)

    code, _, table, report = measure(folder, capsys, "--tolerance", 0.2)
    assert code == 0
    assert float(table["K1-k0"]["within_tol_share"]) == 1.0
    assert report["guide"]["rows_beyond_tolerance"] == 0


def test_skewed_guide_is_measured_on_the_skewed_surface(project, capsys):
    # With a skew of 0.5 % and the valley on x = 0 the intended line is
    # z = level - 0.005 * x, which is y = 300 - x / 18 on this plane.
    p = project("b")
    write_valley_distance(p, lambda x, y: np.abs(x))
    rows = {"K1": [LineString([(0, 300), (180, 290)])], "K2": [line(300, 0, 180)]}
    folder = finished_plan(p, rows, level_m=LEVEL, settings={"guidelines.skew_pct": 0.5})
    code, text, table, report = measure(folder, capsys)
    assert code == 0
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(0.0, abs=1e-3)
    assert float(table["K1-k0"]["within_tol_share"]) == 1.0
    # A true contour is 0.005 * 180 m too high at its far end, where the plan has fallen.
    assert float(table["K2-k0"]["max_dev_m"]) == pytest.approx(0.9, abs=1e-3)
    assert float(table["K2-k0"]["worst_at_m"]) == pytest.approx(180.0, abs=0.01)
    assert report["skew_pct"] == 0.5 and "skew" in text

    # Without the valley distance the intended fall cannot be known: bad input.
    p.path_of.valley_distance_raster.unlink()
    assert measure_level.main([str(folder)]) == 1
    assert "valley-distance.tif" in capsys.readouterr().err


def test_straightened_guides_are_measured_and_labelled(project, capsys):
    folder = finished_plan(project("b"), [line(302)], level_m=LEVEL, settings={"bundle.straightness_m": 50.0})
    code, text, table, report = measure(folder, capsys)
    assert code == 0
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(SLOPE * 2, abs=1e-3)
    assert "straightened on purpose" in text
    assert report["guide"]["straightened_on_purpose"] is True


def test_samples_without_height_are_counted(project, capsys):
    # The grid ends at x = 240: of the 31 samples (x = 199, 201 … 259) the last 10 have no height.
    folder = finished_plan(project("b"), [line(300, 199, 259)], level_m=LEVEL)
    code, text, table, report = measure(folder, capsys)
    assert code == 0
    assert report["rows"] == [{"row_no": 1, "row": "K1-k0", "kind": "guide", "samples": 31, "missing_samples": 10}]
    assert report["guide"]["samples"] == 31 and report["guide"]["missing_samples"] == 10
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(0.0, abs=1e-3)
    assert "10 of 31 samples have no height" in text


def test_another_raster_is_measured_and_named(project, capsys):
    p = project("b")
    folder = finished_plan(p, [line(300)], level_m=LEVEL)
    write_raster(p, "data/other.tif", p.surface.z + 1.0)
    code, text, table, report = measure(folder, capsys, "--dem", folder / "data" / "other.tif", "--step", 10)
    assert code == 0
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(1.0, abs=1e-3)
    assert report["surface"].endswith("other.tif") and "other.tif" in text
    assert report["step_m"] == 10.0
    assert report["rows"][0]["samples"] == 13


def test_samples_lie_at_the_requested_chainages_and_at_the_end(project, capsys):
    # A 39 m row on its contour and a model that is 1 m higher around chainage 20 m only.
    p = project("b")
    folder = finished_plan(p, [line(300, 0, 39)], level_m=LEVEL)
    x = p.surface.grid_xy()[0] - 650000    # local coordinates: the chainage of this row
    write_raster(p, "data/bump.tif", p.surface.z + np.where(np.abs(x - 20) < 2, 1.0, 0.0))
    code, _, table, report = measure(folder, capsys, "--dem", folder / "data" / "bump.tif", "--step", 20)
    assert code == 0
    assert report["rows"][0]["samples"] == 3    # 0, 20 and the end at 39 m
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(1.0, abs=1e-3)
    assert float(table["K1-k0"]["worst_at_m"]) == pytest.approx(20.0, abs=0.01)


def test_failed_plan_is_a_draft(project, capsys):
    folder = finished_plan(project("b"), [line(300)], level_m=LEVEL, ok=False)
    # A failed plan is never the recommended one: it is named, and it needs no --draft here.
    code, text, table, report = measure(folder, capsys, "--plan", "long", name="draft-long")
    assert code == 0
    assert "DRAFT" in text and report["draft"] is True
    assert "K1-k0" in table


def test_out_folder(project, capsys, tmp_path):
    folder = finished_plan(project("b"), [line(300)], level_m=LEVEL)
    out = tmp_path / "elsewhere"
    assert measure_level.main([str(folder), "--out", str(out)]) == 0
    assert sorted(f.name for f in out.iterdir()) == ["long-level.csv", "long-level.json"]
    assert not (folder / "result" / "long-level.csv").exists()


def test_bad_input_is_code_1(project, capsys):
    p = project("b")
    # A guide row whose guideline has no level.
    folder = finished_plan(p, [line(300)], level_m=float("nan"))
    assert measure_level.main([str(folder)]) == 1
    assert "level" in capsys.readouterr().err
    assert not (folder / "result" / "long-level.csv").exists()

    folder = finished_plan(p, [line(300)], level_m=LEVEL)
    assert measure_level.main([str(folder), "--dem", "data/none.tif"]) == 1
    assert "none.tif" in capsys.readouterr().err
    assert measure_level.main([str(folder), "--tolerance", "-1"]) == 1
    assert measure_level.main([str(folder), "--step", "0"]) == 1
    assert measure_level.main([str(folder), "--plan", "nothing"]) == 1
    capsys.readouterr()
    assert not (folder / "result" / "long-level.csv").exists()


def test_graded_plan_is_measured_with_the_skew_of_its_drawing(project, capsys):
    # make_plan gives the skew of its own trial to the drawing (--skew) and records it in the plan's entry of
    # result/plan.json; config/<id>.toml keeps 0. With 0.2 % and the valley on x = 0 the intended line is
    # z = level - 0.002 * x, which is y = 300 - x / 45 on this plane.
    p = project("b")
    write_valley_distance(p, lambda x, y: np.abs(x))
    rows = {"K1": [LineString([(0, 300), (180, 296)])], "K2": [line(300, 0, 180)]}
    folder = finished_plan(p, rows, level_m=LEVEL, skew_pct=0.2)
    plan = plan_io.load(folder)
    assert common.value(plan.config, "guidelines.skew_pct") == 0 and plan.info["skew_pct"] == 0.2
    code, text, table, report = measure(folder, capsys)
    assert code == 0
    assert report["skew_pct"] == 0.2 and "skew 0.2 %" in text
    # The row that follows its planned fall is within the tolerance; only the true contour is not.
    assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(0.0, abs=1e-3)
    assert float(table["K1-k0"]["within_tol_share"]) == 1.0
    assert float(table["K2-k0"]["max_dev_m"]) == pytest.approx(0.36, abs=1e-3)
    assert report["guide"]["rows_beyond_tolerance"] == 1
    # The fall of this plan needs the valley distance too.
    p.path_of.valley_distance_raster.unlink()
    assert measure_level.main([str(folder)]) == 1
    assert "valley-distance.tif" in capsys.readouterr().err


def test_skew_reads_rasters_on_different_grids_at_the_points(project, capsys):
    p = project("b")
    write_valley_distance(p, lambda x, y: np.abs(x))
    folder = finished_plan(p, [LineString([(0, 300), (180, 290)])], level_m=LEVEL,
                           settings={"guidelines.skew_pct": 0.5})
    # The plane does not depend on x. Same shape but 20 m further east; then 100 columns fewer in the west.
    for z, east in ((p.surface.z, 20), (p.surface.z[:, 100:], 100)):
        other = common.Surface(z, p.surface.transform * Affine.translation(east / p.cell, 0), p.crs)
        other.write_grid(folder / "data" / "other.tif")
        code, _, table, report = measure(folder, capsys, "--dem", folder / "data" / "other.tif")
        assert code == 0 and report["guide"]["missing_samples"] == 0
        assert float(table["K1-k0"]["max_dev_m"]) == pytest.approx(0.0, abs=1e-3)


def test_valley_distance_without_a_value_is_code_1(project, capsys):
    p = project("b")
    write_valley_distance(p, lambda x, y: np.full_like(x, np.nan))
    folder = finished_plan(p, [line(300)], level_m=LEVEL, settings={"guidelines.skew_pct": 0.5})
    assert measure_level.main([str(folder)]) == 1
    assert "valley-distance.tif" in capsys.readouterr().err


def test_raster_of_another_projection_or_unit_is_refused(project, capsys):
    p = project("b")
    folder = finished_plan(p, [line(300)], level_m=LEVEL)
    other = folder / "data" / "other.tif"
    for crs, words in (("EPSG:32634", "EPSG:32634"), (None, "no CRS")):
        common.Surface(p.surface.z, p.surface.transform, crs).write_grid(other)
        assert measure_level.main([str(folder), "--dem", str(other)]) == 1
        error = capsys.readouterr().err
        assert error.startswith("Error: ") and words in error and "other.tif" in error
    p.surface.write_grid(other)
    with rasterio.open(other, "r+") as raster:
        raster.units = ("ft",)
    assert measure_level.main([str(folder), "--dem", str(other)]) == 1
    assert "'ft'" in capsys.readouterr().err
    # Feet declared by a vertical CRS, not by the unit of the band.
    common.Surface(p.surface.z, p.surface.transform, "EPSG:23700+6360").write_grid(other)
    assert measure_level.main([str(folder), "--dem", str(other)]) == 1
    assert "other.tif" in capsys.readouterr().err
    assert not (folder / "result" / "long-level.csv").exists()


def test_output_that_cannot_be_written_is_code_1(project, capsys):
    folder = finished_plan(project("b"), [line(300)], level_m=LEVEL)
    (folder / "taken").write_text("a file, not a folder", encoding="utf-8")
    assert measure_level.main([str(folder), "--out", str(folder / "taken")]) == 1
    assert "cannot be written" in capsys.readouterr().err


def test_report_holds_no_path_of_this_computer(project, capsys, tmp_path_factory):
    p = project("b")
    folder = finished_plan(p, [line(300)], level_m=LEVEL)
    assert measure(folder, capsys)[3]["surface"] == "raster/work-dem.tif"
    outside = tmp_path_factory.mktemp("private")
    other = outside / "other.tif"
    write_raster(p, other, p.surface.z)
    assert measure(folder, capsys, "--dem", other)[3]["surface"] == "other.tif"
    assert str(outside) not in (folder / "result" / "long-level.json").read_text(encoding="utf-8")


def test_absurd_step_and_raster_are_refused(project, capsys, monkeypatch):
    folder = finished_plan(project("b"), [line(300)], level_m=LEVEL)
    assert measure_level.main([str(folder), "--step", "1e-13"]) == 1
    assert "samples" in capsys.readouterr().err
    monkeypatch.setattr(plan_io, "MAX_CELLS", 1000)
    assert measure_level.main([str(folder)]) == 1
    assert "cells" in capsys.readouterr().err


def test_a_raster_that_describes_a_remote_one_is_not_opened(project, capsys):
    folder = finished_plan(project("b"), [line(300)], level_m=LEVEL)
    with listener() as (address, asked):
        remote_raster(folder / "raster" / "work-dem.tif", address)
        assert measure_level.main([str(folder)]) == 1
    assert "not a GeoTIFF" in capsys.readouterr().err and asked == []
