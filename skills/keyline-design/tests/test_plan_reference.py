"""The automatic planner compares a second elevation grid without changing the survey."""
import json

import numpy as np
import pytest

import common as k
import make_plan as m
from prepare_terrain import compare_reference
from test_make_plan import site, terrain


def prepared(folder):
    return json.loads((folder / "report/01-prepare.json").read_text(encoding="utf-8"))


def test_reference_follows_the_plan_and_its_stake_sheets(tmp_path, capsys):
    land = terrain(tmp_path)
    dem = k.Surface.open_raster(tmp_path / "dem.tif")
    x, _ = dem.grid_xy()
    # Terrain minus reference rises eastwards by half a metre per 100 m.
    source = dem.write_grid(tmp_path / "other.tif", dem.z - 1.25 - .005 * (x - land.centroid.x))
    answers = site(tmp_path, expert={"settings": {"dem.reference_max_tilt_pct": .35}})
    out = tmp_path / "out"
    assert m.main([str(answers), "--reference", str(source), "--out", str(out), "--workers", "2"]) == 0

    base = prepared(out / "base")
    result = out / "result"
    plan = json.loads((result / "plan.json").read_text(encoding="utf-8"))
    ref = plan["terrain"]["reference"]
    assert ref == dict(base["reference"], limit_pct=.35)
    assert ref["file_path"] == "data/reference.tif"
    assert (out / ref["file_path"]).read_bytes() == source.read_bytes()
    assert np.array_equal(k.Surface.open_raster(out / "data/dem.tif").z, dem.z)
    assert ref["mean_diff_m"] == pytest.approx(1.25)
    assert ref["flat_direction_deg"] == pytest.approx(90, abs=.01)
    assert ref["flat_tilt_pct"] == pytest.approx(.5) and ref["tilt_ok"] is False

    note, = (r for r in plan["reasons"] if "Terrain minus reference" in r)
    assert "+1.2500 m" in note and "0.5000%" in note and "limit 0.35%" in note
    single = m.reference_note(dict(ref, incomplete_count=1, excluded_count=1))
    assert "1 incomplete cell and excluded 1 outlier." in single
    assert note in (out / "decisions.md").read_text(encoding="utf-8")
    warning, = (w for w in base["warning"] if "tilt measured from the reference" in w)
    assert "0.500%" in warning and "above" in warning and "owner" not in warning
    assert warning in plan["warnings"] and warning in capsys.readouterr().out
    page = (result / "map.html").read_text(encoding="utf-8")
    assert note in page and warning in page

    issued = [p for p in plan["plans"] if (result / f"{p['family']}-stakes.csv").is_file()]
    assert issued
    for p in issued:
        check = prepared(out / "plans" / p["id"])
        assert check["reference"] == base["reference"] and warning in check["warning"]


@pytest.mark.parametrize("bowl", [False, True])
def test_a_small_tilt_can_hide_curvature(tmp_path, bowl):
    land = terrain(tmp_path)
    dem = k.Surface.open_raster(tmp_path / "dem.tif")
    x, y = dem.grid_xy()
    radius2 = (x - land.centroid.x) ** 2 + (y - land.centroid.y) ** 2
    source = dem.write_grid(tmp_path / "other.tif", dem.z + 1.25 - (radius2 * .00005 if bowl else 0))
    project = m.Project(tmp_path)
    project.set("project.crs", dem.crs.to_string())
    ref = compare_reference(project.config, source, dem.z, dem.transform, dem.crs, land, np.ones_like(dem.z))
    assert ref["tilt_ok"] and ref["flat_tilt_pct"] == pytest.approx(0, abs=1e-6)
    # The innermost and outermost 10 m cell centres lie at ±5 and ±95 m on each axis.
    assert ref["trough_m"] == pytest.approx(.9 if bowl else 0, abs=1e-5)
    note = m.reference_note(dict(ref, limit_pct=k.value(project.config, "dem.reference_max_tilt_pct")))
    if bowl:
        assert "0.900 m" in note and "bowl" in note
    else:
        assert ref["mean_diff_m"] == pytest.approx(-1.25) and "-1.2500 m" in note


@pytest.mark.parametrize("error", ["local GeoTIFF", "EPSG:32632"])
def test_invalid_reference_stops_before_publishing(tmp_path, capsys, error):
    terrain(tmp_path)
    source = tmp_path / "other.tif"
    if error == "EPSG:32632":
        dem = k.Surface.open_raster(tmp_path / "dem.tif")
        k.Surface(dem.z, dem.transform, error).write_grid(source)
    out = tmp_path / "out"
    assert m.main([str(site(tmp_path)), "--out", str(out), "--reference", str(source)]) == 1
    message = capsys.readouterr().err
    assert "--reference" in message and error in message
    assert not (out / "base/report/01-prepare.json").exists()
    assert not (out / "result").exists()
