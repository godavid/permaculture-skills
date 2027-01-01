"""Coverage at the survey resolution must hold before moving a comparison grid."""
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely import GeometryCollection, LineString, box

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import compare_plans as c


def grid(tmp_path, *, missing=None, margin=6, width=8, apron=0):
    size = 2 * margin + width
    dem, edge = tmp_path / "grid.tif", tmp_path / "land.gpkg"
    heights = np.ones((size, size), dtype="float32")
    if apron:
        heights[:apron] = heights[-apron:] = -9999.
        heights[:, :apron] = heights[:, -apron:] = -9999.
    if missing:
        heights[missing] = -9999.
    with rasterio.open(dem, "w", driver="GTiff", width=size, height=size, count=1, nodata=-9999.,
                       dtype="float32", crs="EPSG:32633", transform=from_origin(0, size, 1, 1)) as dst:
        dst.write(heights, 1)
    gpd.GeoDataFrame(geometry=[box(margin, margin, size-margin, size-margin)], crs="EPSG:32633").to_file(
        edge, layer="boundary", driver="GPKG")
    return {"terrain": dict(dem=str(dem), boundary=f"{edge}|boundary", merging=4, window_m=10),
            "plans": [dict(id="untreated", subsoiling="none")], "states": {"moist": {"width_m": .4}}}


def test_keep_fitting_grid(tmp_path):
    task = grid(tmp_path)
    assert not c.fit_grid(task)
    assert "offset" not in task["terrain"]


def test_report_cell_budget_when_only_a_large_grid_has_a_complete_rim(tmp_path):
    task = grid(tmp_path, margin=1, width=250)
    task["terrain"]["merging"] = 2
    with pytest.raises(ValueError, match="60,000 cells"):
        c.fit_grid(task)
    assert "offset" not in task["terrain"]


def test_reused_output_folder_stops_before_reading_the_grid(tmp_path, capsys):
    (tmp_path / "result").mkdir()
    (tmp_path / "result/plan.json").write_text("{}", encoding="utf-8")
    assert c.main([str(tmp_path), "--soil", "loam", "--out", str(tmp_path)]) == 1
    assert "target already exists" in capsys.readouterr().err


def test_try_alignment_before_finer_cells(tmp_path):
    task = grid(tmp_path, apron=2)
    with pytest.raises(ValueError, match="drainage rim"):
        c.simulate.water_grid(task)
    assert "4 × 4" in c.fit_grid(task)
    assert task["terrain"]["offset"] == [2, 2]
    assert c.simulate.water_grid(task).cell == 4


def test_first_finer_grid_requires_complete_rim(tmp_path):
    task = grid(tmp_path, margin=3, width=9)
    with pytest.raises(ValueError, match="outside"):
        c.simulate.water_grid(task)
    assert "3 × 3" in c.fit_grid(task)
    assert c.simulate.water_grid(task).cell == 3


@pytest.mark.parametrize("missing", [(7, 7), (5, 8)])
def test_alignment_cannot_hide_a_missing_native_cell(tmp_path, missing):
    task = grid(tmp_path, missing=missing, apron=2)
    with pytest.raises(ValueError, match="drainage rim"):
        c.fit_grid(task)
    assert "offset" not in task["terrain"]


def test_a_fitting_rim_must_also_hold_the_trees_of_every_plan(tmp_path):
    task = grid(tmp_path, margin=8, width=24, missing=(14, 4))
    path = tmp_path / "rows.gpkg"
    gpd.GeoDataFrame({"id": [1]}, geometry=[LineString([(8.5, 14), (8.5, 26)])], crs="EPSG:32633").to_file(
        path, layer="rows", driver="GPKG")
    rows = dict(id="edge", subsoiling="tree_row", rows=f"{path}|rows", tree_spacing_m=4)
    task["plans"].append(rows)
    c.fit_grid(task)
    selected = c.simulate.water_grid(task)
    _, _, trees, _ = c.simulate.pattern(selected, rows, GeometryCollection(), None, .4)
    assert selected.is_inside[trees].all()


def test_no_grid_can_make_an_outside_row_valid(tmp_path):
    task = grid(tmp_path, margin=8, width=24, missing=(14, 4))
    path = tmp_path / "bad.gpkg"
    gpd.GeoDataFrame({"id": [1]}, geometry=[LineString([(7, 14), (9, 26)])], crs="EPSG:32633").to_file(
        path, layer="rows", driver="GPKG")
    task["plans"].append(dict(id="bad", subsoiling="tree_row", rows=f"{path}|rows", tree_spacing_m=4))
    with pytest.raises(ValueError, match="Line outside the boundary"):
        c.fit_grid(task)
    assert "offset" not in task["terrain"]
