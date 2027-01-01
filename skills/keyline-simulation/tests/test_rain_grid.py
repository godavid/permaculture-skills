"""Coverage at the survey resolution must hold before moving a comparison grid."""
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
from shapely import box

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
    return {"terrain": dict(dem=str(dem), boundary=f"{edge}|boundary", merging=4, window_m=10)}


def test_keep_fitting_grid(tmp_path):
    task = grid(tmp_path)
    assert not c.fit_grid(task)
    assert "offset" not in task["terrain"]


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
