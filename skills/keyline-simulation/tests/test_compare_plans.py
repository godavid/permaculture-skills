"""The task that compare_plans builds from a design folder, and its table."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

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


def test_sketch_is_refused(tmp_path):
    with pytest.raises(ValueError, match="sketch"):
        c.task(folder(tmp_path, sketch=True, plans=[]), "loam", 30, 60)


def test_soils_get_tighter_with_clay():
    k = [c.SOILS[s][0] for s in ("sand", "loamy-sand", "sandy-loam", "loam", "clay-loam", "clay")]
    assert k == sorted(k, reverse=True)
