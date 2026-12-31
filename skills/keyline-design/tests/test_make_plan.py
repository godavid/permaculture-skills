"""The one-command planner: answers, avoid layers, choices and one whole run on a synthetic valley."""
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin
import shapely

import make_plan as m
import plan_report

CRS = "EPSG:32633"
E0, N0 = 499900.0, 5099900.0


def terrain(folder, unit=None, crs=CRS):
    """A 220 m valley that falls south and flattens halfway, on 1 m cells."""
    y, x = np.mgrid[0:260, 0:260].astype(float)
    x, y = x - 30, 230 - y
    fall = np.where(y > 100, 200 + (y - 100) * 0.045, 200 - (100 - y) * 0.018)
    z = fall + 0.03 * np.abs(x - 100) + 0.00012 * (x - 100) ** 2
    with rasterio.open(folder / "dem.tif", "w", driver="GTiff", width=260, height=260, count=1, dtype="float32",
                       crs=crs, transform=from_origin(E0 - 30, N0 + 230, 1, 1), nodata=-9999) as dst:
        dst.write(z.astype("float32"), 1)
        if unit:
            dst.set_band_unit(1, unit)
    land = shapely.box(E0, N0, E0 + 200, N0 + 200)
    gpd.GeoDataFrame({"id": ["1"]}, geometry=[land], crs=CRS).to_crs(4326).to_file(folder / "land.geojson", driver="GeoJSON")
    return land


def site(folder, **more):
    data = {"name": "Test <valley>", "boundary": "land.geojson", "terrain": "dem.tif", "use": "silvopasture",
            "machine": {"width_m": 4, "turning_radius_m": 4}, "row_spacing_m": 24, "tree_spacing_m": 4, **more}
    (folder / "site.json").write_text(json.dumps(data), encoding="utf-8")
    return folder / "site.json"


@pytest.mark.parametrize("change, text", [
    ({"boundary": ""}, "boundary"), ({"use": "golf"}, "use"), ({"machine": "tractor"}, "machine"),
    ({"machine": {"turning_radius_m": 5}}, "width_m"), ({"row_spacing_m": 3}, "machine width"),
    ({"row_spacing_m": "20"}, "row_spacing_m"), ({"tree_spacing_m": True}, "tree_spacing_m"),
    ({"rows": 3}, "Unknown field")])
def test_wrong_answers_name_the_field(change, text):
    with pytest.raises(m.SiteError, match=text):
        m.answers({"boundary": "a.kml", "machine": {"width_m": 3, "turning_radius_m": 6}, **change})


def test_defaults_are_told():
    a, why = m.answers({"boundary": "a.kml"})
    assert a["use"] == "silvopasture" and a["spacing"] >= a["width"] + 0.5
    told = " ".join(why)
    for word in ("Use was not given", "Machine was not given", "Row spacing was not given", "Tree spacing was not given"):
        assert word in told
    assert m.answers({"boundary": "a.kml", "machine": "none"})[0]["width"] == m.HAND[0]


def test_avoid_needs_a_margin_for_lines(tmp_path):
    land = shapely.box(E0, N0, E0 + 200, N0 + 200)
    road = gpd.GeoDataFrame(geometry=[shapely.LineString([(E0 + 50, N0), (E0 + 50, N0 + 200)])], crs=CRS)
    road.to_file(tmp_path / "road.gpkg", driver="GPKG")
    out = tmp_path / "data"
    out.mkdir()
    with pytest.raises(m.SiteError, match="margin_m"):
        m.avoid_layers([{"name": "road", "file": "road.gpkg"}], tmp_path, out, CRS, land)
    layers, told = m.avoid_layers([{"name": "road", "file": "road.gpkg", "margin_m": 5}], tmp_path, out, CRS, land)
    path, layer = layers[0].split("|")
    area = gpd.read_file(tmp_path / path, layer=layer).geometry.iloc[0]
    assert area.area == pytest.approx(10 * 200, rel=0.05) and "5 m" in told[0]


def test_heights_in_feet_are_refused(tmp_path):
    terrain(tmp_path, unit="ft")
    with pytest.raises(m.SiteError, match="feet"):
        m.own_terrain(tmp_path / "dem.tif", m.fetch_terrain.read_boundary(tmp_path / "land.geojson"), tmp_path)


def plan(family, length, to_valley, ok=True):
    return dict(id=family, family=family, ok=ok, length_m=length, to_valley_m=to_valley)


@pytest.mark.parametrize("plans, choice", [
    ([plan("long", 1000, 0), plan("water", 1100, 0)], "long"),
    ([plan("long", 1000, 50), plan("water", 990, 0)], "water"),
    ([plan("long", 1000, 50), plan("water", 800, 0)], "long"),
    ([plan("long", 1000, 200), plan("water", 800, 0)], "water"),
    ([plan("long", 1000, 0, ok=False), plan("water", 800, 0), plan("wide", 900, 0)], "wide"),
    ([plan("long", 1000, 0, ok=False)], None)])
def test_recommendation(plans, choice):
    assert m.recommend(plans)[0] == choice


def test_whole_run(tmp_path):
    land = terrain(tmp_path)
    out = tmp_path / "out"
    code = m.main([str(site(tmp_path)), "--out", str(out), "--workers", "2"])
    assert code == 0
    s = json.loads((out / "result" / "plan.json").read_text(encoding="utf-8"))
    chosen = next(p for p in s["plans"] if p["id"] == s["recommended"])
    assert chosen["ok"] and chosen["min_radius_m"] >= 4
    # Every published row lies on the land, in both the phone file and the GIS file.
    rows = gpd.read_file(out / "result" / f"{chosen['family']}-plan.gpkg", layer="rows")
    assert len(rows) == chosen["rows"] and rows.within(land.buffer(0.01)).all()
    ns = {"k": "http://www.opengis.net/kml/2.2"}
    kml = ET.parse(out / "result" / f"{chosen['family']}-rows.kml")
    lines = [shapely.LineString([tuple(map(float, p.split(","))) for p in c.text.split()])
             for c in kml.iterfind(".//k:coordinates", ns)]
    back = gpd.GeoSeries(lines, crs=4326).to_crs(CRS)
    assert back.length.sum() == pytest.approx(chosen["length_m"], rel=0.001)
    trees = (out / "result" / f"{chosen['family']}-trees.csv").read_text(encoding="utf-8").splitlines()
    assert len(trees) - 1 == chosen["trees"]
    assert (out / "result" / f"{chosen['family']}-stakes.csv").exists()
    page = (out / "result" / "map.html").read_text(encoding="utf-8")
    assert "Test &lt;valley&gt;" in page and "<valley>" not in page
    assert not re.search(r'(?:src|href)="https?:', page)
    assert (out / "decisions.md").read_text(encoding="utf-8").count("\n- ") >= 3
    # A second run never overwrites the first.
    assert m.main([str(tmp_path / "site.json"), "--out", str(out)]) == 1


def test_scale_bar():
    assert [plan_report.nice(x) for x in (9, 23, 61, 100)] == [5, 20, 50, 100]
