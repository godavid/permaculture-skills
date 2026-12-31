"""Millimetre rounding must not throw away a separated piece of a headland."""
import pytest
import shapely
from shapely import Polygon, box

import common as k


def two_parts():
    # 420 and 218 m², joined by a 0.4 mm wide neck, with one inner hole.
    a = Polygon(box(0, 0, 21, 20).exterior, [box(2, 2, 3, 3).exterior])
    b = box(22, -1, 32, 20.8)
    return shapely.union_all([a, b, box(20, 9.9998, 23, 10.0002)])


@pytest.mark.parametrize("east,north", [(0, 0), (650000, 251000), (500000, 5100000)])
def test_parts_share_one_id(tmp_path, east, north):
    m = tmp_path/"pattern.gpkg"
    def place(g):
        return shapely.transform(g, lambda v: v+[east, north])
    g, small = place(two_parts()), place(box(100, 10, 110, 20))
    assert g.is_valid and g.geom_type == "Polygon"
    expected = shapely.set_precision(g, .001)
    assert len(expected.geoms) == 2 and expected.area == pytest.approx(637)
    marks = []
    for geometries, ids in (([g, small], ["F1", "F2"]), ([small, g], ["F2", "F1"])):
        data_items = [{"id": i, "block_id": "B", "area_m2": p.area}
                  for i, p in zip(ids, geometries, strict=True)]
        assert k.write_gpkg(m, "headlands", data_items, geometries, 23700) == 2
        df = k.read_gpkg(m, "headlands")
        assert list(df.id) == ["F1", "F2"]
        a, b = df.geometry
        assert a.is_valid and b.is_valid and b.equals(small)
        assert a.equals(expected)
        assert not a.covers(place(shapely.Point(2.5, 2.5)))
        assert df.area_m2.iloc[0] == pytest.approx(round(g.area, 4))
        marks.append(k.file_hash(str(m)+"|headlands"))
    assert marks[0] == marks[1]


def test_collapsing_polygon_is_not_written(tmp_path):
    f = tmp_path/"pattern.gpkg"
    k.write_gpkg(f, "headlands", [{"id": "F1"}], [box(0, 0, 10, 5)], 23700)
    mark = k.file_hash(f)
    with pytest.raises(ValueError, match="millimetre"):
        k.write_gpkg(f, "headlands", [{"id": "F1"}], [box(0, 0, 10, .0001)], 23700)
    assert k.file_hash(f) == mark
