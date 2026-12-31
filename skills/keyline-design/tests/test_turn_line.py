"""The closing edge of a headland before the millimetre rounding of the GeoPackage.

Shortened forms of a real UTM case. The raw coordinates are taken from the state before the
write_gpkg call.
"""
import pytest
from shapely import LineString, MultiPolygon, Point, Polygon, box

import common as k
import draw_bundles as bundle


@pytest.mark.parametrize("starts", [0, 1, 3, 6])
def test_utm_closing_edge(starts):
    """Different intersection points would give different small kinks after rounding."""
    # The closing edge of headland F8 before rounding. The second intersection point produces,
    # on the same edge, the millimetre vertex written in the other environment.
    a, c = (500084.2804851468, 5099991.531096407), (500097.6445771286, 5100011.466011964)
    b = (500090.96163092443, 5100001.497211619)
    assert Point(b).distance(LineString([a, c])) == pytest.approx(1.457e-7, abs=1e-9)
    raw, clean = [], []
    for middle, i in [(b, 0), ((500090.96325, 5100001.499626496), starts)]:
        points = [a, middle, c, (500100, 5100009.886), (500100, 5100000.577),
                  (500090.952, 5099987.219), (500086.847, 5099989.81)]
        p = Polygon(points[i:] + points[:i])
        raw.append(k._round_geom(p))
        [(area_val, q)] = bundle._headland_export(p)
        assert area_val == p.area
        assert len(q.exterior.coords) == len(points)
        clean.append(k._round_geom(q))
    assert not raw[0].equals(raw[1])
    assert clean[0].wkb == clean[1].wkb
    # The last segment of pass m0003, up to the new end point, clears both old headlands too.
    machine_pass = LineString([(500084.3013706404, 5099998.729321172), (500085.9578663, 5099997.6263157)])
    assert all(machine_pass.distance(g) >= 2 for g in raw + clean)


def test_holes_part_order_and_area_filter():
    assert bundle._headland_export(Polygon()) == []
    hole = [(2, 2), (3, 2), (4, 2), (4, 4), (2, 4)]
    p = Polygon(box(0, 0, 6, 6).exterior, [hole])
    q = box(10, 0, 12, 2)
    g = MultiPolygon([q, box(20, 0, 20.05, 0.05), p])
    [(a, first), (b, other)] = bundle._headland_export(g)
    assert (a, b) == (q.area, p.area)
    assert first.equals(q) and other.equals(p)
    assert len(other.interiors) == 1 and not other.covers(Point(3, 3))


def test_two_parts_cannot_touch_in_a_narrowing():
    # Dropping the indent would cut into the tip of the neighbouring triangle.
    p = Polygon([(0, 0), (4, 0), (4, 2), (2, 2 - 5e-7), (0, 2)])
    q = Polygon([(1, 3), (2, 2 - 2e-7), (3, 3)])
    assert p.disjoint(q)
    [(_, first), (_, other)] = bundle._headland_export(MultiPolygon([p, q]))
    assert first.disjoint(other)


def test_utm_f9_kink_above_tolerance_stays():
    a = (499902.71684573614, 5100039.791192345)
    b = (499909.2496337891, 5100029.72584049)
    c = (499915.70227925084, 5100019.783962391)
    assert Point(b).distance(LineString([a, c])) == pytest.approx(1.4884e-6, abs=1e-9)
    p = Polygon([a, b, c, (499909.098, 5100015.464), (499900, 5100029.206), (499900, 5100038.024)])
    [(_, q)] = bundle._headland_export(p)
    assert q.equals(p)
    assert b in q.exterior.coords
