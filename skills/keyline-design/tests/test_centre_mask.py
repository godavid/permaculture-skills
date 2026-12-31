"""A physical cell centre belongs to one field only, regardless of how the grid was cut."""
from types import SimpleNamespace

from affine import Affine
import numpy as np
import pytest
from rasterio.features import rasterize
from rasterio.transform import from_origin
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box

import common as k


@pytest.mark.parametrize("x,y", [(744000, 303580), (500000, 5500024)])
def test_adjacent_cutouts(x, y):
    def cells(above, below_down, first, row_count):
        tr = from_origin(x + 1, y - first/5, .2, .2)
        f = k.Surface(np.ones((row_count, 60)), tr, None)
        i, j = np.nonzero(k.rasterize_it(box(x + 2, y - below_down, x + 12, y - above), f))
        return set(zip(i + first, j + 5))

    complete = cells(2, 12, 5, 60)
    north = cells(2, 4.5, 5, 23)
    south = cells(4.5, 12, 17, 48)
    assert not north & south and north | south == complete
    assert len(complete) == 2500 and len(north) == 600 and len(south) == 1900


def test_hole_island_and_slanted_boundary():
    f = k.Surface(np.zeros((18, 18)), from_origin(0, 18, 1, 1), None)
    i, j = np.indices(f.z.shape)
    ring_geom = Polygon(box(.5, 6.5, 11.5, 17.5).exterior, [box(2.5, 9.5, 8.5, 15.5).exterior])
    island = Polygon([(3.5, 14.5), (7.5, 14.5), (7.5, 10.5)])
    expected = ((i < 11) & (j < 11)
            & ~((i >= 2) & (i < 8) & (j >= 2) & (j < 8)))
    expected |= (i >= 3) & (j >= i) & (j < 7)
    np.testing.assert_array_equal(k.rasterize_it(MultiPolygon([ring_geom, island]), f), expected)


@pytest.mark.parametrize("g,touched,rotate", [
    (LineString([(1, 1), (5, 5)]), False, False),
    (Point(2, 3), False, False),
    (box(.9, 1.9, 3.1, 5.1), True, False),
    (box(.9, 1.9, 3.1, 5.1), False, True),
])
def test_gdal_exceptions(g, touched, rotate):
    tr = from_origin(0, 7, 1, 1)
    if rotate:
        tr = tr @ Affine.rotation(13)
    f = SimpleNamespace(transform=tr, z=np.zeros((7, 8)))
    expected = rasterize([(g, 1)], out_shape=f.z.shape, transform=tr, all_touched=touched)
    np.testing.assert_array_equal(k.rasterize_it(g, f, touched), expected.astype(bool))
