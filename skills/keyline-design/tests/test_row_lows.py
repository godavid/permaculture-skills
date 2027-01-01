"""Row lows on synthetic working DEMs, in projected metres."""
from affine import Affine
import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import LineString, Point

import common as k
from row_lows import row_lows


def terrain(height):
    grid = Affine(1, 0, k.LEVEL_E0 - 30.5, 0, -1, k.LEVEL_N0 + 30.5)
    dem = k.Surface(np.zeros((61, 61)), grid, k.LEVEL_CRS)
    dem.z = 100 + height(*k.local_coords(*dem.grid_xy()))
    return dem


def rows(*lines):
    return gpd.GeoDataFrame({"id": [f"R{i}" for i in range(len(lines))]},
                            geometry=[k.level_geom(line) for line in lines], crs=k.LEVEL_CRS)


def straight(start=-20, end=20):
    return LineString([(start, 0), (end, 0)])


def test_valley_rise_in_metres_and_percent_at_both_ends_of_full_window():
    dem = terrain(lambda x, y: np.where(x < 0, -.01 * x, .025 * x))
    data = rows(straight(-4.5, 4.5))
    saved = data.copy()
    before = dem.z.copy()
    lows = row_lows(data, dem, 9, 2, 1)
    assert len(lows) == 1 and lows.crs == data.crs
    low = lows.iloc[0]
    assert low.row_id == "R0" and low.geometry == k.level_geom(Point(0, 0))
    assert (low.chainage_m, low.z_m, low.left_rise_m, low.right_rise_m) == pytest.approx(
        (4.5, 100, .045, .1125))
    assert row_lows(data, dem, 9, 2, 1.01).empty
    assert data.equals(saved)
    np.testing.assert_array_equal(dem.z, before)


def test_decimal_projected_endpoints_include_exactly_one_window():
    dem = terrain(lambda x, y: .02 * np.abs(x))
    lows = row_lows(rows(straight(-6.1, 6.1)), dem, 12.2, 2, 1)
    assert len(lows) == 1 and lows.iloc[0].chainage_m == pytest.approx(6.1)


@pytest.mark.parametrize("step", [2, 3.5, 7])
def test_diagonal_low_between_grid_crossings_and_midpoints(step):
    # Between (0, 0) and (1, 1), bilinear interpolation gives .16 * (t - .1)^2
    # above 100 m. At the grid crossing (0, 0) the rise is only .0444 m.
    dem = terrain(lambda x, y: np.where((x >= 0) & (x <= 1) & (y >= 0) & (y <= 1),
                                         .16 * (x - .1) * (y - .1), .046))
    line = LineString([(-16, -16), (16, 16)])
    data = rows(line, line.reverse())
    lows = row_lows(data, dem, 30, step, .3)
    assert list(lows.row_id) == ["R0", "R1"]
    assert all(p.distance(k.level_geom(Point(.1, .1))) < 1e-6 for p in lows.geometry)
    np.testing.assert_allclose(lows[["left_rise_m", "right_rise_m"]], .046, atol=1e-9)


def test_bend_and_reverse_use_chainage_on_the_original_curve():
    dem = terrain(lambda x, y: .1 * y)
    line = LineString([(-6, 8), (0, 0), (12, 5)])
    lows = row_lows(rows(line, line.reverse()), dem, 11, 2.7, 1)
    assert list(lows.row_id) == ["R0", "R1"]
    assert lows.chainage_m.tolist() == pytest.approx([10, 13])
    assert lows.left_rise_m.tolist() == pytest.approx([.44, .55 * 5 / 13])
    assert lows.right_rise_m.tolist() == pytest.approx([.55 * 5 / 13, .44])
    assert all(p == k.level_geom(Point(0, 0)) for p in lows.geometry)


def test_flat_trough_has_one_middle_and_separate_lows_survive():
    flat = terrain(lambda x, y: .03 * np.maximum(0, abs(x) - 2))
    data = rows(straight(-17, 20))
    assert row_lows(data, flat, 12, 2.2, 1).chainage_m.tolist() == pytest.approx([17])
    two = terrain(lambda x, y: .03 * abs(abs(x) - 4))
    assert row_lows(data, two, 12, 2.2, 1).chainage_m.tolist() == pytest.approx([13, 21])


@pytest.mark.parametrize("step, minimum, end", [(2., .3, 28), (7., .3809, 28), (1.7, .3, 12)])
def test_asymmetric_flat_bottom_can_qualify_away_from_the_middle(step, minimum, end):
    dem = terrain(lambda x, y: .004 * np.maximum(-5 - x, 0) + .01 * np.maximum(x - 5, 0))
    line = straight(-28, end)
    data = rows(line, line.reverse())
    lows = row_lows(data, dem, 30, step, minimum)
    assert list(lows.row_id) == ["R0", "R1"]
    assert lows.geometry.iloc[0].distance(lows.geometry.iloc[1]) < 1e-6
    assert (lows.left_rise_m >= 15 * minimum / 100 - 1e-9).all()
    assert (lows.right_rise_m >= 15 * minimum / 100 - 1e-9).all()
    assert lows.chainage_m.iloc[0] < 28
    assert row_lows(data, dem, 30, step, .382).empty
    dem.z[:, 18] = np.nan
    assert row_lows(data, dem, 30, step, minimum).empty


def test_ripple_below_minimum_rise_marks_one_low_in_either_direction():
    dem = terrain(lambda x, y: np.where(abs(x) <= 1, .005 * (1 - abs(x)), .04 * (abs(x) - 1)))
    line = straight(-18, 20)
    lows = row_lows(rows(line, line.reverse()), dem, 12, 2.2, 1)
    assert list(lows.row_id) == ["R0", "R1"]
    assert lows.geometry.iloc[0] == lows.geometry.iloc[1]


def test_incomplete_windows_and_monotone_rows_have_same_empty_schema():
    dem = terrain(lambda x, y: .03 * abs(x))
    data = rows(straight(-5, 5), straight(-3, 20), straight(-20, 3),
                straight(0, 20), straight(-20, 0))
    valid = row_lows(rows(straight()), dem, 12, 2, 1)
    for frame in (data, data.iloc[:0]):
        empty = row_lows(frame, dem, 12, 2, 1)
        assert empty.empty and empty.crs == frame.crs
        assert empty.dtypes.equals(valid.dtypes)


@pytest.mark.parametrize("missing", [0, 3, 6])
def test_gap_at_low_between_samples_or_at_window_end_only_removes_affected_low(missing):
    dem = terrain(lambda x, y: .03 * abs(abs(x) - 10))
    dem.z[:, 30 - 10 + missing] = np.nan
    lows = row_lows(rows(straight()), dem, 12, 8, 1)
    assert lows.chainage_m.tolist() == pytest.approx([30])


@pytest.mark.parametrize("args", [(0, 1, 1), (10, np.inf, 1), (10, 1, -1), (10, 1, np.nan)])
def test_invalid_settings(args):
    with pytest.raises(ValueError, match="positive and finite"):
        row_lows(rows(straight()), terrain(lambda x, y: x), *args)


@pytest.mark.parametrize("crs", ["EPSG:4326", "EPSG:32633"])
def test_rejects_angular_or_mismatched_crs(crs):
    data = rows(straight()).set_crs(crs, allow_override=True)
    with pytest.raises(ValueError, match="CRS"):
        row_lows(data, terrain(lambda x, y: x), 10, 2, 1)
