"""Length of checked rows across a wind direction, independent of drawing order."""
import math

import geopandas as gpd
import pytest
from shapely.geometry import LineString, MultiLineString

import make_plan as m
from plan_report import across_wind


def mapped(*lines):
    return gpd.GeoDataFrame(geometry=list(lines), crs="EPSG:3857")


@pytest.mark.parametrize("value", [True, -1, 360.1, math.nan, math.inf, "NW", [90], {}])
def test_direction_is_a_number_within_one_turn(value):
    with pytest.raises(m.SiteError, match="wind_from"):
        m.answers(dict(boundary="field.kml", wind_from=value))


def test_direction_is_optional_and_north_can_be_zero():
    assert m.answers(dict(boundary="field.kml"))[0]["wind_from"] is None
    for value in (0, 12.5, 360):
        assert m.answers(dict(boundary="field.kml", wind_from=value))[0]["wind_from"] == value


@pytest.mark.parametrize("wind, expected", [(0, 1), (360, 1), (180, 1), (30, 1), (330, 1), (30.01, 0), (90, 0)])
def test_true_east_at_the_equator_includes_both_edges_of_the_sector(wind, expected):
    east = LineString([(0, 0), (200, 0)])
    assert across_wind(mapped(east), wind) == expected
    assert across_wind(mapped(east.reverse()), wind) == expected


def test_weight_by_segment_length_and_never_join_separate_rows():
    bend = LineString([(0, 0), (1, 0), (1, 0), (20, 0), (20, 60)])
    north = LineString([(1000, 0), (1000, 20)])
    for rows in [mapped(bend, north), mapped(north.reverse(), bend.reverse()), mapped(MultiLineString([bend, north]))]:
        assert across_wind(rows, 0) == pytest.approx(0.2)
        assert across_wind(rows, 90) == pytest.approx(0.8)
    assert across_wind(mapped(), 0) is None


def test_roundoff_at_a_clipped_vertex_does_not_hide_other_segments():
    x = 500_000.
    fragment = LineString([(x, 0), (math.nextafter(x, math.inf), 0)])
    east = LineString([(x, 0), (x + 100, 0)])
    assert across_wind(mapped(fragment, east), 0) == 1
    assert across_wind(mapped(fragment), 0) is None


def test_grid_north_need_not_be_true_north():
    meridian = LineString([(45, 79.99), (45, 80)])
    polar = gpd.GeoDataFrame(geometry=[meridian], crs=4326).to_crs(3413)
    x0, x1 = polar.geometry[0].bounds[::2]
    assert x1 - x0 > 1000  # Nearly east-west on this grid.
    assert across_wind(polar, 0) == 0
    assert across_wind(polar, 90) == 1
