"""Check gap filling on a small, even slope, without reading any project data."""
import json

import geopandas as gpd
import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, box

import fill_gaps as h
import draw_bundles as kt
import common as k
import draw_passes as m
from conftest import _base_config


@pytest.fixture
def pattern():
    cfg = _base_config()
    cfg["pattern"]["row_spacing_m"]["value"] = 20.
    cfg["equipment"]["max_width_m"]["value"] = 6.
    cfg["equipment"]["min_turning_radius_m"]["value"] = 12.
    dem = k.synthetic_surface("b", cell=2.)
    workable = k.level_geom(box(-105, 15, 105, 122))
    forbidden = k.level_geom(box(-8, 46, 8, 125))
    rows = gpd.GeoDataFrame([
        dict(id=f"s{i}", block_id="A", k=i,
             geometry=k.level_geom(LineString([(-100, y), (100, y)])))
        for i, y in enumerate([20, 40])], crs=dem.crs)
    passes = m.design_it(rows, workable, forbidden, 5., cfg, m.STEPS)
    passes.loc[0, "id"] = "h0001"
    return rows, passes, workable, forbidden, dem, cfg, 5.


def test_fill_passes_follow_the_contour_when_rows_are_straightened(pattern):
    """`bundle.straightness_m` straightens rows only: the fill passes stay the same."""
    original, _ = h.fill_gaps(*pattern)
    pattern[5]["bundle"]["straightness_m"]["value"] = 400.
    straightened, _ = h.fill_gaps(*pattern)
    assert len(original) > len(pattern[1])
    assert list(straightened.geometry.to_wkb()) == list(original.geometry.to_wkb())


def test_within_20_m_behind_the_buffer_chord_too():
    from affine import Affine
    dem = k.Surface(np.zeros((1, 2)), Affine(1, 0, -.5, 0, -1, .5), "EPSG:23700")
    x, y = 19.997*np.cos(np.pi/128), 19.997*np.sin(np.pi/128)
    g = LineString([(-x-1, -y), (-x, -y)])
    assert not g.buffer(20, quad_segs=32).covers(shapely.Point(0, 0))
    i, j, d = k.line_dist(dem, box(-.5, -.5, 1.5, .5), [g])
    assert len(i) == 2 and d[0] == pytest.approx(19.997)
    assert list(j[d > h.TARGET_M]) == [1]


def test_fill_distance_and_original_passes(pattern):
    rows, passes, workable, forbidden, dem, _, _ = pattern
    original = passes.copy()
    all_items, log = h.fill_gaps(*pattern)
    new = all_items.iloc[len(original):]
    assert passes.equals(original) and all_items.iloc[:len(original)].equals(original)
    assert all_items.id.is_unique and all_items.crs == rows.crs
    assert (new.row_a == "gap").all() and (new.row_b == "gap").all()
    assert len(new) == log["added_count"] >= 2
    assert log["added_length_m"] == pytest.approx(new.length.sum())
    assert log["skip"]["occupied"]["length_m"] > 0
    json.dumps(log, allow_nan=False)
    assert new.within(workable).all() and new.distance(workable.difference(forbidden).boundary).min() >= 3.
    assert new.distance(forbidden).min() >= 3.
    base = [*rows.geometry, *passes.geometry]
    for g in new.geometry:
        assert g.is_simple and not g.is_closed and g.length >= 40
        assert min(g.distance(v) for v in base) >= 10.
        assert all(min(k.curvature_radii(g, step)) >= 12 for step in m.STEPS)
        assert np.ptp(k.sampling_step(dem, g, 2.)["z"]) < 1e-8
        base.append(g)
    # The cells of the forbidden strip also stay in the denominator.
    starts = workable.difference(shapely.union_all(shapely.buffer(base[:-len(new)], 20.)))
    end = starts.difference(shapely.union_all(shapely.buffer(new.geometry.array, 20.)))
    assert end.area < starts.area / 2


def test_missing_terrain_and_invalid_gap(pattern):
    dem = pattern[4]
    dem.z[:] = np.nan
    outcome, log = h.fill_gaps(*pattern)
    assert outcome.equals(pattern[1]) and log["added_count"] == 0
    assert log["without_contour_m2"] > 0
    with pytest.raises(ValueError, match="gap"):
        h.fill_gaps(*pattern, gap_m=0.)


def test_empty_target_area_needs_no_new_pass(pattern):
    rows, passes, _, _, dem, cfg, pass_spacing = pattern
    workable = k.level_geom(box(-105, 15, 105, 58))
    forbidden = k.level_geom(box(-8, 62, 8, 125))
    new, log = h.fill_gaps(rows, passes, workable, forbidden, dem, cfg, pass_spacing)
    assert new.equals(passes)
    assert log["added_count"] == 0


def test_gradient_is_measured_on_the_original_surface(pattern):
    dem, cfg = pattern[4:6]
    p = kt.parameters(cfg)
    g = k.level_geom(LineString([(40, 50), (40, 110)]))
    log = {}
    assert not list(h._measure(g, dem, p, log))
    assert log["gradient"]["length_m"] == g.length
    p.flag_only = True
    assert list(h._measure(g, dem, p, {}))[0][1] == pytest.approx(9.)
    dem.z[:] = np.nan
    assert not list(h._measure(g, dem, p, log))
    assert log["incomplete_elevation_or_window"]["n_items"] == 1
