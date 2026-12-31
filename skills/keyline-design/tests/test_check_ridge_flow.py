"""Counter-checks of the hillside and gradient measurement on known, asymmetric valleys."""
import json
import math
from types import SimpleNamespace

from affine import Affine
import numpy as np
import pytest
import shapely

import check_ridge_flow as g
import common as k


P = SimpleNamespace(dead=.02, direction=5/30, axis_line=25., p90=3., maximum=15.)


def terrain(ridge=30., saddle=False, same=False, none=False):
    # The two valleys are 100 m apart. The real watershed is 30 m from the first one,
    # so between 30 and 50 m the nearer valley is the wrong receiver.
    dem = k.Surface(np.zeros((161, 141)), Affine(1, 0, -20.5, 0, -1, 80.5), "EPSG:23700")
    x, y = dem.grid_xy()
    dem.z = (100 + np.where(x <= ridge, .05*abs(x), .05*ridge-.04*(x-ridge))
             + (.008*y*y if saddle else .20*y))
    label = (x > ridge).astype(int)
    if same:
        label[:] = 0
    valley = {"A": shapely.LineString([(0, 70), (0, -70)]), "B": shapely.LineString([(100, 70), (100, -70)])}
    ridges = {} if none else {"G": shapely.LineString([(ridge, -60), (ridge, 60)])}
    trial = g.probes(dem, dem, label, ridges, 10., .0002)
    return g.maps(dem, np.ones_like(x, dtype=bool), label, valley, trial, 10.)


def test_two_asymmetric_valleys_find_the_real_ridge_not_halfway():
    t = terrain()
    line = shapely.LineString([(36., 0.), (49., 0.)])
    m, s = g.measure_it(t, line, P)
    assert m["back_m"] == pytest.approx(13.)
    assert m["outward_m"] == 0.
    assert all(x["valley_id"] == "B" and x["side_id"].startswith("G/B/A/") for x in s)
    assert t.o.zone[t.place[g.grid(t.dem, np.array([36., 0.]))]] == "ridge_shoulder"
    assert t.o.zone[t.place[g.grid(t.dem, np.array([49., 0.]))]] == "hillside"


def test_reversed_line_gives_the_same_continuous_length():
    t = terrain()
    g0 = shapely.LineString([(0., 0.), (29., -11.6)])
    a, left_side = g.measure_it(t, g0, P)
    b, right_side = g.measure_it(t, g0.reverse(), P)
    assert a == pytest.approx(b)
    assert a["continuous_from_valley_m"] == pytest.approx(g0.length)
    assert a["valley_to_shoulder_count"] == 1
    assert all(s["outward_direction"] == 1 for s in left_side)
    assert all(s["outward_direction"] == -1 for s in right_side)


def test_short_row_end_and_too_steep_gradient():
    t = terrain()
    line = shapely.LineString([(0., 0.), (9., 9.)])
    m, _ = g.measure_it(t, line, P)
    assert line.length < 25
    assert m["short_end_count"] == 1
    assert m["short_back_m"] == pytest.approx(line.length)
    assert m["p90_above_threshold_m"] == pytest.approx(line.length)
    assert m["max_above_threshold_m"] == pytest.approx(line.length)


@pytest.mark.parametrize("y,end,local,wide", [
    (-1., 1.3, True, False),     # 4.46% over 2.693 m, level on the far side.
    (-.7, 8.5, False, True),     # Only the window reaching across is too steep, it rises.
    (-1., -5.6, True, True),     # Length flagged twice, excluded once.
    (-.7, 1.6, False, False),
])
def test_outward_bonus_checks_absolute_gradient_of_both_windows(y, end, local, wide):
    t = terrain()
    line = shapely.LineString([(28., 0.), (30.5, y), (42., end)])
    h = math.hypot(2.5, y)
    for v in (line, line.reverse()):
        m, segments = g.measure_it(t, v, P)
        left_side = [s for s in segments if s["valley_id"] == "A"]
        assert sum(s["to_m"]-s["from_m"] for s in left_side) == pytest.approx(h)
        assert all(s["status"] == "outward" for s in left_side)
        assert all(s["direction_window_above_p90"] == local and s["above_p90"] == wide for s in left_side)
        assert all(s["outward_above_p90"] == (local or wide) for s in left_side)
        exclusion = sum(s["to_m"]-s["from_m"] for s in segments if s["outward_above_p90"])
        assert m["outward_above_p90_m"] == pytest.approx(exclusion)
        assert m["outward_new_exclusion_m"] == pytest.approx(h if local and not wide else 0.)
        assert m["direction_bonus_changed_count"] == int(local and not wide)
        if not wide:
            assert m["p90_above_threshold_m"] == 0.
            assert m["outward_m"] - m["outward_above_p90_m"] == pytest.approx(0. if local else h)


@pytest.mark.parametrize("points", [
    # On the last elementary segment before the ridge only the local 5 m is steep (3.73%).
    [(23.5, 0.), (26.5, -.8), (27.5, -1.9), (30.5, -2.5), (42., -.2)],
    # Only the local 10 m window crosses the threshold (3.29% over 7.74 m).
    [(23.5, 0.), (25.5, -1.7), (30.5, -2.8), (42., -.5)],
])
def test_a_single_local_window_can_exclude(points):
    m, segments = g.measure_it(terrain(), shapely.LineString(points), P)
    end = [s for s in segments if s["valley_id"] == "A"][-1]
    assert end["status"] == "outward"
    assert end["direction_window_above_p90"] and not end["above_p90"]
    assert end["outward_above_p90"] and m["outward_new_exclusion_m"] > 0.


def test_redraw_flag_is_tied_to_the_pattern_identity():
    digest = "a"*64
    info = dict(version=2, metrics_only=False, file_sha256={"pattern.gpkg": digest})
    assert g.drawing_trial(json.dumps(info), digest) == "without_direction_weight"
    assert g.drawing_trial(json.dumps(info), "b"*64) == "unknown"
    assert g.drawing_trial(json.dumps(dict(info, metrics_only=True)), digest) == "metrics_only"
    assert g.drawing_trial(json.dumps(dict(info, direction_choice={"weight": 1.})), digest) == "verify_ranking"
    assert g.drawing_trial(json.dumps(dict(info, version=3)), digest) == "unknown"
    assert g.drawing_trial(b"{", digest) == "unknown"


def test_a_rise_hidden_in_a_window_breaks_continuity():
    t = terrain()
    # In the middle half metre the DEM rises 5 mm although both windows fall.
    line = shapely.LineString([(0., 0.), (10., -4.), (10.5, -4.1), (29., -11.6)])
    m, _ = g.measure_it(t, line, P)
    assert m["outward_m"] == pytest.approx(line.length)
    assert m["continuous_from_valley_m"] == pytest.approx(math.hypot(10., 4.))
    assert m["valley_to_shoulder_count"] == 0


def test_a_saddle_is_no_evidence_despite_two_sided_fall():
    t = terrain(saddle=True)
    i = np.argmin(abs(t.g.xy[:, 1]))
    assert t.g.rise[i] > 0.
    assert t.g.reason[i] == "saddle"
    m, _ = g.measure_it(t, shapely.LineString([(27., 0.), (29., 0.)]), P)
    assert m["uncertain_m"] == pytest.approx(2.)


@pytest.mark.parametrize("option_item", [dict(none=True), dict(same=True), dict(ridge=20.)])
def test_missing_ridge_same_receiver_and_short_perpendicular(option_item):
    t = terrain(**option_item)
    m, row_line = g.measure_it(t, shapely.LineString([(12., 1.), (18., 1.)]), P)
    assert m["uncertain_m"] == pytest.approx(6.)
    if "ridge" in option_item:
        assert row_line[0]["reason"] == "short_perpendicular"


def test_d8_first_reach_and_invalid_line():
    dem = k.Surface(np.zeros((4, 3)), Affine(1, 0, 0, 0, -1, 4), "EPSG:23700")
    flow_net = {"down": np.array([3, 4, 5, 6, 7, 8, 9, 10, 11, -1, -1, -1]),
            "levels": np.arange(12).reshape(4, 3)}
    valleys = [shapely.LineString([(x, 2.5), (x, 1.5), (x, .5)]) for x in (.5, 2.5)]
    assert np.array_equal(g.label_cells(dem, flow_net, valleys), np.tile([0, -1, 1], (4, 1)))
    with pytest.raises(ValueError, match="D8-LTD"):
        g.label_cells(dem, flow_net, [valleys[0].reverse()])


def test_zone_area_and_crs(tmp_path):
    t = terrain()
    m = g.write_area(tmp_path, t, [])
    assert sum(m.values()) == pytest.approx(t.area_val.sum())
    assert m["ridge_shoulder"] > 0 and m["near_valley"] > 0 and m["uncertain"] > 0
    all_items = []
    for title in m:
        df = k.read_gpkg(tmp_path/"zones.gpkg", title)
        assert df.crs.to_epsg() == 23700
        assert df.geometry.is_valid.all()
        assert sum(df.area_m2) == pytest.approx(m[title])
        all_items.extend(df.geometry)
    assert shapely.union_all(all_items).area == pytest.approx(sum(m.values()))
