"""Synthetic row gaps before and after joining stakes."""

import json
import math

import geopandas as gpd
import pytest
from shapely import LineString

import stake_clearance as m


def config(foreign=False, wedge=2):
    return dict(pattern=dict(row_spacing_m=5), metrics=dict(row_spacing_tol_m=1),
                bundle=dict(foreign_spacing_in_bundle_build=foreign, wedge_min_spacing_m=wedge))


def rows(*lines):
    n = len(lines)
    return gpd.GeoDataFrame(dict(id=list("ABC"[:n]), k=0, mode="bundle", block_id="one"),
                            geometry=list(lines), index=range(3, 3 + 2*n, 2))


def test_endpoint_of_unchanged_row_near_middle_of_one_span():
    a = LineString([(0, 0), (10, 0), (15, -5), (20, 0), (30, 0)])
    b = LineString([(15, 2), (15, 10)])
    frame = rows(a, b)
    frame["k"] = [0, 1]
    chord = LineString([(0, 0), (10, 0), (20, 0), (30, 0)])
    result = m.check(frame, m.limits(config(), frame), {"A": chord})
    assert json.loads(json.dumps(result, allow_nan=False)) == dict(rows=2, staked_rows=1, conflicts=[
        dict(a="A", b="B", limit_m=4., planned_m=pytest.approx(7/math.sqrt(2)),
             chords_m=2., a_spans=[2], b_spans=[])])


def test_both_lines_use_their_stakes_and_report_every_short_span():
    a = LineString([(0, 0), (10, -5), (20, 0), (30, -5), (40, 0)])
    b = LineString([(10, 3), (20, 8), (30, 3)])
    frame = rows(a, b).iloc[::-1]
    chords = dict(A=LineString(a.coords[::2]), B=LineString(b.coords[::2]))
    pair, = m.check(frame, m.limits(config(), frame), chords)["conflicts"]
    assert pair == dict(a="A", b="B", planned_m=pytest.approx(8/math.sqrt(1.25)),
                        limit_m=4., chords_m=3., a_spans=[1, 2], b_spans=[1])


@pytest.mark.parametrize("foreign, infill, expected", [
    (False, 0, [4., 4., 4.]), (False, 1, [4., 2., 4.]), (True, 0, [4., 2., 2.])])
def test_bundle_rules_by_position(foreign, infill, expected):
    frame = rows(*(LineString([(0, y), (10, y)]) for y in [0, 1.5, 3]))
    frame["block_id"] = ["one", "one", "two"]
    frame["infill_row"] = [infill, 0, None]
    radius, limit = m.limits(config(foreign), frame)
    assert radius == 4.
    assert [limit(0, 1), limit(0, 2), limit(1, 2)] == expected
    pairs = m.check(frame, (radius, limit), {})["conflicts"]
    assert [p["a"] + p["b"] for p in pairs] == (["AB", "BC"] if foreign or infill else ["AB", "AC", "BC"])


def test_unchanged_rows_include_ends_and_use_step_07_tolerance():
    frame = rows(*(LineString([(x, 0), (x+1, 0)]) for x in [0., 4.999998, 9.9999975]))
    pair, = m.check(frame, m.limits(config(wedge=math.nan), frame), {})["conflicts"]
    assert pair["planned_m"] == pair["chords_m"] == pytest.approx(3.999998)
    assert pair["a_spans"] == pair["b_spans"] == []


def test_non_bundle_and_missing_minimum():
    frame = rows(LineString([(0, 0), (10, 0)]))
    assert m.limits({}, frame.iloc[:0]) is None
    assert m.limits({}, frame.assign(mode="straight")) is None
    with pytest.raises(ValueError, match="wedge_min_spacing_m"):
        m.limits(config(True, math.nan), frame)
    with pytest.raises(ValueError, match="infill_row"):
        m.limits(config(), frame.assign(infill_row=.5))
    for bad in [True, "5", math.inf, 0, -1]:
        cfg = config()
        cfg["pattern"]["row_spacing_m"] = bad
        with pytest.raises(ValueError):
            m.limits(cfg, frame)


def test_reject_invalid_rows_and_stakes():
    good = LineString([(0, 0), (2, 0)])
    closed = LineString([(0, 0), (1, 1), (1, 0), (0, 0)])
    frame = rows(good, good)
    limits = m.limits(config(), frame)
    for invalid in [closed, LineString([(0, 0), (0, 0), (2, 0)]), LineString([(0, 0), (math.inf, 0)]),
                    LineString([(0, 0), (2, 2), (0, 2), (2, 0)]), LineString([(0, 0, 0), (2, 0, 1)])]:
        with pytest.raises(ValueError):
            m.check(frame, limits, {"A": invalid})
    for bad_rows, chords in [(frame.assign(id="A"), {}), (rows(closed, good), {"A": good}),
                             (frame.assign(k=1), {"A": good}), (frame, {"C": good})]:
        with pytest.raises(ValueError):
            m.check(bad_rows, limits, chords)
