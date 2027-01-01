"""Check an optional trial that retains the issued stakes and targets short gaps alone."""
import math

import pytest
from shapely import LineString

import check_stake_spans as spans
import stake_clearance as clearance
from test_stake_clearance import config, rows


def run(a, b, lower=None):
    frame = rows(a, b)
    rules = clearance.limits(config(), frame)
    lines = {name: (g, [0., g.length]) for name, g in zip(frame.id, frame.geometry)}

    def check(trial):
        return clearance.check(frame, rules, trial)

    return spans.measure_it(lines, .1, lower, row_check=check)["trials"]


def test_add_only_on_the_side_that_needs_it():
    a = LineString([(0, 0), (12, -7), (24, 0)])
    b = LineString([(8, 2), (12, 5), (16, 2)])
    trials = run(a, b)
    pair, = trials["original"]["row_clearance"]["conflicts"]
    assert pair["a_spans"] == pair["b_spans"] == [1]
    trial = trials["row_gaps"]
    assert trial["added_chainages_m"] == {"A": [pytest.approx(math.hypot(12, 7))]}
    assert trial["row_clearance"]["conflicts"] == []
    assert trial["point_count"] == 5 < trials["kink"]["point_count"]
    assert trial["large_count"] == trial["lines"]["B"]["large_count"] == 1
    assert trial["largest_m"] == pytest.approx(3.)
    assert "row_gaps" not in run(a, b, lower=14.)


def test_no_gap_trial_if_the_drawing_already_fails_or_the_span_already_passes():
    a = LineString([(0, 0), (12, -7), (24, 0)])
    already_close = LineString([(0, 3), (24, 3)])
    clear = LineString([(0, 5), (24, 5)])
    for b in (already_close, clear):
        assert "row_gaps" not in run(a, b)


def test_avoid_putting_an_extra_stake_too_close_to_an_original_one():
    # The drawing passes by a few centimetres but cutting off the corner loses the gap.
    a = LineString([(0, 0), (.3, -.2), (6, 0)])
    b = LineString([(1.5, 3.88), (1.5, 5)])
    trials = run(a, b)
    pair, = trials["original"]["row_clearance"]["conflicts"]
    assert pair["chords_m"] < pair["limit_m"] < pair["planned_m"]
    assert "row_gaps" not in trials


def test_half_metre_after_rounding_at_large_eastings():
    # A 300 by 400 mm step can round just below 0.5 m in projected coordinates.
    a = LineString([(650000.3, 200000.5), (650000.6, 200000.1), (650004.3, 200000.5)])
    b = LineString([(650001.9, 200004.4), (650001.9, 200005.4)])
    trials = run(a, b)
    assert trials["row_gaps"]["added_chainages_m"] == {"A": [pytest.approx(.5)]}
    assert trials["row_gaps"]["row_clearance"]["conflicts"] == []
