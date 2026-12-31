"""Continuous station check. The dense grid is only an independent counter-check."""
import math

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString

from check_curves import unite, segments
from common import curvature_radii


def test_point_sampled_and_continuous_faults_overlap():
    assert unite([(10., 21.), [7., 12.], (21., 22.), [25., 31.]], 30) == [[7., 22.], [25., 30.]]


def test_half_phase():
    g = LineString([(0., 0.), (51., 0.), (98.54449058752382, 11.854172884383718)])
    assert min(curvature_radii(g, 2.)) > 12
    [(a, b)] = segments(g, 12., 2.)
    assert 48. < a < 49. and 53. < b < 54.
    assert segments(g, 12., 5.) == []
    assert segments(g.reverse(), 12., 2.)[0] == pytest.approx([100-b, 100-a], abs=.001)


@pytest.mark.parametrize("radius,good", [(11.95, False), (12.05, True), (40., True)])
def test_circular_arc(radius, good):
    x = np.linspace(0, 1.9, 400)
    g = LineString(np.column_stack((radius*np.cos(x)+621000., radius*np.sin(x)+304000.)))
    for step in (2, 5, 10):
        assert bool(segments(g, 12., step)) != good


def test_single_measuring_position_and_invalid_line():
    assert segments(LineString([(0, 0), (1, 0), (1, 1)]), 12, 5) == [[0., 2.]]
    assert segments(LineString([(0, 0), (0, 0), (1, 0), (2, 0)]), 12, 5) == []
    for g in [LineString(), LineString([(0, 0), (1, 0), (0, 0)])]:
        with pytest.raises(ValueError):
            segments(g, 12, 2)


def test_marked_distance_does_not_grow_on_a_short_line():
    # The earlier sampling would have checked the 29 m pair of legs with half the length.
    g = LineString([(0., 0.), (10., 0.), (19.5, 19*math.sqrt(.75))])
    assert min(curvature_radii(g, 10.)) > 12
    assert segments(g, 12., 10.)


def test_regular_circle_at_the_limit_and_hairpin():
    g = LineString([(0., 0.), (12., 12.), (24., 0.)])
    open = []
    assert segments(g, 12., 20., uncertain=open)
    assert open
    h = LineString([(0., 0.), (20., 0.), (20., .1), (0., .1)])
    assert segments(h, 12., 2.)


def test_no_tight_station_is_lost():
    rng = np.random.default_rng(20261227)
    for _ in range(6):
        g = LineString(np.column_stack((np.arange(101), np.cumsum(rng.normal(0., .09, 101)))))
        for h in (2., 5., 10.):
            d = min(h, g.length/2)
            t = np.arange(d, g.length-d, .02)
            a, b, c = [shapely.get_coordinates(shapely.line_interpolate_point(g, t+e))
                       for e in (-d, 0., d)]
            u, v = b-a, c-b
            lhs = np.prod([np.linalg.norm(w, axis=1) for w in (u, v, u+v)], axis=0)
            error = lhs < 24*np.abs(u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0])
            for x, y in segments(g, 12., h):
                error[(t-d >= x-1e-8) & (t+d <= y+1e-8)] = False
            assert not error.any()
