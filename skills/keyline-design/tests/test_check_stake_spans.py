"""Separate checks of the issued stake places and of the straight lines drawn between them."""
import json
import math

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, box

import check_stake_spans as m
import stake_out as kit
from conftest import write_blocks, run_it, write_guidelines, write_config, write_rows, write_valley_lines


def trials(g, tolerance=.2):
    return m.measure_it({"A": (g, [0., g.length])}, tolerance)


@pytest.mark.parametrize("finish_end", [10., 12.])
def test_right_angle(finish_end):
    g = LineString([(0., 0.), (10., 0.), (10., finish_end)])
    a = trials(g)
    spacing, = a["spacings"]["A"]
    assert spacing["deviation_m"] == pytest.approx(10*finish_end/math.hypot(10, finish_end))
    assert spacing["cross_section_m"] == 10.
    for mode in ("kink", "uniform"):
        assert a["trials"][mode]["point_count"] == 3
    assert a["trials"]["kink"]["largest_m"] == 0.
    assert a["trials"]["uniform"]["large_count"] == int(finish_end != 10.)


def test_closer_to_the_segment_end():
    g = LineString([(0., 0.), (10., 0.), (10., .1), (1., .1)])
    assert trials(g)["spacings"]["A"][0]["deviation_m"] == pytest.approx(math.hypot(9, .1))


def test_equal_spacings_the_first_wins():
    t = [0., 10., 20., 30.000000000001]
    assert m.uniform(t, 1) == [0., 5., 10., 20., t[-1]]
    assert m.uniform(t, 4) == pytest.approx([0., 10./3, 20./3, 10., 15., 20., 25., 30.])


@pytest.mark.parametrize("end", [[(744000.061, 303000.05), (744023.85, 303018.423)],
                                 [(500000.089, 5500000.027), (500015.946, 5500018.144)]])
def test_issued_point_at_half_millimetre(end):
    g = LineString(end)
    t = [x for x, _ in kit.stake_places(g, 20, [], [])]
    expected = np.round(shapely.get_coordinates(shapely.line_interpolate_point(g, t)), 3)
    p, s, _, modes = m.cross_sections(g, t, .001)
    for allocation in modes.values():
        drawing, metrics = m.total_sum(g, p, s, allocation, .001)
        np.testing.assert_array_equal(shapely.get_coordinates(drawing), expected)
        assert metrics["large_count"] == 0


def test_repeated_place_on_one_or_two_lines():
    with pytest.raises(ValueError, match="same place"):
        trials(LineString([(1., 0.), (1.0004, 0.)]))
    a = LineString([(0., 0.), (1., 1.), (2., 0.)])
    b = LineString([(0., 0.), (2., 1.)])
    r = m.measure_it({"A": (a, [0., a.length]), "B": (b, [0., b.length])}, .5)
    assert r["plan_intersections"][0]["part_count"] == 2
    assert r["trials"]["original"]["relations"][0]["part_count"] == 1
    assert r["trials"]["kink"]["relations"][0]["part_count"] == 2
    assert r["trials"]["uniform"]["repeated_places"] == [[["A", 1], ["B", 1]]]


@pytest.mark.parametrize("t,error", [([0., 3., 3., 4.], 1.), ([0., 1.], 1.), ([.1, 4.], 1.),
                                    ([0., 4.], math.nan), ([0., 4.], .0001)])
def test_inconsistent_chainage_or_tolerance(t, error):
    with pytest.raises(ValueError):
        m.cross_sections(LineString([(1., 1.), (1., 5.)]), t, error)


@pytest.mark.parametrize("complete", [False, True])
def test_reading_into_new_file(project, complete):
    p = project("b", cell=10.)
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    write_guidelines(p, [LineString([(-70, 250), (0, 250), (30, 271)])])
    if complete:
        write_blocks(p, [box(-230, 10, 230, 490)], mode="straight", direction_deg=0.)
        write_rows(p, [LineString([(-200, 300), (200, 300)])], mode="straight")
    options = () if complete else ("--guidelines",)
    assert run_it(p, "stake_out", *options) == 0
    files_list = (p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.status)
    saved = [f.read_bytes() for f in files_list]
    target = p.root_dir/"trial.json"
    option_item = ("check_stake_spans", *options, "--tolerance", ".2", "--minimum-spacing", "1", "--target")
    assert run_it(p, *option_item, target) == 0
    a = json.loads(target.read_text())
    assert a["complete"] == complete
    assert len(a["spacings"]) == 1+int(complete)
    assert run_it(p, *option_item, p.path_of.stakeout_csv) == 1
    assert [f.read_bytes() for f in files_list] == saved
    with p.path_of.stakeout_csv.open("a") as f:
        f.write("KV1,1,0,0,0\n")
    faulty = target.with_name("faulty.json")
    assert run_it(p, *option_item, faulty) == 1
    assert not faulty.exists()
    p.path_of.stakeout_csv.write_bytes(saved[1])
    write_config(p, {"stakeout.stake_spacing_m": 12.})
    assert run_it(p, *option_item, faulty) == 1
    assert not faulty.exists()


@pytest.mark.parametrize("x,y", [(0, 0), (744000, 303000), (500000, 5500000)])
def test_limit_and_equal_maximum(x, y):
    g = LineString([(x, y), (x+9, y+.2), (x+18, y)])
    info = trials(g)["trials"]["kink"]
    assert info["point_count"] == 2 and info["large_count"] == 0
    g = LineString([(x, y), (x+.25, y+.5), (x+3.05, y+2.6), (x+12, y+9)])
    assert trials(g)["trials"]["kink"]["point_count"] == 3
    g = LineString([(x, y), (x+9, y+.200000004), (x+18, y)])
    assert trials(g)["trials"]["kink"]["point_count"] == 3


def test_intersections_both_ways_and_paired():
    def par(v):
        return {("A", "B"): shapely.MultiPoint([(x, 0.) for x in v])}

    a = par([0., 1., 4.])
    b = par([0., -1., 6.])
    n_items, = m.displacements(a, b, 1.)
    # The nearest place of the first two original points is the same one. There are still two pairings.
    assert n_items["pair_count"] == 2 and n_items["from_plan_m"] == n_items["from_attempt_m"] == 2.
    n_items, = m.displacements(a, a, .001)
    assert n_items["pair_count"] == 3 and n_items["from_plan_m"] == n_items["from_attempt_m"] == 0.
    n_items, = m.displacements(a, par([.1]), 1.)
    assert n_items["pair_count"] == 1 and n_items["from_plan_m"] == 3.9 and n_items["from_attempt_m"] == .1
    for first, other in ((a, {}), ({}, a)):
        n_items, = m.displacements(first, other, 1.)
        assert n_items["pair_count"] == 0 and n_items["from_plan_m"] is n_items["from_attempt_m"] is None
    n_items, = m.displacements(a, {("A", "B"): LineString([(0., 0.), (1., 0.)])}, 1.)
    assert n_items["overlap"] and n_items["pair_count"] is None


def test_first_predecessor_within_best_error_of_the_whole_spacing():
    # Up to the third point the second predecessor is better. Up to the end the first is just as good.
    edges = [[], [(0, 2.)], [(0, 1.)], [(1, .8), (2, .8)], [(3, 3.)]]
    assert m.route(edges[:-1]) == [0, 2, 3]
    assert m.route(edges) == [0, 1, 3, 4]
    edges[-1].append((0, 100.))
    assert m.route(edges) == [0, 4]
    assert m.route([[], []]) is None


def test_no_solution_in_a_short_original_spacing():
    a = LineString([(0., 0.), (3., 0.)])
    b = LineString([(0., 2.), (1., 2.), (1., 2.8), (3., 2.8)])
    r = m.measure_it({"A": (a, [0., 3.]), "B": (b, [0., 1., 1.8, b.length])}, .05, 1.)
    for mode in ("separation", "intercept"):
        assert r["trials"][mode] == {"faulty_spacings": [{"line": "B", "first": 2, "last": 3}]}
    assert r["trials"]["minimum"]["point_count"] == 6
    with pytest.raises(ValueError, match="positive"):
        m.measure_it({"A": (a, [0., a.length])}, .1, float("nan"))


def test_chord_crossing_another_line():
    g = LineString([(0., 0.), (2., 1.), (4., 0.)])
    v = LineString([(2., -1.), (2., .5)])
    r = m.measure_it({"A": (g, [0., g.length]), "B": (v, [0., v.length])}, 1.1, 1.)
    assert r["plan_intersections"] == []
    for mode in ("separation", "minimum"):
        assert r["trials"][mode]["point_count"] == 4
        assert r["trials"][mode]["relations"][0]["part_count"] == 1
    assert r["trials"]["intercept"]["point_count"] == 5
    assert r["trials"]["intercept"]["relations"] == []
    # A shared segment is not counted as a touch either.
    assert not m.as_many(g, v, [g])
    assert not m.as_many(v, g, [g])


def test_search_against_enumeration():
    from itertools import combinations
    rng = np.random.default_rng(6806)
    for _ in range(16):
        g = LineString(np.column_stack((np.arange(6), rng.integers(-12, 13, size=6)/10)))
        p, s = m.point_item(g)
        metrics = m.measure_it({"A": (g, [0., g.length])}, .7, 1.1)
        info = []
        for n_items in range(5):
            for inner in combinations(s[1:-1], n_items):
                row_line = [0., *inner, g.length]
                _, x = m.total_sum(g, p, s, row_line, .7)
                if x["large_count"] == 0:
                    info.append((n_items+2, x["largest_m"], x["shortest_m"]))
        for mode in m.SEARCH:
            items_list = [a for a in info if mode == "minimum" or a[2] >= 1.1-1e-9]
            v = metrics["trials"][mode]
            if items_list:
                best_one = min(items_list)
                assert v["point_count"] == best_one[0]
                assert v["largest_m"] == pytest.approx(best_one[1], abs=1e-9)
            else:
                assert v["faulty_spacings"] == [{"line": "A", "first": 1, "last": 2}]


def test_only_joint_remeasure_protects_the_meeting_place():
    # The chord and the original segment differ by only 10 cm, but the single intersection
    # with the nearly parallel diagonal could move by several metres.
    a = LineString([(0., 0.), (5., .1), (10., 0.)])
    b = LineString([(0., -.14), (10., .16)])
    r = m.measure_it({"A": (a, [0., a.length]), "B": (b, [0., b.length])}, .2, 1., 3.)["trials"]
    assert r["intercept"]["encounters"][0]["from_plan_m"] > 1.
    assert r["intercept"]["point_count"] == 4
    for mode in ("together", "together_dist"):
        assert r[mode]["point_count"] == 5 and r[mode]["search"]["lower_segment_count"] == 3
        assert r[mode]["encounters"][0]["pair_count"] == 1
        assert r[mode]["encounters"][0]["from_plan_m"] == 0.


@pytest.mark.parametrize("x", [0., 2., 4.])
def test_meeting_at_a_vertex_counts_once(x):
    a = LineString([(0., 0.), (4., 0.)])
    b = LineString([(x, -1.), (x, 1.)])
    measure_it = m.measure_it({"A": (a, [0., 2., 4.]), "B": (b, [0., 2.])}, .2, 1., 3.)["trials"]["together_dist"]
    assert measure_it["encounters"][0]["pair_count"] == 1
    assert measure_it["point_count"] == 5


def test_shared_place_not_issued_and_overlap_is_not_a_point():
    a = LineString([(0., 0.), (4., 0.)])
    b = LineString([(4., 0.), (4., 2.)])
    c = LineString([(2., 0.), (5., 0.)])
    measure_it = m.measure_it({"A": (a, [0., 4.]), "B": (b, [0., 2.])}, .2, 1., 3.)["trials"]
    for mode in ("together", "together_dist"):
        assert "point_count" not in measure_it[mode]
        assert measure_it[mode]["search"]["status"] == "no_candidate_found"
    with pytest.raises(ValueError, match="share a segment"):
        m.measure_it({"A": (a, [0., 4.]), "C": (c, [0., 3.])}, .2, 1., 3.)


def test_joint_search_excluded_by_distance_and_unfinished(monkeypatch):
    import check_crossings
    from types import SimpleNamespace
    a = LineString([(0., 0.), (.5, 0.), (.5, 2.)])
    v = {"A": (a, [0., a.length])}
    with pytest.raises(ValueError, match="joint search"):
        m.measure_it(v, .2, 1., np.inf)
    trial = m.measure_it(v, .2, 1., 3.)["trials"]
    assert trial["together"]["point_count"] == 3
    assert len(trial["together_dist"]["faulty_spacings"]) == 1
    monkeypatch.setattr(check_crossings, "milp", lambda *args, **kwargs: SimpleNamespace(status=1))
    trial = m.measure_it(v, .2, 1., 3.)["trials"]
    assert trial["together"]["search"]["status"] == "did_not_finish"
    assert "point_count" not in trial["together"]


def test_halving_lifts_a_storage_limit():
    g = LineString([(0., 0.), (.7, .4), (2.7, 0.)])
    t = {"A": (g, [0., g.length])}
    assert m.measure_it(t, .33, 1., 3.)["trials"]["together_dist"]["faulty_spacings"]
    for mode in ("midway", "breadth"):
        new = m.measure_it(t, .33, 1., 3., mode)["trials"]["together_dist"]
        assert new["point_count"] == 3
        assert new["shortest_m"] >= 1. and new["largest_m"] <= .33
    with pytest.raises(ValueError, match="places"):
        m.measure_it(t, .33, place="midway")


def test_halving_and_stake_spacing_on_the_chainage():
    s = np.array([0., 2., 5., 9.])
    np.testing.assert_allclose(m.place_candidates(s, 1., 6., 1., "midway"), [1., 1.5, 2., 3.5, 5., 5.5, 6.])
    np.testing.assert_allclose(m.place_candidates(s, 1., 6., 1., "breadth"),
                               [1., 1.5, 2., 2.001, 3.5, 4.999, 5., 5.5, 6.])
    np.testing.assert_allclose(m.place_candidates(s, 1., 2., 1., "breadth"), [1., 1.5, 2.])


@pytest.mark.parametrize("ex,ey", [(0., 0.), (744000., 303000.), (500000., 5500000.)])
def test_whole_millimetre_touch_or_gap(ex, ey):
    for i in range(1, 30):
        a = LineString([(ex, ey), (ex+3., (ey*1000+i*3)/1000)])
        for mark in (-1, 0, 1):
            b = LineString([(ex+1., (ey*1000+i+mark)/1000), (ex+1., ey+1.)])
            r = m.section_cuts({"A": a, "B": b})
            assert bool(r) == (mark <= 0)
            if mark == 0:
                assert tuple(r["A", "B"].coords[0]) == b.coords[0]
        # Keep an original gap that really is half a millimetre.
        b = LineString([(ex+1., (ey*1000+i+.5)/1000), (ex+1., ey+1.)])
        assert not m.section_cuts({"A": a, "B": b})
    a = LineString([(ex, ey), (ex+3., ey+.009)])
    b = LineString([(ex+1., ey+.003), (ex+1., ey+1.)])
    r = m.measure_it({"A": (a, [0., a.length]), "B": (b, [0., b.length])}, .2, .5, 2.)
    assert r["trials"]["together"]["encounters"][0]["pair_count"] == 1


@pytest.mark.parametrize("ex,ey", [(0., 0.), (744000., 303000.), (500000., 5500000.)])
def test_half_mm_between_plan_vertices_to_even(ex, ey):
    g = LineString([(ex, ey), (ex+2.001, ey+1.003), (ex+4.002, ey+2.004)])
    p, s = m.point_item(g)
    s[-1] = g.length
    _, _, xy, index = m.candidate_places(g, p, s, 0., g.length, .5, "midway")
    np.testing.assert_array_equal(xy[index], p)
    np.testing.assert_array_equal(xy[[1, 3]], [[ex+1., ey+.502], [ex+3.002, ey+1.504]])


def test_shift_and_four_corners_of_the_meeting():
    # With a ±0.1 m shift of two perpendicular axes
    # all four extreme places are 0.1·√2 m from the original.
    a = LineString([(-2., 0.), (2., 0.)])
    b = LineString([(0., -2.), (0., 2.)])
    v = {"A": (a, [0., 4.]), "B": (b, [0., 4.])}
    r = m.measure_it(v, .142, 1., 3., radius=.1)["trials"]["with_movement"]
    assert r["movement"]["pair_count"] == 1
    assert r["movement"]["with_movement_pair_upper_m"] == pytest.approx(math.sqrt(2)*.1)
    r = m.measure_it(v, .141, 1., 3., radius=.1)["trials"]["with_movement"]
    assert r["search"]["status"] == "no_candidate_found"
    assert r["search"]["no_candidate"] == [dict(first="A", second="B", first_cross_section_m=2., second_cross_section_m=2.)]
    for faulty in (0., -.1, .142, np.nan):
        with pytest.raises(ValueError):
            m.measure_it(v, .142, 1., 3., radius=faulty)


def test_ends_moving_together_and_new_intersection():
    a = LineString([(0., 0.), (2., 0.)])
    b = LineString([(0., .1), (2., .1)])
    v = {"A": (a, [0., 2.]), "B": (b, [0., 2.])}
    assert m.measure_it(v, .2, 1., 3., radius=.04)["trials"]["with_movement"]["point_count"] == 4
    assert "point_count" not in m.measure_it(v, .2, 1., 3., radius=.051)["trials"]["with_movement"]
    c = {"A": (a, [0., 2.])}
    assert "point_count" not in m.measure_it(c, .2, 1.9, 3., radius=.051)["trials"]["with_movement"]


def test_skew_intersection_and_end_point():
    a = LineString([(-100., 0.), (100., 0.)])
    b = LineString([(-100., -1.), (100., 1.)])
    c = LineString([(0., 0.), (0., 3.)])
    v = {"A": (a, [0., a.length]), "B": (b, [0., b.length])}
    # A 1 mm shift can cause an error of more than 20 cm.
    assert "point_count" not in m.measure_it(v, .2, 1., 3., radius=.001)["trials"]["with_movement"]
    r = m.measure_it(v, .201, 1., 3., radius=.001)["trials"]["with_movement"]
    assert .2 < r["movement"]["with_movement_pair_upper_m"] < .201
    v["B"] = c, [0., c.length]
    assert "point_count" not in m.measure_it(v, .2, 1., 3., radius=.0001)["trials"]["with_movement"]


def test_rebuilt_segments_measured_independently():
    a = LineString([(0., 0.), (2., 0.), (3., 1.)])
    b = LineString([(0., .1), (2., .1)])
    with pytest.raises(ArithmeticError, match="chord error"):
        m.movement_check({"A": a}, {}, .2, 1., .04, .17)
    with pytest.raises(ArithmeticError, match="too close"):
        m.movement_check({"A": a}, {}, .2, 1.4, .04, 0.)
    with pytest.raises(ArithmeticError, match="new intersection"):
        m.movement_check({"A": a, "B": b}, {}, .2, 1., .051, 0.)
