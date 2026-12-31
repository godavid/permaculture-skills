"""Targeted check of the transfer along a strip, through the public engine interface only."""
import numpy as np
import pytest

from engine import run_simulation


def row_line(profile_row, mm, dt=5., n=.12, source=0.):
    """One step, closed rim. The surface cells are at the same level."""
    piece = max(i for i, _, _ in profile_row) + 1
    is_inside = np.zeros((3, piece+2), bool)
    is_inside[1, 1:-1] = True
    z = np.where(is_inside, 0., 10.)
    # Only the transfer along the strip is checked. The level difference between the
    # surface and the rim gives full supply in the first five seconds.
    s = [[piece+3+i, length, level-.1] for i, length, level in profile_row]
    outer = z*0
    outer[1, 1] = source
    r = run_simulation(z, is_inside, 2., z*0, z*0, [[dt, mm]], strips=[s],
                 after_rain_s=0., dt_s=dt, microrelief_mm=0., flow="momentum",
                 width_m=.4, cross_section_m2=.01, strip_n=n, side_m_s=1., outer_m2=outer)
    assert r["balance_error_m3"] < 1e-12
    assert r["strip_transfer_m3"] == pytest.approx(r["strip_throughflow_m3"].sum(), abs=1e-12)
    assert np.all(r["strip_mm"] >= 0.)
    assert np.all(r["surface_mm"] >= 0.)
    assert r["strip_mm"].sum()+r["surface_mm"].sum() == pytest.approx(mm*(piece+source/4), abs=1e-11)
    return r


def test_two_sections_independent_solution():
    # Water starts from 19 mm on each of the two 1 m strip sections.
    # The only unknown is the volume that flows across; bisection finds it.
    r = row_line([(0, 1., .01), (1, 1., 0.)], 1.9)
    left_side, right_side = 0., .4*.005
    for _ in range(60):
        q = (left_side+right_side)/2
        head_depth = .019 - q/.4 - .0125
        dh = .01 - 2*q/.4
        radius = .4*head_depth/(.4+2*head_depth)
        quantity = 5.*.4*head_depth*radius**(2/3)*dh/(dh**2+1e-10)**.25/.12
        if quantity < q:
            right_side = q
        else:
            left_side = q
    assert r["strip_transfer_m3"] == pytest.approx(q, abs=1e-11)
    assert r["strip_peak_l_s"][1, 1] == pytest.approx(1000*q/5)
    assert r["strip_mm"][1, 1] == pytest.approx(1.9-1000*q/4)
    assert r["strip_mm"][1, 2] == pytest.approx(1.9+1000*q/4)


def test_lower_half_and_receiver_sill():
    # The transfer is blocked by the lower half of the sender in one case and by the
    # higher sill of the receiver in the other, despite a positive water surface drop.
    assert row_line([(0, 1., .03), (1, 1., 0.)], 1.2)["strip_transfer_m3"] == 0.
    assert row_line([(0, .8, 0.), (1, 2., .009)], 1.52)["strip_transfer_m3"] == 0.
    assert row_line([(0, .8, 0.), (1, 2., .005)], 1.52)["strip_transfer_m3"] > 0.


def test_symmetric_inflow_from_both_sides():
    r = row_line([(0, 1., .01), (1, 1., 0.), (2, 1., .01)], 1.5)
    assert r["strip_mm"][1, 1] == pytest.approx(r["strip_mm"][1, 3], abs=1e-12)
    assert r["strip_mm"][1, 2] > 1.5 > r["strip_mm"][1, 1] >= 1.25
    assert r["strip_throughflow_m3"][1, 1] == pytest.approx(r["strip_transfer_m3"]/2, abs=1e-12)


@pytest.mark.parametrize("profile_row,mm,source", [
    ([(0, .8, .01), (1, 2., 0.), (0, 1.2, -.01)], 3.8, 0.),
    ([(0, 1.7, .03), (1, .0003, .02), (2, .021, 0.), (3, .7, -.01)], 3.9, 12.),
])
def test_strip_sections_walking_direction(profile_row, mm, source):
    forward, backward = row_line(profile_row, mm, source=source), row_line(profile_row[::-1], mm, source=source)
    assert forward["strip_throughflow_m3"][1, 1] > 0.
    assert forward["strip_throughflow_m3"][1, 2] > 0.
    for key_of in ("strip_mm", "surface_mm", "strip_throughflow_m3", "strip_peak_l_s"):
        np.testing.assert_allclose(forward[key_of], backward[key_of], atol=1e-11, rtol=1e-10)


def test_dry_gap_between_two_sides():
    # Each of the two 2 m receivers can take all the mobile storage of its own side
    # into its lower half. No water crosses the shared edge.
    profile_row = [(0, 1., .01), (1, 2., 0.), (2, 2., -.05), (3, 1., -.02)]
    r = row_line(profile_row, 1.3)
    left_side = row_line(profile_row[:2], 1.3)
    right_side = row_line([(i-2, h, z) for i, h, z in profile_row[2:]], 1.3)
    for key_of in ("strip_mm", "strip_throughflow_m3", "strip_peak_l_s"):
        a = np.r_[left_side[key_of][1, 1:-1], right_side[key_of][1, 1:-1]]
        np.testing.assert_allclose(r[key_of][1, 1:-1], a, atol=1e-12, rtol=1e-12)


@pytest.mark.parametrize("level,source", [(0., 6.), (-.03, 15.)])
def test_short_piece_time_step_halving(level, source):
    # A sloping strip 2 m long in total, with outside water entering the first cell.
    # Between two pieces of nearly one metre lies a piece only 3 mm long.
    z = np.full((5, 5), 10.)
    idx = [6, 7, 12]
    z.flat[idx] = 0.
    outer = np.zeros_like(z)
    outer.flat[idx[0]] = source
    all_items = []
    for dt in (5., 2.5, 1.25, .05):
        s = list(zip(idx, (.9985, .003, .9985), (.02+level, .01+level, level)))
        r = run_simulation(z, z == 0., 2., z*0, z*0, [[300., 3.]], after_rain_s=120.,
                     microrelief_mm=2., dt_s=dt, flow="momentum", strips=[s],
                     cross_section_m2=.01, strip_n=.12, outer_m2=outer)
        assert r["balance_error_m3"] < 1e-12
        if level == 0.:
            # The run-on water does not reach the higher rim. In the last cell too
            # the water stays in the lower half of the strip.
            assert 0. < r["strip_mm"].flat[idx[-1]] < 2.49625/2
            assert r["strip_transfer_m3"] == 0.
        else:
            assert r["strip_mm"].flat[idx[-1]] == pytest.approx(2.49625)
        all_items.append(r["strip_transfer_m3"])
    if level == 0.:
        return
    assert all_items[-1] > .03
    assert max(all_items)-min(all_items) < .02*all_items[-1]


@pytest.mark.parametrize("length", [.0001, .01, 1.7])
@pytest.mark.parametrize("rim", [-.15, -.003, 0., .001, .006, .01])
def test_single_closed_section_lateral_solution(length, rim):
    z = np.full((3, 3), 10.)
    z[1, 1] = 0.
    side, dt, y = .014, 2., .006
    r = run_simulation(z, z == 0., 2., z*0, z*0, [[dt, 8.]], strips=[[(4, length, rim)]],
                 after_rain_s=0., dt_s=dt, microrelief_mm=2., side_m_s=side, cross_section_m2=.01)
    assert r["step_count"] == 1
    beta = 2*side*length*dt/4
    expected = min(length*.01/4, y, beta/(1+beta)*max(0., y-rim))
    assert r["strip_mm"][1, 1] == pytest.approx(expected*1000, abs=1e-12)
    assert r["surface_mm"][1, 1] == pytest.approx(8.-expected*1000, abs=1e-12)
    assert r["strip_entry_m3"] == pytest.approx(expected*4, abs=1e-14)


@pytest.mark.parametrize("rise", [.001, .005, .010])
def test_no_circulation_at_equilibrium(rise):
    z = np.full((3, 4), .1)
    z[1, 1:3] = 0.
    strip_zone = [(5, 1.25**.5, rise), (6, 1.25**.5, -rise)]
    value = []
    for path_of in (3600., 7200.):
        r = run_simulation(z, z == 0., 2., z*0, z*0, [[900., 20.]], strips=[strip_zone],
                     after_rain_s=path_of, dt_s=5., microrelief_mm=2., cross_section_m2=.01, strip_n=.12)
        assert r["balance_error_m3"] < 1e-12
        value.append([r[k] for k in ("strip_entry_m3", "strip_exit_m3", "strip_transfer_m3")])
        assert np.ptp(r["surface_mm"][z == 0.]) < 1e-6
    np.testing.assert_allclose(value[0], value[1], atol=1e-8, rtol=0.)
