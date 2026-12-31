"""Analytic cases and counterexamples. The tolerances here are arithmetic checks."""
import math

import numpy as np
import pytest

from functools import partial
from engine import run_simulation as engine_run

# The counterexamples below also pin the diffusive time step and level halving.
run_simulation = partial(engine_run, flow="diffusive")


def basin(width_value=1, k=0., a=0., rain=((60., 10.),)):
    z = np.ones((3, width_value + 2))
    z[1, 1:-1] = 0.
    return dict(z=z, is_inside=(z == 0), cell_m=2., k_mm_h=np.full_like(z, k),
                suction_mm=np.full_like(z, a), rain=rain, after_rain_s=0.)


def balance(p, r):
    cell_area = p["cell_m"]**2
    inflow = sum(m for _, m in p["rain"]) * (p["is_inside"].sum()*cell_area + np.sum(p.get("outer_m2", 0))) / 1000
    output = r["outflow_m3"].sum()
    assert sum(r["per_block_m3"]) == pytest.approx(output, rel=1e-10, abs=1e-12)
    assert r["strip_throughflow_m3"].sum() == pytest.approx(r["strip_transfer_m3"], rel=1e-10, abs=1e-12)
    for title in ("infiltration_mm", "strip_mm", "surface_mm"):
        output += r[title].sum()*cell_area/1000
    for name, array_data in r.items():
        if isinstance(array_data, np.ndarray):
            assert np.isfinite(array_data).all() and not array_data[~p["is_inside"]].any()
            if name in ("surface_net_m3", "strip_net_m3"):
                assert abs(array_data.sum()) <= 1e-10*max(1., inflow)
            else:
                assert np.all(array_data >= 0)
    assert r["local_balance_error_m3"] < 1e-9*max(1., inflow)
    assert output == pytest.approx(inflow, rel=1e-10, abs=1e-12)
    assert r["balance_error_m3"] < 1e-9 * max(inflow, 1.)
    assert 0. <= r["limited_ratio"] <= 1.
    assert 0. <= r["limited_volume_ratio"] <= 1.
    assert 0. <= r["per_minute_peak_l_s"] <= r["peak_l_s"] + 1e-10
    assert np.all(r["net_flux_m3"] <= r["throughflow_m3"]+1e-10)


def test_existing_pond_in_weakening_rain():
    # Water still stands after the first shower. The ponding threshold jumps,
    # but in both cases the existing water infiltrates at capacity.
    p = basin(k=2., a=10., rain=[[1800., 20.], [180., 0.]])
    pause = run_simulation(**p, dt_s=1800.)
    p["rain"][-1][-1] = 0.11
    r = run_simulation(**p, dt_s=1800.)
    np.testing.assert_allclose(r["infiltration_mm"], pause["infiltration_mm"], atol=1.e-10)
    assert r["surface_mm"][1, 1] > 10
    balance(p, r)


def test_ponding_drying_reponding():
    p = basin(k=3., a=10., rain=[[600., 10.], [3600., 0.2], [7200., 1.1],
                                 [0.5, 0.01], [3600., 13.95], [1800., 8.]])
    coarse = run_simulation(**p, dt_s=7200.)
    fine = run_simulation(**p, dt_s=1.)
    np.testing.assert_allclose(coarse["infiltration_mm"], fine["infiltration_mm"],
                               rtol=1.e-10, atol=1.e-10)
    balance(p, coarse)
    balance(p, fine)


@pytest.mark.parametrize("dt", [1., 22.5, 7200.])
def test_ponding_and_infiltration(dt):
    p = basin(k=2., a=10., rain=[[7200., 60.]])
    r = run_simulation(**p, dt_s=dt)
    # 30 mm/h rain, K=2 mm/h at saturation. Until Fp/30 hours the water supply is the limit.
    fp = 2 * 10 / (30 - 2)
    f = r["infiltration_mm"][1, 1]
    assert f - fp - 10 * math.log((f+10)/(fp+10)) == pytest.approx(2*(2-fp/30), abs=2e-9)
    assert r["surface_mm"][1, 1] == pytest.approx(60-f)
    balance(p, r)


def test_no_reset_at_midnight_or_rain_pause():
    p = basin(k=1., a=5., rain=[[3600., 1.], [86400., 0.], [3600., 11.]])
    r = run_simulation(**p, dt_s=300.)
    f = r["infiltration_mm"][1, 1]
    assert f - 1 - 5*math.log((f+5)/6) == pytest.approx(1., abs=1e-10)
    balance(p, r)


def test_leftover_water_and_irregular_durations():
    p = basin(k=3., rain=[[42.5, 0.01], [0.5, 0.], [600, 20.]])
    p["after_rain_s"] = 3600
    r = run_simulation(**p, dt_s=7.)
    assert r["infiltration_mm"][1, 1] == pytest.approx(3.51)
    assert r["surface_mm"][1, 1] == pytest.approx(16.5)
    assert r["max_surface_mm"][1, 1] == pytest.approx(19.5)
    balance(p, r)


@pytest.mark.parametrize("flow,dt,step_size,watery", [
    ("diffusive", .1, 190, 9.1), ("momentum", .1, 190, 9.1),
    ("diffusive", 5., 4, 9.5), ("momentum", 5., 4, 14.),
    ("diffusive", 120., 1, 19.), ("momentum", 120., 5, 19.-4/math.sqrt(2*9.81*.0095)),
])
def test_rain_blocks_on_closed_flat(flow, dt, step_size, watery):
    # Three 4 × 4 m cells, no infiltration or outflow. For the first 19 s it rains
    # 0.5 mm/s. The whole step that reaches 5 mm already counts as water time.
    rain = [(19., 9.5), (.5, 0.), (8.25, 1.25), (63.25, 0.), (.125, .75), (7., 0.)]
    expected = [(19., 9.5, 19.), (19.5, 9.5, 19.), (27.75, 10.75, 27.75),
            (91., 10.75, 27.75), (91.125, 11.5, 91.125), (98.125, 11.5, 91.125)]
    for i, (end, mm, last_rain) in enumerate(expected, 1):
        p = basin(3, rain=rain[:i])
        p["cell_m"] = 4.
        r = engine_run(**p, dt_s=dt, flow=flow, microrelief_mm=0.)
        if i == 1:
            assert r["step_count"] == step_size
        assert r["rain_end_s"] == r["depth_peak_s"] == last_rain
        assert r["at_peak_surface_m3"] == pytest.approx(.048*mm, abs=1e-12)
        assert not any(r["per_block_m3"]) and not r["infiltration_mm"].any()
        np.testing.assert_allclose(r["surface_mm"][p["is_inside"]], mm, rtol=0., atol=1e-11)
        np.testing.assert_allclose(r["water_time_s"][p["is_inside"]], watery+end-19., rtol=0., atol=1e-10)
        balance(p, r)


def test_terrain_sill_and_outer_area():
    p = basin(rain=[[120, 10.]])
    p["z"][1, 0] = 0.020
    p["outer_m2"] = p["is_inside"] * 4.
    r = run_simulation(**p)
    assert not r["outflow_m3"].any()
    balance(p, r)
    p["rain"].append([20., 1.])
    r = run_simulation(**p)
    assert 0 < r["outflow_m3"][1, 1] <= 0.008
    assert r["surface_mm"][1, 1] >= 20.-1e-10
    balance(p, r)


def test_five_minute_window_both_ends_and_short_run():
    p = basin()
    p["z"][1, 0] = -10.
    block = [(137., 46.), (120., 15.), (160., 30.)]
    for rain in [block, block[::-1], block[:1]]:
        p["rain"] = rain
        r = run_simulation(**p, dt_s=200., microrelief_mm=0.)
        # The side outflow takes all the water of each step.
        mm = 46. if len(rain) == 1 else 46.+15.+30.*43/160
        assert r["peak_l_s"] == pytest.approx(mm*4/300)
        per_minute = 68.5 if rain == block[::-1] else mm
        assert r["per_minute_peak_l_s"] == pytest.approx(per_minute*4/300)
        balance(p, r)


def test_five_minute_flood_between_minute_boundaries():
    p = basin(rain=[[30., 0.], [300., 60.], [30., 0.]])
    p["z"][1, 0] = -10.
    r = run_simulation(**p, dt_s=300., microrelief_mm=0.)
    assert r["peak_l_s"] == pytest.approx(0.8)
    assert r["per_minute_peak_l_s"] == pytest.approx(0.72)
    balance(p, r)


def test_per_minute_peak_at_every_minute_boundary():
    # On the steep exit the outer edge takes all the water in every step. The hand
    # reference interpolates at every minute boundary, regardless of the block boundaries.
    rng = np.random.default_rng(7913)
    for _ in range(12):
        elapsed = rng.uniform(10., 750., 20)
        mm = rng.uniform(5., 25., 20)
        p = basin(rain=np.column_stack((elapsed, mm)))
        p["z"][1, 0] = -40.
        r = run_simulation(**p, dt_s=1000., microrelief_mm=0.)
        np.testing.assert_allclose(r["per_block_m3"], 4*mm/1000, rtol=1e-12)
        t, liter = np.r_[0., elapsed.cumsum()], np.r_[0., 4*mm.cumsum()]
        end = np.arange(0., t[-1]+360., 60.)
        win = np.interp(end, t, liter)-np.interp(end-300., t, liter)
        assert r["per_minute_peak_l_s"] == pytest.approx(win.max()/300, rel=1e-12)
        assert r["per_minute_peak_end_s"] % 60 == 0
        i = int(r["per_minute_peak_end_s"]/60)
        assert win[i] == pytest.approx(win.max(), rel=1e-12)
        balance(p, r)


def test_equal_peaks_report_first_full_window():
    p = basin(rain=[[60., 10.], [600., 0.], [60., 10.]])
    p["z"][1, 0] = -40.
    r = run_simulation(**p, dt_s=600., microrelief_mm=0.)
    assert r["per_minute_peak_end_s"] == r["peak_end_s"] == 300
    p["rain"] = [[60., 25.], [600., 0.], [60., 25.], [600., 0.], [60., 25.]]
    r = run_simulation(**p, dt_s=600., microrelief_mm=0.)
    assert r["per_minute_peak_end_s"] == r["peak_end_s"] == 300
    p["z"][1, 0] = 40.
    r = run_simulation(**p, dt_s=600., microrelief_mm=0.)
    assert r["per_minute_peak_end_s"] == r["peak_end_s"] == 0


def test_net_of_opposite_transfers():
    p = basin(rain=[[7.5, 15.], [10., 10.]])
    p["z"][~p["is_inside"]] = -10.
    r = run_simulation(**p, dt_s=20., microrelief_mm=0.)
    # The transfer is the same on all four edges. They point in opposite directions in pairs.
    assert r["surface_peak_l_s_m"][1, 1] == 0.
    assert r["net_flux_m3"][1, 1] == 0.
    assert r["edge_peak_l_s_m"][1, 1] == pytest.approx(1.)
    assert r["throughflow_m3"][1, 1] == pytest.approx(0.1)
    assert r["limited_ratio"] == 1.
    balance(p, r)


def test_net_flux_grid_rotated_45_degrees():
    p = basin(rain=[[1., 10.]])
    p["z"][1, 0] = -0.1
    level = run_simulation(**p)
    p["z"][1, 0] = p["z"][0, 1] = 0.01 - 0.11/math.sqrt(2)
    diagonal = run_simulation(**p)
    q = level["throughflow_m3"][1, 1]
    assert q > 0.
    assert diagonal["throughflow_m3"][1, 1] == pytest.approx(math.sqrt(2)*q)
    for r in (level, diagonal):
        assert r["net_flux_m3"][1, 1] == pytest.approx(q)
        assert r["surface_peak_l_s_m"][1, 1] == pytest.approx(q*1000/2)
        assert r["limited_volume_ratio"] == 0.
        balance(p, r)


def test_manning_free_outflow_and_partial_limiting():
    p = basin(rain=[[1., 4.]])
    p["z"][1, 0] = -0.1
    r = run_simulation(**p)
    # The water level drops 104 mm over two metres; 2 mm of the 4 mm can move.
    rate = 0.002**(2/3) * math.sqrt(0.104/2) / 0.24
    assert r["outflow_m3"][1, 1] == pytest.approx(0.002*2*rate)
    assert r["limited_ratio"] == 0.
    balance(p, r)
    p["rain"] = [[100., 20.], [0.5, 1.]]
    r = run_simulation(**p, dt_s=100., microrelief_mm=0.)
    assert r["limited_ratio"] == 0.5
    demand = sum(2*h*h**(2/3)*math.sqrt((0.1+h)/2)/0.24*t for h, t in [(0.02, 100.), (0.001, 0.5)])
    assert r["limited_volume_ratio"] == pytest.approx(1-r["outflow_m3"].sum()/demand)
    balance(p, r)


def test_nearly_level_inflow_edge_does_not_choke_exit():
    p = basin(2, rain=[[5., 10.]])
    p["z"][1, 3] = -0.1
    expected = 2*0.008 * 0.008**(2/3) * math.sqrt(0.11/2) / 0.24
    for gradient in [0., 2e-12, 1e-9, 1e-5]:
        p["z"][1, 1] = gradient
        r = run_simulation(**p, dt_s=5., microrelief_mm=2.)
        assert r["outflow_m3"][1, 2] / 5 == pytest.approx(expected, rel=1e-12)
        if gradient == 2e-12:
            assert r["throughflow_m3"][1, 1] == pytest.approx(4e-12, abs=1e-20)
            assert r["limited_ratio"] == 0.5
        balance(p, r)


@pytest.mark.parametrize("middle", [-0.001, 0.001])
def test_four_way_levelling_without_overshoot(middle):
    y, x = np.mgrid[-2:3, -2:3]
    is_inside = abs(x) + abs(y) <= 1
    z = np.where(is_inside, 0., 1.)
    z[2, 2] = middle
    p = dict(z=z, is_inside=is_inside, cell_m=2., k_mm_h=z*0, suction_mm=z*0, rain=[[1000., 10.]], after_rain_s=0.)
    r = run_simulation(**p, dt_s=1000.)
    np.testing.assert_allclose(z[is_inside]+r["surface_mm"][is_inside]/1000, 0.01+middle/5)
    balance(p, r)


def test_same_high_sill_in_four_directions():
    p = basin(rain=[[3000., 10.]])
    p["z"][~p["is_inside"]] = 0.009
    r = run_simulation(**p, dt_s=3000.)
    assert r["surface_mm"][1, 1] == pytest.approx(9.)
    assert r["outflow_m3"][1, 1] == pytest.approx(0.004)
    balance(p, r)


def test_nearly_level_strip_does_not_choke_next_section():
    p = basin(3, rain=[[5., 11.]])
    strip_zone = np.array([[6, 2., 0.], [7, 2., 0.], [8, 2., -0.1]])
    flat = run_simulation(**p, microrelief_mm=0., strips=[strip_zone])
    strip_zone[0, 2] = 2e-12
    r = run_simulation(**p, microrelief_mm=0., strips=[strip_zone])
    assert flat["strip_mm"][1, 3] > 11.
    assert r["strip_mm"][1, 3] == pytest.approx(flat["strip_mm"][1, 3], rel=1e-12)
    balance(p, r)


def test_water_time_at_threshold_and_in_recession():
    p = basin(rain=[[2., 4.], [3.23, 1.]])
    p["after_rain_s"] = 1.5
    r = run_simulation(**p, dt_s=10.)
    assert r["water_time_s"][1, 1] == pytest.approx(4.73)
    assert not r["surface_peak_l_s_m"].any()
    assert r["limited_ratio"] == 0.
    balance(p, r)


def test_strip_area_and_direct_infiltration():
    p = basin(k=1., rain=[[3600., 30.]])
    r = run_simulation(**p, strips=[[[4, 1.7, 0]]], conducts=False)
    # Conductivity is doubled on 0.68 of the 4 m². The strip holds at most 51 litres.
    assert r["infiltration_mm"][1, 1] == pytest.approx(1.17)
    assert r["strip_mm"][1, 1] == pytest.approx(12.75)
    assert r["surface_mm"][1, 1] == pytest.approx(30.-1.17-12.75)
    balance(p, r)


@pytest.mark.parametrize("boundary, mm", [(None, 2.34), (3., 2.17), (1., 1.), (0., 0.)])
def test_soil_storage_of_strip_and_grass_separate(boundary, mm):
    p = basin(k=2., rain=[[1800., 5.], [1800., 5.]])
    r = run_simulation(**p, strips=[[[4, 1.7, 0]]], max_infiltration_mm=boundary)
    # 4 mm on 17% of the cell and 2 mm on the second 83% is the potential intake in one hour.
    assert r["infiltration_mm"][1, 1] == pytest.approx(mm)
    balance(p, r)


def test_strip_roughness_and_short_section():
    p = basin(2, rain=[[0.1, 11.]])
    strip_zone = np.array([[5, 2., 0.], [6, 2., 0.001]])
    first = run_simulation(**p, microrelief_mm=0., strips=[strip_zone], strip_n=0.035)
    second = run_simulation(**p, microrelief_mm=0., strips=[strip_zone], strip_n=0.07)
    assert first["limited_ratio"] == second["limited_ratio"] == 0.
    assert first["strip_transfer_m3"] == pytest.approx(2*second["strip_transfer_m3"])
    assert first["strip_transfer_m3"] > 0
    strip_zone[0, 1] = 1e-7
    short = run_simulation(**p, microrelief_mm=0., strips=[strip_zone])
    assert short["limited_ratio"] > 0
    balance(p, short)


def test_strip_overflow_stays_in_place():
    p = basin(2, rain=[[2., 20.]])
    strip_zone = np.array([[5, 2., 0.], [6, 2., 0.10]])
    r = run_simulation(**p, microrelief_mm=0., strips=[strip_zone])
    assert r["strip_mm"][1, 1] == pytest.approx(15.)
    assert r["surface_mm"][1, 1] > 5.
    assert not r["throughflow_m3"].any()
    assert r["strip_transfer_m3"] == pytest.approx((r["surface_mm"][1, 1]-5.) * 0.004)
    balance(p, r)


def test_return_at_same_level_sums_area():
    p = basin(2, k=2., a=3., rain=[[900., 10.], [5400., 0.], [900., 12.]])
    together = run_simulation(**p, strips=[[[5, 2., 0.], [6, 2., 0.]]])
    split = run_simulation(**p, strips=[[[5, 0.3, 0.], [6, 2., 0.], [5, 1.7, 0.]]])
    for key_of in ("infiltration_mm", "strip_mm", "surface_mm", "max_surface_mm"):
        np.testing.assert_allclose(split[key_of], together[key_of], atol=1e-10)
    assert split["strip_transfer_m3"] == 0.
    balance(p, split)


def test_return_two_profiles_transfer_at_once():
    p = basin(2, rain=[[0.01, 11.]])
    strip_zone = np.array([[5, 1., 0.001], [6, 2., 0.], [5, 1., -0.001]])
    r = run_simulation(**p, microrelief_mm=0., strips=[strip_zone])
    # As much flows from the first A to B as from B to the second A.
    # With an averaged A level both transfers would vanish.
    h = 0.011/0.2 - 0.075/2
    radius = 0.4*h / (0.4+2*h)
    q = 0.4*h * radius**(2/3) * math.sqrt(0.001/1.5) / 0.035 * 0.01
    assert r["limited_ratio"] == 0.
    assert r["strip_transfer_m3"] == pytest.approx(2*q, rel=1e-10)
    np.testing.assert_allclose(r["strip_mm"][p["is_inside"]], 11.)
    assert not r["throughflow_m3"].any()
    balance(p, r)


def test_return_independent_of_section_order():
    p = basin(2, k=3., a=1., rain=[[180., 13.], [3600., 0.], [90., 21.]])
    strip_zone = np.array([[5, 0.15, 0.05], [6, 2., 0.], [5, 1.85, -0.03]])
    forward = run_simulation(**p, microrelief_mm=0., strips=[strip_zone])
    backward = run_simulation(**p, microrelief_mm=0., strips=[strip_zone[::-1]])
    assert forward["strip_transfer_m3"] > 0.
    for key_of in forward:
        if forward[key_of] is None:
            assert backward[key_of] is None
        else:
            np.testing.assert_allclose(forward[key_of], backward[key_of], rtol=1e-10, atol=1e-10)
    balance(p, forward)
    balance(p, backward)


def test_real_loop_forbidden_even_between_neighbors():
    z = np.zeros((4, 4))
    is_inside = np.zeros_like(z, bool)
    is_inside[1:3, 1:3] = True
    with pytest.raises(ValueError):
        run_simulation(z, is_inside, 2., z, z, [[1., 1.]], strips=[[[i, 1., 0.] for i in (5, 6, 10, 5)]])


def test_fall_along_line_break_and_direction():
    p = basin(3, rain=[[1, 11.]])
    p["z"][1, 1:-1] = [0.05, 0., -0.05]
    level = np.array([[6, 2., 0.], [7, 2., 0.], [8, 2., 0.]])
    slope = level.copy()
    slope[:, 2] = [-0.04, 0.02, 0.02]  # The actual fall is opposite to the slope of the grid.
    for strips, conducts in [([level], True), ([slope], False), ([slope[:1], slope[1:]], True)]:
        r = run_simulation(**p, microrelief_mm=0., strips=strips, conducts=conducts)
        assert not r["throughflow_m3"].any() and not r["max_surface_mm"].any()
        assert r["strip_transfer_m3"] == 0
        balance(p, r)
    for direction in [slope, slope[::-1]]:
        r = run_simulation(**p, microrelief_mm=0., strips=[direction])
        assert r["strip_mm"][1, 1] > 11 > r["strip_mm"][1, 2] >= 7.5
        assert r["strip_mm"][1, 3] == pytest.approx(11.)
        assert r["strip_transfer_m3"] > 0
        assert r["strip_peak_l_s"].max() == pytest.approx(r["strip_transfer_m3"]*1000)
        assert not r["throughflow_m3"].any() and not r["surface_peak_l_s_m"].any()
        assert not r["water_time_s"].any()
        balance(p, r)


def test_strip_time_step_halving():
    # In the first step the strip receives the surplus of the grass only after infiltration.
    p = basin(k=1., rain=[[3600., 1.2]])
    for dt in (3600., 1800., 60., 5., 2.5):
        r = run_simulation(**p, dt_s=dt, microrelief_mm=0., strips=[[[4, 2., 0.]]])
        assert r["infiltration_mm"][1, 1] == pytest.approx(1.2-.16*dt/3600)
        assert r["strip_mm"][1, 1] == pytest.approx(.16*dt/3600)
        balance(p, r)


def test_unchanged_control_and_protected_input():
    p = basin(3, k=2., a=1., rain=[[110, 14.], [80, 0.]])
    p["z"][1, :] = np.arange(5)*0.08
    for a in p.values():
        if isinstance(a, np.ndarray):
            a.setflags(write=False)
    base = run_simulation(**p)
    zero = run_simulation(**p, strips=[[[6, 2., 1.], [7, 2., 0.]]], cross_section_m2=0., multiplier=1.)
    for k in base:
        np.testing.assert_equal(base[k], zero[k])
    balance(p, base)


def test_plane_slope_grid_and_time_step():
    def outlet(cell, dt, deg):
        m = int(20/cell)
        y, x = np.mgrid[-m-1:m+2, -m-1:m+2]
        angle = math.radians(deg)
        z = -cell*0.05*(np.cos(angle)*x+np.sin(angle)*y)
        p = dict(z=z, is_inside=x*x+y*y <= m*m, cell_m=cell, k_mm_h=z*0, suction_mm=z*0,
                 rain=[[600., 20.]], after_rain_s=0.)
        r = run_simulation(**p, dt_s=dt)
        balance(p, r)
        return r["outflow_m3"].sum() / (0.020*cell**2*p["is_inside"].sum())

    base = outlet(2., 5., 0.)
    halved = outlet(2., 2.5, 0.)
    dense = outlet(1., 2.5, 0.)
    rotated = outlet(2., 5., 45.)
    assert 0 < base < 1
    assert abs(base - halved) < 0.01
    assert abs(halved - dense) < 0.05
    assert abs(base - rotated) < 0.05


@pytest.mark.parametrize("error", [
    {"dt_s": 0}, {"after_rain_s": -1}, {"width_m": 0}, {"manning": np.inf}, {"conducts": "yes"},
    {"strip_n": 0.}, {"strip_n": np.nan}, {"max_infiltration_mm": -1}, {"max_infiltration_mm": np.inf},
    {"multiplier": -1}, {"rain": []}, {"rain": [[1., np.nan]]}, {"rain": [[0., 1.]]},
    {"is_inside": np.ones((3, 5), bool)}, {"is_inside": np.ones((3, 5))}, {"k_mm_h": np.ones((3, 4))},
    {"outer_m2": np.ones((3, 5))}, {"z": np.full((3, 5), np.nan)},
    {"strips": [[[6, 2, 1], [6, 2, 1]]]}, {"strips": [[[6, 2, 1]], [[6, 2, 1]]]},
    {"strips": [[[6, 5.01, 1], [7, 1, 1], [6, 5, 1]]]},
    {"strips": [[[i, 1, 1] for i in (6, 7, 6, 7)]]},
    {"strips": [[[i, 1, 1] for i in (7, 6, 7, 8, 7)]]},
    {"strips": [[[6, 2, 1], [8, 2, 1]]]}, {"strips": [[[6.2, 2, 1]]]},
    {"strips": [[[6, 0, 1]]]}, {"strips": [[[6, 11, 1]]]}, {"strips": [[[5, 1, 1]]]},
])
def test_bad_input(error):
    with pytest.raises(ValueError):
        run_simulation(**(basin(3) | error))


def test_time_step_overlapping_adjacent_minutes():
    # 130 seconds with two separate rains in a row. The step is 40 s in the first
    # block and 25 s in the second. The 40-80 s step crosses a minute boundary.
    r = run_simulation(**basin(rain=((80., 1.), (50., 1.))), dt_s=40.)
    assert r["dt_per_minute_s"] == pytest.approx([40., 30., 25.])
    assert r["dt_time_mean_s"] == pytest.approx((60*40 + 60*30 + 10*25)/130)
    # There is no water in the first minute; later a step spans several minute boundaries.
    q = run_simulation(**basin(rain=((60., 0.), (130., 1.))), dt_s=140.)
    assert q["dt_per_minute_s"] == pytest.approx([0., 130., 130., 130.])


def test_momentum_per_minute_halving():
    p = basin(rain=((83., .01), (125., .01)))
    old = engine_run(**p, dt_s=1.)
    added = engine_run(**p, dt_s=.5)
    assert old["dt_per_minute_s"] == pytest.approx([1.]*4)
    assert added["dt_per_minute_s"] == pytest.approx([.5]*4)
    assert old["infiltration_mm"] == pytest.approx(added["infiltration_mm"])


def test_uniform_block_halving():
    # A shorter upper limit does not halve the actual step here.
    p = basin(rain=((50., 1.),))
    dt = [run_simulation(**p, dt_s=x)["dt_per_minute_s"][0] for x in (40., 20., 12.5)]
    assert dt == pytest.approx([25., 50/3, 12.5])
    assert dt[1] > dt[0]/2 and dt[2] <= dt[0]/2
