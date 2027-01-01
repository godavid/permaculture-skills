"""A nearby change in fitted slope must never change which keypoint is chosen."""
import json
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd
import pytest
from shapely.geometry import LineString

import find_keypoints as kp
from conftest import (local_grid, run_it, write_decision, write_flow, write_raster,
                      write_ridge_lines, write_valley_lines, write_workable_area)
from valley_profiles import profiles


def profile(step=2.):
    s = np.arange(0., 400., step)
    # A smooth transition centred at 150 m. Drop from a 10% slope to 2%.
    z = 200. - .1 * s + .08 * 12 * np.logaddexp(0., (s - 150.) / 12)
    return dict(s=s, z=z, internal_gap=False, s_mouth=370.)


def locate(sz, usable=lambda x: True, crest=60., floor=.001):
    return kp.local_drop(sz, 164., crest, 50., .85, floor, usable)


def test_fitted_drop_near_a_gradual_break():
    sz = profile()
    before = kp.a_candidates(sz, 60., 50., .85, .001)
    assert before[0][1] == 164.
    check = locate(sz)
    assert check["s_m"] == 150. and check["window_m"] == 50.
    assert check["above_pct"] + check["below_pct"] == pytest.approx(12.)
    assert kp.a_candidates(sz, 60., 50., .85, .001) == before
    # Changing the datum and spacing must not pick a different reach.
    coarse = profile(3.)
    coarse["z"] += 532.
    assert locate(coarse)["s_m"] == 150.


def test_do_not_report_ineligible_stations():
    sz = profile()
    assert locate(sz, lambda x: x >= 156.)["s_m"] == 156.
    assert locate(sz, crest=154.)["s_m"] == 156.
    assert locate(sz, lambda x: x < 139.) is None
    assert locate(sz, floor=.09) is None
    assert locate(dict(sz, internal_gap=True)) is None
    assert locate(dict(sz, s_mouth=None)) is None
    assert locate(dict(sz, s_mouth=190.)) is None
    assert locate(dict(sz, s_mouth=200.))["s_m"] == 148.
    assert locate(profile(30.)) is None


def test_report_keeps_the_selected_candidate_and_respects_exceptions(project):
    p = project("b", cell=2.)
    x, y = local_grid(p)
    s = 480. - y
    z = 210. - .1 * s + .96 * np.logaddexp(0., (s - 150.) / 12) + .12 * abs(abs(x) - 100.)
    write_raster(p, p.path_of.work_dem, z)
    write_flow(p, np.maximum(s, 0.))
    write_valley_lines(p, [LineString([(a, 480), (a, 20)]) for a in (-100, 100)])
    write_ridge_lines(p, [])
    write_workable_area(p)
    write_decision(p, "keypoints", ["V1-A1", "V2-A1"])
    write_decision(p, "keypoint_in_excluded_area", ["V2-A1"])
    assert run_it(p, "find_keypoints", "--quiet") == 0
    first, second = json.loads((p.path_of.report_dir / "03-keypoints.json").read_text())["valleys"]
    assert "A_local_drops" not in second
    assert first["A"][0]["s_m"] == second["A"][0]["s_m"] == 164.
    assert first["A_local_drops"]["V1-A1"]["s_m"] == 150.


def test_profile_note_only_for_the_selected_point():
    points = pd.DataFrame([dict(valley_id="V", id="A&1", type_name="A", s_m=164., z_m=185.)])
    sz = profile()
    samples = pd.DataFrame(dict(valley_id="V", s_m=sz["s"], z_m=sz["z"]))
    checks = {"A&1": locate(sz), "A2": locate(sz)}
    valley = dict(valley_id="V", length_m=398., A_local_drops=checks)
    result = profiles(points, samples, 2., [valley])
    doc = ET.fromstring(result)
    assert "A&1 ·" in doc.findall("p")[-1].text and "A2" not in result
    assert "14.0 m uphill" in result and "164.0 m downhill" in result
    assert "point stays in place" in result
    assert "fitted" not in profiles(points, samples, 2.)
    assert "fitted" not in profiles(points.assign(type_name="B"), samples, 2., [valley])
    assert "fitted" not in profiles(points, samples.drop(index=50), 2., [valley])
