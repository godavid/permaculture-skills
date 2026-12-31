"""Terrain reading (steps 01, 02, 03) on a noisy surface, each step on the real output of the last.

The noise estimate of a real drone DTM (measured in step 01 as the standard deviation of
unsmoothed minus smoothed working DEM) is 3.4 cm. The test adds deterministic noise to surface
`a` on a 0.5 m grid: the sum of six sines with incommensurable wavelengths and directions (no
random numbers), for which step 01 measures 3–4 cm the same way. The chain starts with step 01
(the working DEM is 1 m, averaged and smoothed), step 02 runs with the 3000 m² threshold, step
03 on the layers of step 02. Every result is compared with the noise-free run of the same chain.
"""
import json

import numpy as np
import pytest
import shapely
from scipy.optimize import brentq

import common as k
from conftest import run_it

# (wavelength m, direction deg, amplitude m, phase rad)
NOISE = ((1.7, 17.0, 0.030, 0.0), (2.9, 71.0, 0.030, 0.7), (4.3, 113.0, 0.030, 1.4),
       (6.1, 151.0, 0.0225, 2.1), (9.7, 37.0, 0.0225, 2.8), (13.1, 97.0, 0.0225, 3.5))
DECISIONS = {"dem_accepted": True, "valley_threshold_m2": 3000.0}
NOISE_STD_M = 0.035   # noise estimate of a real DTM (3.4 cm), rounded


def noise(x, y):
    z = np.zeros_like(x)
    for L, deg, a, phase in NOISE:
        t = np.radians(deg)
        z += a * np.sin(2 * np.pi * (x * np.cos(t) + y * np.sin(t)) / L + phase)
    return z


def chain(project, d0, with_noise):
    """Steps 01, 02, 03 from the 0.5 m source DEM. Output: the project."""
    p = project("a", cell=0.5, d0=d0, decisions=DECISIONS)
    f = p.surface
    if with_noise:
        x, y = k.local_coords(*f.grid_xy())
        k.Surface(f.z + noise(x, y), f.transform, f.crs).write_grid("data/dem.tif")
    assert run_it(p, "prepare_terrain") == 0
    assert run_it(p, "analyse_landform") == 0
    assert run_it(p, "find_keypoints") == 3
    return p


def _result(p):
    j1 = json.loads((p.path_of.report_dir / "01-prepare.json").read_text(encoding="utf-8"))
    j2 = json.loads((p.path_of.report_dir / "02-landform.json").read_text(encoding="utf-8"))
    v = k.read_gpkg(p.path_of.landform, "valley_lines")
    kp = k.read_gpkg(p.path_of.keypoint, "keypoint_candidates")
    mark = {}
    for r in kp.itertuples():
        x, y = k.local_coords(r.geometry.x, r.geometry.y)
        mark[r.id] = {"x": x, "y": y, "z_m": r.z_m, "type_name": r.type_name, "valley_id": r.valley_id}
    return {"noise_m": j1["noise_std_m"], "valleys": v, "candidates": mark,
            "omitted": j2["valleys"]["omitted_side_branch_count"]}


def _main_valley(v):
    """The valley line with the largest catchment that runs on the valley axis (|x| ≤ 5 m)."""
    axis_line = [r for r in v.itertuples()
               if np.median(np.abs(shapely.get_coordinates(k.local_geom(r.geometry))[:, 0])) <= 5]
    return max(axis_line, key=lambda r: r.catchment_m2)


def floor_half_width(d0, y, dz=2 * NOISE_STD_M):
    """Half width of the valley floor at y: the |x| where the surface is `dz` higher than on the
    axis (from the formula). Inside it the floor is no flatter than the noise, so noise can put
    the valley line anywhere there."""
    z0 = k.synthetic_z("a", 0.0, y, d0=d0)
    return brentq(lambda x: k.synthetic_z("a", x, y, d0=d0) - z0 - dz, 0.0, 120.0)


@pytest.mark.parametrize("d0", [10.0, 4.0])
def test_noisy_chain(project, d0):
    clean = _result(chain(project, d0, with_noise=False))
    noisy = _result(chain(project, d0, with_noise=True))

    # The noise is like that of a real DTM (3.4 cm), measured by step 01 the same way.
    assert 0.025 <= noisy["noise_m"] <= 0.045
    assert noisy["omitted"] > 0

    # The main valley line runs on the axis: |x| ≤ 3 m all the way for y in [20; 300].
    main_clean, main_noisy = _main_valley(clean["valleys"]), _main_valley(noisy["valleys"])
    xy = shapely.get_coordinates(k.local_geom(main_noisy.geometry))
    strip_zone = (xy[:, 1] >= 20) & (xy[:, 1] <= 300)
    assert strip_zone.sum() > 200 and np.abs(xy[strip_zone, 0]).max() <= 3.0

    # Noise does not raise the order: the main valley is first-order (primary), and there are
    # no more higher-order segments than without noise.
    assert main_noisy.strahler <= main_clean.strahler == 1 and main_noisy.primary == 1
    assert (noisy["valleys"]["strahler"] > 1).sum() <= (clean["valleys"]["strahler"] > 1).sum()

    # The number of candidates stays manageable: at most 6 per valley, and in the main valley at
    # most two more A candidates than without noise.
    n_items = {}
    for j in noisy["candidates"].values():
        n_items[j["valley_id"]] = n_items.get(j["valley_id"], 0) + 1
    assert max(n_items.values()) <= 6

    def a_count(e, vid):
        return sum(1 for j in e["candidates"].values() if j["valley_id"] == vid and j["type_name"] == "A")

    assert a_count(noisy, main_noisy.id) <= a_count(clean, main_clean.id) + 2

    # The best candidates are near the noise-free case: B on the same level, within ±3 m; A1
    # within ±6 m (the minimum of r is flat, noise moves it back and forth).
    marks_clean, marks_noisy = clean["candidates"], noisy["candidates"]
    b_clean, b_noisy = marks_clean[f"{main_clean.id}-B"], marks_noisy[f"{main_noisy.id}-B"]
    # Sideways within the strip of the floor that is no flatter than the noise (strong: 4.6 m,
    # gentle: 7.1 m).
    x_tolerance = floor_half_width(d0, b_clean["y"])
    assert b_noisy["z_m"] == pytest.approx(b_clean["z_m"], abs=1e-6)
    assert abs(b_noisy["y"] - b_clean["y"]) <= 3.0 and abs(b_noisy["x"]) <= x_tolerance
    a_clean, a_noisy = marks_clean[f"{main_clean.id}-A1"], marks_noisy[f"{main_noisy.id}-A1"]
    assert abs(a_noisy["y"] - a_clean["y"]) <= 6.0 and abs(a_noisy["x"]) <= x_tolerance
