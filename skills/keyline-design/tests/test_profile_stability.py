"""Step 03 on synthetic valleys with the same measured upper reaches."""
import json

import numpy as np
from shapely.geometry import LineString

import common as k
from conftest import local_grid, run_it, write_flow, write_raster, write_ridge_lines, write_valley_lines
from valley_profiles import profiles as render_profiles


def test_upper_break_survives_extension_nodata_and_valley_order(project):
    """Compare A stations on the same 2 m grid. The noise estimate can change with length.

    A 50 m ripple cancels across each gradient window but contributes to the noise estimate.
    West drops from 8% to 3% at 120 m, then to 0.5% at 320 m (an even smaller ratio).
    East drops from 0.55% to 0.45% at 160 m, a low ratio within the roughness.
    """
    p = project("b", cell=2.0)
    assert k.value(p.cfg, "keypoint.a_noise_sigmas") == 3.0
    x, y = local_grid(p)
    s = 480.0 - y
    west = -0.08 * s + 0.05 * np.maximum(s - 120, 0) + 0.025 * np.maximum(s - 320, 0)
    east = -0.0055 * s + 0.001 * np.maximum(s - 160, 0)
    z = 100 + np.minimum(west + 0.12 * abs(x + 100), east + 0.12 * abs(x - 100))
    z += 0.03 * np.sin(2 * np.pi * s / 50)
    write_ridge_lines(p, [])
    write_flow(p, np.maximum(s, 0))  # Both lines already begin at their heads.

    def measure(length, measured, axes=(-100, 100)):
        write_raster(p, p.path_of.work_dem, np.where(s <= measured, z, np.nan))
        write_valley_lines(p, [LineString([(a, 480), (a, 480 - length)]) for a in axes])
        assert run_it(p, "find_keypoints", "--quiet") == 3
        profiles = k.read_gpkg(p.path_of.keypoint, "valley_profiles")
        assert list(profiles.groupby("x").s_m.max()) == [measured, measured]
        candidates = k.read_gpkg(p.path_of.keypoint, "keypoint_candidates")
        a = candidates[candidates.type_name == "A"]
        if measured < 100:
            assert a.empty  # Too little measured length for two 50 m windows.
        else:
            valleys = json.loads((p.path_of.report_dir / "03-keypoints.json").read_text(encoding="utf-8"))["valleys"]
            chart = render_profiles(a, profiles, 2, valleys)
            assert ("lower reach is missing" in chart) == (measured < length)
        found = []
        for r in a[a.ratio_r <= 0.85].itertuples():
            axis, north = k.local_coords(r.geometry.x, r.geometry.y)
            assert 480 - north == r.s_m
            if axis == 100:
                assert 0 < r.drop_pct < r.noise_floor_pct
            elif r.s_m == 120:
                assert r.rank == 1  # A stronger flattening downstream cannot displace it.
            found.append((axis, r.s_m, bool(r.significant)))
        return sorted(found)

    upper = measure(240, 240)
    assert upper == [(-100, 120, True), (100, 160, False)]
    extended = measure(460, 460)
    assert extended == sorted(upper + [(-100, 320, True)])
    assert measure(460, 460, axes=(100, -100)) == extended
    assert measure(460, 240) == upper
    assert measure(460, 96) == []
