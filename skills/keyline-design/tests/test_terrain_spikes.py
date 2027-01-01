"""Experimental terrain warnings on synthetic grids."""
import json

import numpy as np
import pytest
import rasterio
from affine import Affine
from shapely.geometry import box

import common as k
from conftest import run_it
from prepare_terrain import normalized_gauss, source_mean, source_spikes, working_grid_repeats


def prepare(p):
    assert run_it(p, "prepare_terrain") == 0
    return json.loads((p.path_of.report_dir / "01-prepare.json").read_text(encoding="utf-8"))


def test_peak_and_pit_before_averaging_do_not_change_the_result(project):
    p = project("b", cell=0.5, config={"dem.buffer_m": 0.}, decisions={"dem_accepted": True})
    z = p.surface.z.copy()
    z[500, 480] += 2.
    z[530, 490] -= 1.5
    p.surface.write_grid(p.path_of.source_dem, z)
    report = prepare(p)
    spikes = report["source_spikes"]
    assert spikes["count"] == 2
    assert spikes["max_gap_m"] == pytest.approx(2.-0.5*0.09, abs=1e-5)
    x, y = k.level_coords(0., 250.)
    assert spikes["max_gap_xy"] == [x, y]
    assert any("before averaging" in w and f"x = {x:.2f}, y = {y:.2f}" in w for w in report["warning"])

    # On the 1 m working grid each step is already four times smaller.
    work = k.Surface.open_raster(p.path_of.work_dem)
    with rasterio.open(p.path_of.source_dem) as ds:
        raw = source_mean(ds, work.transform, work.z.shape, p.crs)
    expected = normalized_gauss(raw, k.value(p.cfg, "dem.smoothing_sigma_m") / work.cell)
    np.testing.assert_array_equal(work.z, expected.astype(np.float32))
    inside = k.rasterize_it(p.boundary, work)
    assert report["noise_std_m"] == round(float(np.std((raw-expected)[inside])), 4)


def test_source_windows_require_valid_neighbours_inside_the_polygon():
    axes = k.grid_axes(Affine(1., 0., 0., 0., -1., 20.))
    land = box(2., 0., 20., 20.).difference(box(8., 8., 12., 12.))
    row, col = np.indices((20, 20))
    z = 0.4*row + 0.2*col
    z[0, 5] += 9.      # edge of the raster
    z[4, 1] -= 9.      # beyond the boundary
    z[9, 9] += 9.      # hole in the polygon
    z[11, 12] -= 9.    # incomplete window at the hole
    z[15, 14] += 9.
    z[16, 15] = np.nan
    z[4, 10] += 1.5    # small compared with the range on this steep slope
    before = z.copy()
    result = source_spikes(z, axes, land)
    assert result["checked_count"] > 0
    assert result["count"] == 0
    np.testing.assert_array_equal(z, before)
    assert source_spikes(z[:2], axes, land) is None
    assert source_spikes(np.full_like(z, np.nan), axes, land) is None


def test_tile_seams_count_each_source_cell_once():
    z = np.zeros((518, 518))
    z[512, 513] = 4.
    z[513, 510] = -3.
    axes = k.grid_axes(Affine(1., 0., 0., 0., -1., 518.))
    result = source_spikes(z, axes, box(0., 0., 518., 518.))
    assert result == dict(checked_count=516**2, count=2, max_gap_m=4., max_gap_xy=[513.5, 5.5])


def test_repeated_blocks_warn_before_smoothing(project):
    p = project("b", decisions={"dem_accepted": True})
    row, col = np.indices(p.surface.z.shape)
    p.surface.write_grid(p.path_of.source_dem, 100. + row//10 + col//10)
    report = prepare(p)
    repeats = report["working_grid_repeats"]
    assert repeats["possible_upsampling"] is True
    for axis in ("horizontal", "vertical"):
        assert repeats[axis]["equal_share"] == pytest.approx(0.9, abs=0.01)
    assert any("native survey grid" in w and "before smoothing" in w for w in report["warning"])
    assert report["source_spikes"]["count"] == 0


def test_repeats_need_valid_pairs_and_several_changes_in_both_directions():
    row, col = np.indices((40, 50))
    inside = np.ones_like(row, bool)
    ratio = np.ones_like(row, float)
    for z in (row*0., row+col > 40, row//10, col//10, 0.03*row + 0.08*col + 0.01*np.sin(col*row)):
        assert working_grid_repeats(z, inside, ratio)["possible_upsampling"] is False
    z = 100. + row//10 + col//10
    assert working_grid_repeats(z, inside, ratio)["possible_upsampling"] is True
    z[:, 10::10] = np.nan
    assert working_grid_repeats(z, inside, ratio)["possible_upsampling"] is False
    ratio[10::10, :] = 0.5
    inside[20:, :] = False
    assert working_grid_repeats(z, inside, ratio)["vertical"]["pairs_count"] == 17*46
    assert working_grid_repeats(z, ~np.isfinite(z), ratio)["possible_upsampling"] is None


def test_repeated_crossings_of_a_single_terrace_are_not_copied_blocks():
    z = np.full((40, 40), 100.)
    z[5:35, 5:35] = 101.
    z[12:28, 12:28] = 100.
    z[5:13, 18:22] = 100.
    repeats = working_grid_repeats(z, np.ones_like(z, bool), np.ones_like(z))
    for axis in ("horizontal", "vertical"):
        assert repeats[axis]["equal_share"] > 0.8
        assert repeats[axis]["lines_with_three_changes_and_three_levels"] == 0
    assert repeats["possible_upsampling"] is False
