"""Tests of `stake_out.py`: the acceptance tests, the skewed line, the complete (step 09) run with
a baseline, determinism and bad input.

The inputs are written by the helpers in conftest, not by another script.
"""
import csv
import json

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, box

import common as k
from conftest import (write_blocks, write_decision, run_it, write_ridge_lines, local_grid, write_guidelines,
                      write_config, write_rows, write_valley_distance, write_valley_lines)

CONTOUR_LINE = LineString([(-200, 250), (200, 250)])   # z = 100 m on surface `b`


def stakes(p):
    df = k.read_gpkg(p.path_of.stakeout, "stake_points")
    return df.sort_values(["line_id", "seq_no"]).reset_index(drop=True)


def b_project(project, valley_x=0.0, *, cell=1.0, line=CONTOUR_LINE):
    p = project("b", cell=cell)
    write_valley_lines(p, [LineString([(valley_x, 480), (valley_x, 20)])])
    write_guidelines(p, [line])
    return p


def write_coverage(p, codes):
    """Fingerprint of the test grids without running the preparation."""
    p.surface.write_grid(p.path_of.coverage_raster, codes)
    grids = k.grid_fingerprint(p.path_of)
    k.update_status(p.cfg, "01-prepare", 0, [p.path_of.source_dem, p.path_of.boundary], [], [], list(grids),
                      {"grid_sha256": grids})


def test_only_decided_guidelines(project):
    """The stakeout holds the decided lines: those of `guideline_directions`; before that decision,
    of the keylines the variant chosen by `keyline_length` (references/steps.md)."""
    p = b_project(project, cell=10)
    write_guidelines(p, [CONTOUR_LINE, LineString([(-100, 250), (100, 250)]),
                    LineString([(-200, 300), (200, 300)])],
                id=["KV1-C", "KV1", "BR1"], variant=["shared", "valley_shape", "-"],
                type_name=["keyline", "keyline", "below_ridge"])
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert set(stakes(p)["line_id"]) == {"KV1", "KV1-C", "BR1"}
    write_decision(p, "keyline_length", "shared")
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert set(stakes(p)["line_id"]) == {"KV1-C", "BR1"}
    write_decision(p, "guideline_directions", {"KV1-C": "down"})
    # The incomplete coverage of the dropped line BR1 does not affect the stakes of the chosen line.
    _, y = local_grid(p)
    write_coverage(p, np.where(y == 300, 2, 4))
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert set(stakes(p)["line_id"]) == {"KV1-C"}


def field_csv(p, offset, separate=None, title="field.csv"):
    """Field CSV: z_dem + offset at every stake, except as `separate` {(line_id, seq_no): offset}
    says."""
    df = stakes(p)
    with open(title, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["line_id", "seq_no", "z_measured"])
        for _, r in df.iterrows():
            d = (separate or {}).get((r["line_id"], int(r["seq_no"])), offset)
            w.writerow([r["line_id"], int(r["seq_no"]), f"{r['z_dem_m'] + d:.4f}"])
    return title


def spacing(df):
    xy = df[["x", "y"]].to_numpy()
    return np.hypot(*np.diff(xy, axis=0).T)


# --- Acceptance tests ------------------------------------------------------------------------

def test_b_contour_21_stakes(project, capsys):
    p = b_project(project)
    assert run_it(p, "stake_out", "--guidelines") == 0
    df = stakes(p)
    assert len(df) == 21
    assert spacing(df).max() <= 20.0 + 1e-6
    assert np.allclose(df["z_plan_m"], 100.0, atol=0.001)
    assert np.allclose(df["z_dem_m"], 100.0, atol=0.001)
    assert df["type_name"].iloc[0] == "end" and df["type_name"].iloc[-1] == "end"
    # The valley (x = 0) falls on a regular stake: they merge and the count does not grow.
    assert list(df["type_name"]).count("valley") == 1
    assert set(df["verification"]) == {"with a level: z_plan ± 0.05 m"}
    # CSV for the field instrument, with a decimal point.
    rows = p.path_of.stakeout_csv.read_text(encoding="utf-8").splitlines()
    assert rows[0] == "line_id,seq_no,x,y,z_plan_m"
    assert len(rows) == 22 and rows[1].endswith(",100.000")
    # Report and status under the step 04 key.
    mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
    step = k.read_status(p.cfg)["steps"]["04-stakeout"]
    assert step["status"] == "done"
    # An older preparation has no verified coverage. The summary shows this too.
    expected = {"status": "unchecked", "examined_count": 0, "weak_count": None}
    assert mark["summary"]["stake_dem_coverage"] == step["summary"]["stake_dem_coverage"] == expected
    assert str(p.path_of.coverage_raster) not in step["input_sha256"]
    assert "unchecked" in capsys.readouterr().out


def test_coverage_at_grid_edge_only_at_stakes(project, capsys):
    """At an edge cell centre the neighbour has zero weight. Data may be missing between two stakes."""
    p = b_project(project, cell=10, line=LineString([(220, 0), (240, 0)]))
    code = np.full_like(p.surface.z, 2)
    code[-1, -3:] = [3, 0, 3]
    p.surface.write_grid(p.path_of.work_dem, np.where(code == 0, np.nan, p.surface.z))
    write_coverage(p, code)
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert np.isfinite(stakes(p)["z_dem_m"]).all()
    mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
    step = k.read_status(p.cfg)["steps"]["04-stakeout"]
    expected = {"status": "complete", "examined_count": 2, "weak_count": 0}
    assert mark["summary"]["stake_dem_coverage"] == step["summary"]["stake_dem_coverage"] == expected
    assert step["input_sha256"][str(p.path_of.coverage_raster)] == k.file_hash(p.path_of.coverage_raster)
    assert "suitable on the ground" in capsys.readouterr().out


def test_coverage_small_bilinear_weight_counts(project, capsys):
    # The second stake is 1/3 mm from the cell centre on both axes.
    # A rounded point or an average of codes would lose the effect of the weak corner.
    p = b_project(project, valley_x=100, cell=10, line=LineString([(-30, 250), (29.999, 250.001)]))
    x, y = local_grid(p)
    code = np.full_like(x, 4)
    code[(x == -20) & (y == 260)] = 2
    code[(x == 30) & (y == 250)] = 1
    write_coverage(p, code)
    before = p.path_of.status.read_bytes()
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 2
    message = capsys.readouterr().out
    assert "2 stakes" in message and "KV1/2, KV1/4" in message
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()
    assert not (p.path_of.report_dir / "04-stakeout.json").exists()
    assert p.path_of.status.read_bytes() == before


def test_coverage_end_outside_grid(project, capsys):
    p = b_project(project, cell=10, line=LineString([(230, 0), (240.001, 0)]))
    write_coverage(p, np.full_like(p.surface.z, 4))
    assert run_it(p, "stake_out", "--guidelines") == 2
    assert "KV1/2" in capsys.readouterr().out
    assert not p.path_of.stakeout.exists()


def test_weak_baseline_keeps_earlier_field_measurement(project, capsys):
    p = b_project(project, cell=10)
    write_blocks(p, [box(-40, 180, 40, 220)], mode="straight", direction_deg=0.0)
    write_rows(p, [LineString([(-20, 200), (20, 200)])], mode="straight")
    x, y = local_grid(p)
    write_coverage(p, np.full_like(x, 4))
    assert run_it(p, "stake_out") == 0
    metrics = field_csv(p, 0.1)
    assert run_it(p, "stake_out", "--field", metrics) == 0
    assert "field_deviations" in k.gpkg_layers(p.path_of.stakeout)
    capsys.readouterr()
    write_coverage(p, np.where((x == 0) & (y == 200), 2, 4))
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir / "09-stakeout.json", p.path_of.status]
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, "stake_out", "--field", metrics) == 2
    assert "A-e-0/2" in capsys.readouterr().out
    assert [f.read_bytes() for f in files_list] == before


def test_vanished_verified_coverage_is_not_an_old_project(project):
    p = b_project(project, cell=10)
    write_coverage(p, np.full_like(p.surface.z, 4))
    p.path_of.coverage_raster.unlink()
    assert run_it(p, "stake_out", "--guidelines") == 1
    assert not p.path_of.stakeout.exists()


def test_field_one_flag_code_2(project):
    p = b_project(project)
    assert run_it(p, "stake_out", "--guidelines") == 0
    title = field_csv(p, 3.0, {("KV1", 7): 3.5})
    assert run_it(p, "stake_out", "--guidelines", "--field", title) == 2
    t = k.read_gpkg(p.path_of.stakeout, "field_deviations")
    assert len(t) == 21
    mark = t[t["flag"] == 1]
    assert list(zip(mark["line_id"], mark["seq_no"])) == [("KV1", 7)]
    assert mark["deviation_m"].iloc[0] == pytest.approx(0.5, abs=1e-3)
    assert k.read_status(p.cfg)["steps"]["04-stakeout"]["status"] == "failed"


def test_field_shared_offset_no_flag(project):
    p = b_project(project)
    assert run_it(p, "stake_out", "--guidelines") == 0
    title = field_csv(p, 3.0)
    assert run_it(p, "stake_out", "--guidelines", "--field", title) == 0
    t = k.read_gpkg(p.path_of.stakeout, "field_deviations")
    assert (t["flag"] == 0).all()
    mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
    assert mark["field"]["shared_offset_shift_m"] == pytest.approx(3.0, abs=1e-3)


# --- Further tests ---------------------------------------------------------------------------

def test_ridge_crossing_adds_stake(project):
    p = b_project(project)
    write_ridge_lines(p, [LineString([(-150, 480), (-150, 20)])])
    assert run_it(p, "stake_out", "--guidelines") == 0
    df = stakes(p)
    assert len(df) == 22
    g = df[df["type_name"] == "ridge"]
    assert len(g) == 1
    assert k.local_coords(g["x"].iloc[0], g["y"].iloc[0])[0] == pytest.approx(-150.0, abs=1e-3)
    assert spacing(df).max() <= 20.0 + 1e-6
    assert list(df["seq_no"]) == list(range(1, 23))


def test_skewed_line(project):
    p = b_project(project)
    write_config(p, {"guidelines.skew_pct": .5})
    write_guidelines(p, [CONTOUR_LINE], skew_pct=0.5, anchor_x=650000., anchor_y=250250., z_m=100.0)
    write_valley_distance(p, lambda x, y: np.abs(x))
    assert run_it(p, "stake_out", "--guidelines") == 0
    df = stakes(p)
    x, _ = k.local_coords(df["x"].to_numpy(), df["y"].to_numpy())
    assert np.allclose(df["z_plan_m"], 100.0 - 0.005 * np.abs(x), atol=0.002)
    assert df["z_plan_m"].min() == pytest.approx(99.0, abs=0.002)


def test_skewed_without_valley_distance_code_1(project):
    p = b_project(project)
    write_config(p, {"guidelines.skew_pct": .5})
    write_guidelines(p, [CONTOUR_LINE], skew_pct=0.5, anchor_x=650000., anchor_y=250250.)
    assert run_it(p, "stake_out", "--guidelines") == 1


def test_complete_run_with_baseline(project):
    p = b_project(project)
    straight = LineString([(-100, 150), (100, 150)])     # z = 91, baseline of a straight block
    curved = LineString([(-180, 200), (180, 200)])        # z = 95.5, curved block, not a guideline
    write_blocks(p, [box(-200, 250, 200, 300), box(-200, 180, 200, 230), box(-120, 120, 120, 170)],
             mode=["curved", "curved", "straight"], direction_deg=[float("nan"), float("nan"), 90.0])
    # pattern.gpkg|rows is one layer: write the rows of the three blocks together.
    g = [k.level_geom(v) for v in (CONTOUR_LINE, curved, straight, CONTOUR_LINE.parallel_offset(25))]
    k.write_gpkg(p.path_of.pattern, "rows",
              [{"id": "A-i-0", "block_id": "A", "mode": "curved", "k": 0, "selected": True},
               {"id": "B-i-0", "block_id": "B", "mode": "curved", "k": 0, "selected": True},
               {"id": "C-e-0", "block_id": "C", "mode": "straight", "k": 0, "selected": True},
               {"id": "A-i-1", "block_id": "A", "mode": "curved", "k": 1, "selected": True}],
              g, p.crs)
    assert run_it(p, "stake_out") == 0
    df = stakes(p)
    # A-i-0 lies on KV1: it gets no stakes of its own; a k = 1 row never does.
    assert set(df["line_id"]) == {"KV1", "B-i-0", "C-e-0"}
    c = df[df["line_id"] == "C-e-0"]
    assert len(c) == 11 and np.allclose(c["z_plan_m"], c["z_dem_m"])
    # direction_deg = 90° (mathematical: north) → compass bearing 0°
    assert set(c["verification"]) == {"by bearing: 0.0° (from north, clockwise; "
                                    "direction_deg 90.0°)"}
    b = df[df["line_id"] == "B-i-0"]
    assert np.allclose(b["z_plan_m"], 95.5, atol=0.001)
    al = k.read_gpkg(p.path_of.stakeout, "baselines")
    assert list(al["block_id"]) == ["C"] and al["direction_deg"].iloc[0] == pytest.approx(90.0)
    assert al["length_m"].iloc[0] == pytest.approx(200.0)
    assert k.read_status(p.cfg)["steps"]["09-stakeout"]["status"] == "done"


def test_determinism(project):
    p = b_project(project)
    write_ridge_lines(p, [LineString([(-150, 480), (-150, 20)])])

    def status():
        output = {}
        for r in k.gpkg_layers(p.path_of.stakeout):
            df = k.read_gpkg(p.path_of.stakeout, r)
            output[r] = (df.drop(columns="geometry").to_json(),
                     [shapely.to_wkb(g, hex=True) for g in df.geometry])
        return output, p.path_of.stakeout_csv.read_bytes()

    assert run_it(p, "stake_out", "--guidelines") == 0
    first = status()
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert status() == first


def test_missing_guideline_code_1(project):
    p = project("b")
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    assert run_it(p, "stake_out", "--guidelines") == 1
    assert not p.path_of.stakeout.exists()


def test_unknown_field_stake_code_1(project):
    p = b_project(project)
    with open("bad.csv", "w", encoding="utf-8") as fp:
        fp.write("line_id,seq_no,z_measured\nKV9,1,100.0\n")
    assert run_it(p, "stake_out", "--guidelines", "--field", "bad.csv") == 1


def test_complete_run_without_rows_code_1(project):
    p = b_project(project)
    write_blocks(p, [box(-200, 250, 200, 300)])
    assert run_it(p, "stake_out") == 1


@pytest.mark.parametrize("rip_layer, expected", [(False, 1), (True, 0)])
def test_separate_tree_row_and_rip_rips_layer(project, rip_layer, expected):
    """With separate tree row and rip (`bundle.separate_tree_row_and_rip` = true) and bundle rows the
    `pattern.gpkg|rips` layer is mandatory: without it the exit code is 1 (as in measure_rows) and
    there is no output; with it the stake points get an `on_rip` field (the rip is on the west half
    of the tree row)."""
    p = b_project(project)
    write_config(p, {"bundle.separate_tree_row_and_rip": True})
    write_blocks(p, [box(-200, 180, 200, 230)], mode="bundle")
    write_rows(p, [LineString([(-180, 200), (180, 200)])], mode="bundle", k=[0])
    write_guide_line(p, 95.5)
    if rip_layer:
        k.write_gpkg(p.path_of.pattern, "rips", [{"id": "A-k-0-S1", "row_id": "A-k-0", "block_id": "A",
                                          "k": 0, "length_m": 100.0}],
                  [k.level_geom(LineString([(-180, 200), (-80, 200)]))], p.crs)
    assert run_it(p, "stake_out") == expected
    if expected:
        assert not p.path_of.stakeout.exists()
        return
    df = stakes(p)
    a = df[df["line_id"] == "A-k-0"]
    assert a["on_rip"].any() and not a["on_rip"].all()


def write_guide_line(p, level_m, block_id="A"):
    """`pattern.gpkg|guideline_lines`: the guideline of a bundle with its level (draw_bundles output)."""
    k.write_gpkg(p.path_of.pattern, "guideline_lines",
              [{"id": block_id, "source": "contour", "level_m": level_m}],
              [k.level_geom(LineString([(-180, 200), (180, 200)]))], p.crs)


def test_bundle_row_z_plan_is_the_guideline_level(project):
    """The k = 0 bundle row is the guideline of the bundle, a contour of the skewed surface: the
    z_plan_m of a stake is level_m − skew · valley distance, not the DEM median along the row
    (the median would be wrong on a skewed line)."""
    p = b_project(project)
    write_config(p, {"guidelines.skew_pct": 1.0, "bundle.straightness_m": 0.0})
    write_guidelines(p, [CONTOUR_LINE], type_name="below_ridge")
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_blocks(p, [box(-200, 180, 200, 240)], mode="bundle")
    write_rows(p, [LineString([(-180, 200), (180, 200)])], mode="bundle", k=[0])
    write_guide_line(p, 95.0)
    assert run_it(p, "stake_out") == 0
    df = stakes(p)
    a = df[df["line_id"] == "A-k-0"]
    x, _ = k.local_coords(a["x"].to_numpy(), a["y"].to_numpy())
    assert len(a) > 2
    assert np.allclose(a["z_plan_m"], 95.0 - 0.01 * np.abs(x), atol=0.002)
    assert set(a["verification"]) == {"with a level: z_plan ± 0.05 m"}


def test_straightened_bundle_row_gets_the_ground_height(project):
    """A straightened guideline (`bundle.straightness_m` > 0) is no contour: the planned height of a
    stake is the ground, and it is set out by coordinates."""
    p = b_project(project)
    write_config(p, {"guidelines.skew_pct": 1.0, "bundle.straightness_m": 100000.0})
    write_guidelines(p, [CONTOUR_LINE], type_name="below_ridge")
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_blocks(p, [box(-200, 180, 200, 240)], mode="bundle")
    write_rows(p, [LineString([(-180, 195), (180, 215)])], mode="bundle", k=[0])
    write_guide_line(p, 95.0)
    assert run_it(p, "stake_out") == 0
    df = stakes(p)
    a = df[df["line_id"] == "A-k-0"]
    assert len(a) > 2 and np.ptp(a["z_dem_m"]) > 0.1
    assert np.allclose(a["z_plan_m"], a["z_dem_m"])
    assert a["verification"].str.startswith("by coordinates").all()


def test_bundle_row_without_guideline_code_1(project):
    p = b_project(project)
    write_blocks(p, [box(-200, 180, 200, 240)], mode="bundle")
    write_rows(p, [LineString([(-180, 200), (180, 200)])], mode="bundle", k=[0])
    assert run_it(p, "stake_out") == 1
    assert not p.path_of.stakeout.exists()


def test_millimetre_rounded_stake_is_checked_too():
    from affine import Affine
    from stake_out import stake_dem_coverage
    tr = Affine(1., 0., 1/4096, 0., -1., 2.)
    original = shapely.Point(tr @ (1.5, .5))
    f = k.Surface([[2, 3, 3], [2, 3, 3]], tr, "EPSG:32633")
    assert f.pixel(original.x, original.y) == (0., 1.)
    with pytest.raises(SystemExit) as error:
        stake_dem_coverage([({"line_id": "A", "seq_no": 1, "z_dem_m": 100., "z_plan_m": 100.}, original)], f)
    assert error.value.code == 2


@pytest.mark.parametrize("z", [np.nan, np.inf])
@pytest.mark.parametrize("with_coverage", [True, False])
def test_finite_stake_elevation_needed_for_full_coverage(z, with_coverage):
    from affine import Affine
    from stake_out import stake_dem_coverage
    f = k.Surface([[3, 3], [3, 3]], Affine(1., 0., 0., 0., -1., 2.), "EPSG:32633")
    with pytest.raises(SystemExit) as error:
        r = {"line_id": "A", "seq_no": 1, "z_dem_m": z, "z_plan_m": 100.}
        stake_dem_coverage([(r, shapely.Point(.5, 1.5))], f if with_coverage else None)
    assert error.value.code == 2


def test_curved_median_coverage_between_stakes(project, capsys):
    """A gap between two stakes with full samples can change the planned level."""
    p = b_project(project, cell=10)
    write_blocks(p, [box(10, 180, 50, 220)], mode="curved")
    write_rows(p, [LineString([(20, 200), (40, 200)])])
    x, y = local_grid(p)
    write_coverage(p, np.full_like(x, 4))
    assert run_it(p, "stake_out") == 0
    df = stakes(p)
    assert len(df[df["line_id"] == "A-i-0"]) == 2
    metrics = field_csv(p, 0.)
    assert run_it(p, "stake_out", "--field", metrics) == 0
    capsys.readouterr()
    write_coverage(p, np.where((x == 30) & (y == 200), 2, 4))
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir / "09-stakeout.json", p.path_of.status]
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, "stake_out", "--field", metrics) == 2
    message = capsys.readouterr().out
    assert "A-i-0" in message and "19 of 21 samples" in message and "median" in message
    assert [f.read_bytes() for f in files_list] == before
    assert k.read_status(p.cfg)["steps"]["09-stakeout"]["summary"]["median_coverage"] == {
        "status": "complete", "examined_count": 21, "weak_count": 0}


def test_curved_median_old_project_and_new_preparation(project):
    import project_status
    p = b_project(project, cell=10)
    write_blocks(p, [box(10, 180, 50, 220)], mode="curved")
    write_rows(p, [LineString([(20, 200), (40, 200)])])
    assert run_it(p, "stake_out") == 0
    x, y = local_grid(p)
    write_coverage(p, np.where((x == 30) & (y == 200), 2, 4))
    old = project_status.check(p.cfg)[-1]
    assert old["step"] == "09-stakeout" and old["stale"]
    assert any("coverage" in reason for reason in old["reasons"])
    old_summary = k.read_status(p.cfg)["steps"]["09-stakeout"]["summary"]
    assert old_summary["median_sample_count"] == 21
    assert old_summary["median_coverage"] == {
        "status": "unchecked", "examined_count": 0, "weak_count": None}
    write_coverage(p, np.full_like(x, 3))
    assert run_it(p, "stake_out") == 0
    assert not project_status.check(p.cfg)[-1]["stale"]


def test_no_stake_at_all():
    from stake_out import stake_dem_coverage
    with pytest.raises(SystemExit) as error:
        stake_dem_coverage([], None)
    assert error.value.code == 1


def test_first_field_measurement_on_moved_stake(project, capsys):
    p = b_project(project, cell=10)
    assert run_it(p, "stake_out", "--guidelines") == 0
    metrics = field_csv(p, 0.)
    write_guidelines(p, [LineString([(-200, 251), (200, 251)])])
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir / "04-stakeout.json", p.path_of.status]
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, "stake_out", "--guidelines", "--field", metrics) == 1
    error = capsys.readouterr().err
    assert "KV1/1" in error and "separate" in error
    assert [f.read_bytes() for f in files_list] == before
    write_guidelines(p, [CONTOUR_LINE])
    assert run_it(p, "stake_out", "--guidelines", "--field", metrics) == 0


def test_missing_earlier_measurement_layer_stops(project, capsys):
    p = b_project(project, cell=10)
    assert run_it(p, "stake_out", "--guidelines") == 0
    metrics = field_csv(p, 0.)
    assert run_it(p, "stake_out", "--guidelines", "--field", metrics) == 0
    original = p.path_of.stakeout.with_name("earlier_one.gpkg")
    p.path_of.stakeout.rename(original)
    content = original.read_bytes()
    assert run_it(p, "stake_out", "--guidelines", "--field", metrics) == 1
    assert "earlier field measurement layer is missing" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists() and original.read_bytes() == content


@pytest.mark.parametrize("title", ["median_coverage", "stake_dem_coverage"])
def test_interim_status_with_missing_check(project, title):
    from project_status import check
    p = b_project(project, cell=10)
    write_coverage(p, np.full_like(p.surface.z, 4))
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert not check(p.cfg)[-1]["stale"]
    info = k.read_status(p.cfg)
    summary_data = info["steps"]["04-stakeout"]["summary"]
    del summary_data[title]
    k.write_json(p.path_of.status, info)
    basis = check(p.cfg)[-1]
    assert basis["stale"] and any("coverage" in reason for reason in basis["reasons"])


@pytest.mark.parametrize("layer_name", ["start_lines", "rows"])
@pytest.mark.parametrize("faulty", [
    None, LineString(), LineString([(1, 1), (1, 1)]),
    k.level_geom(shapely.MultiLineString([[(20, 200), (25, 200)], [(35, 200), (40, 200)]])),
    k.level_geom(LineString([(20, 190), (40, 210), (20, 210), (40, 190)])),
    k.level_geom(LineString([(20, 190), (40, 210), (20, 210), (20, 190)])),
    k.level_geom(LineString([(20, 190), (40, 190), (30, 190)])),
], ids=["absent", "empty_value", "zero", "multipart", "self_intersecting", "closed", "turning_back"])
def test_invalid_selected_geometry(project, monkeypatch, layer_name, faulty, capsys):
    import stake_out as t
    p = b_project(project, cell=10)
    write_blocks(p, [box(10, 180, 50, 220)], mode="curved")
    write_rows(p, [LineString([(20, 200), (40, 200)])])
    original = t.read_layer

    def read_file(cfg, file_path, title, **keys_list):
        df = original(cfg, file_path, title, **keys_list)
        if title == layer_name:
            df.at[df.index[0], "geometry"] = faulty
        return df

    monkeypatch.setattr(t, "read_layer", read_file)
    assert run_it(p, "stake_out") == 1
    if isinstance(faulty, shapely.MultiLineString):
        assert "single valid" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


def test_status_reports_old_coverage(project, capsys):
    from project_status import check
    p = b_project(project, cell=10)
    assert run_it(p, "stake_out", "--guidelines") == 0
    row_line = check(p.cfg)[-1]
    assert row_line["coverage_unchecked"] and not row_line["stale"]
    capsys.readouterr()
    assert run_it(p, "project_status") == 2
    assert "source coverage of the stakeout elevation samples is unchecked" in capsys.readouterr().out


@pytest.mark.parametrize("mode", ["moved", "reversed"])
def test_issued_plan_coordinate_after_overwritten_plan(project, mode, tmp_path, capsys):
    p = b_project(project, cell=10)
    assert run_it(p, "stake_out", "--guidelines") == 0
    table_data = p.path_of.stakeout_csv.read_text(encoding="utf-8").splitlines()
    m = tmp_path / "field-released.csv"
    m.write_text(table_data[0]+",z_measured\n"+table_data[1]+",100\n", encoding="utf-8")
    place = LineString([(-200, 251), (200, 251)]) if mode == "moved" else CONTOUR_LINE.reverse()
    write_guidelines(p, [place])
    assert run_it(p, "stake_out", "--guidelines") == 0
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir / "04-stakeout.json", p.path_of.status, m]
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, "stake_out", "--guidelines", "--field", m) == 1
    assert "plan coordinate" in capsys.readouterr().err
    assert [f.read_bytes() for f in files_list] == before


def test_issued_plan_coordinate_and_repeated_measurement(project, tmp_path):
    p = b_project(project, cell=10)
    assert run_it(p, "stake_out", "--guidelines") == 0
    table_data = p.path_of.stakeout_csv.read_text(encoding="utf-8").splitlines()
    m = tmp_path / "field-released.csv"
    m.write_text(table_data[0]+",z_measured\n"+table_data[1]+",100\n", encoding="utf-8")
    n = tmp_path / "repeated.csv"
    n.write_text(table_data[0]+",z_measured\n"+table_data[1]+",100.1\n", encoding="utf-8")
    before = [m.read_bytes(), n.read_bytes()]
    for file_path, expected in [(m, None), (m, False), (n, True)]:
        assert run_it(p, "stake_out", "--guidelines", "--field", file_path) == 0
        mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
        assert mark["field"]["plan_coords_match"] is True
        assert mark["field"]["metrics_file_changed"] is expected
        assert mark["summary"]["field_sha256"] == k.file_hash(file_path)
        assert [m.read_bytes(), n.read_bytes()] == before


@pytest.mark.parametrize(("names_list", "info"), [
    ("x", "0"), ("y", "0"), ("x,y", "0,nan"), ("x,y", ",0"), ("x,y", "0,0")])
def test_issued_plan_coordinate_in_new_folder(project, names_list, info, tmp_path):
    p = b_project(project, cell=10)
    m = tmp_path / "field-released.csv"
    m.write_text(f"line_id,seq_no,z_measured,{names_list}\nKV1,1,100,{info}\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--guidelines", "--field", m) == 1
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


def test_without_issued_plan_coordinate_no_location_proof(project, tmp_path, capsys):
    p = b_project(project, cell=10)
    m = tmp_path / "field.csv"
    m.write_text("line_id,seq_no,z_measured\nKV1,1,100\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--guidelines", "--field", m) == 0
    mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
    assert mark["field"]["plan_coords_match"] is None
    assert "measurement location is not verified" in capsys.readouterr().out
    assert run_it(p, "stake_out", "--guidelines", "--field", m, "--quiet") == 0
    mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
    assert "measurement location is not verified" in " ".join(mark["remarks"])


@pytest.mark.parametrize("with_coverage", [False, True])
def test_finite_median_from_every_sample(project, capsys, with_coverage):
    p = b_project(project, cell=10)
    write_blocks(p, [box(10, 180, 50, 220)], mode="curved")
    write_rows(p, [LineString([(20, 200), (40, 200)])])
    assert run_it(p, "stake_out") == 0
    x, y = local_grid(p)
    hole = (x == 30) & (y == 200)
    p.surface.write_grid(p.path_of.work_dem, np.where(hole, np.nan, p.surface.z))
    if with_coverage:
        write_coverage(p, np.where(hole, 0, 4))
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir / "09-stakeout.json", p.path_of.status]
    before = [f.read_bytes() for f in files_list]
    capsys.readouterr()
    assert run_it(p, "stake_out", "--quiet") == 2
    assert "19 of 21 samples" in capsys.readouterr().out
    assert [f.read_bytes() for f in files_list] == before


@pytest.mark.parametrize("code", [np.nan, 5])
def test_invalid_coverage_code(project, code):
    p = b_project(project, cell=10)
    write_coverage(p, np.full_like(p.surface.z, code))
    assert run_it(p, "stake_out", "--guidelines") == 1
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


@pytest.mark.parametrize("header", ["X,Y", " x , y "])
def test_plan_coordinate_header_and_axis_swap(project, tmp_path, capsys, header):
    p = b_project(project, cell=10)
    m = tmp_path / "metrics.csv"
    title = f"line_id,seq_no,z_measured,{header}\nKV1,1,100,"
    m.write_text(title+"250250,649800\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--guidelines", "--field", m) == 1
    assert "swapped" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists()
    m.write_text(title+"649800,250250\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--guidelines", "--field", m) == 0
    assert k.read_status(p.cfg)["steps"]["04-stakeout"]["summary"]["plan_coords_match"] is True


@pytest.mark.parametrize("old", [False, True])
def test_plan_coordinates_kept_on_partial_measurement(project, tmp_path, capsys, old):
    p = b_project(project, cell=10)
    a, b = tmp_path / "first.csv", tmp_path / "second.csv"
    header = "line_id,seq_no,z_measured,x,y\n"
    first, second = "KV1,1,100,649800,250250\n", "KV1,2,100,649820,250250\n"
    a.write_text(header+first+second, encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet")
    assert run_it(p, *args, "--field", a) == 0
    report_it = p.path_of.report_dir / "04-stakeout.json"
    if old:
        # In the previous release only the field part of the report recorded the match.
        for path_of in (report_it, p.path_of.status):
            info = json.loads(path_of.read_text(encoding="utf-8"))
            row_line = info if path_of == report_it else info["steps"]["04-stakeout"]
            row_line["summary"].pop("plan_coords_match", None)
            k.write_json(path_of, info)
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, report_it, p.path_of.status, a]
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, *args) == 1
    capsys.readouterr()
    b.write_text("line_id,seq_no,z_measured\nKV1,1,100.1\nKV1,2,100\n", encoding="utf-8")
    assert run_it(p, *args, "--field", b) == 1
    assert "plan coordinate" in capsys.readouterr().err
    assert [f.read_bytes() for f in files_list] == before
    new = header+first.replace("100,", "100.1,")
    b.write_text(new, encoding="utf-8")
    assert run_it(p, *args, "--field", b) == 1
    error = capsys.readouterr().err
    assert "KV1/2" in error and "all earlier" in error
    assert [f.read_bytes() for f in files_list] == before
    b.write_text(new+second, encoding="utf-8")
    assert run_it(p, *args, "--field", b) == 0
    assert a.read_bytes() == before[-1]
    new_mark = json.loads(report_it.read_text(encoding="utf-8"))
    assert new_mark["field"]["metrics_file_changed"] is True
    assert new_mark["field"]["previous_field_sha256"] == k.file_hash(a)
    assert new_mark["field"]["plan_coords_match"] is True
    assert len(k.read_gpkg(p.path_of.stakeout, "field_deviations")) == 2


@pytest.mark.parametrize("plan", [False, True], ids=["dem", "valley_dist"])
@pytest.mark.parametrize("measured", [False, True], ids=["no-measured", "measured"])
def test_old_stake_missing_elevation_before_writing(project, plan, measured, capsys):
    p = b_project(project, cell=10)
    if plan:
        write_config(p, {"guidelines.skew_pct": .5})
        write_guidelines(p, [CONTOUR_LINE], skew_pct=.5, anchor_x=650000., anchor_y=250250.)
        write_valley_distance(p, lambda x, y: np.abs(x))
    assert run_it(p, "stake_out", "--guidelines") == 0
    metrics = field_csv(p, .1)
    if not measured:
        # KV1/1, whose elevation is faulty, has not been measured yet.
        (p.root_dir / metrics).write_text("line_id,seq_no,z_measured\nKV1,2,100.1\n", encoding="utf-8")
    args = ("stake_out", "--guidelines", "--field", metrics, "--quiet")
    assert run_it(p, *args) == 0
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir / "04-stakeout.json", p.path_of.status]
    before = [f.read_bytes() for f in files_list]
    x, y = local_grid(p)
    hole = (x == -200) & (y == 250)
    p.surface.write_grid(p.path_of.valley_distance_raster if plan else p.path_of.work_dem,
                      np.where(hole, np.nan, np.abs(x) if plan else p.surface.z))
    capsys.readouterr()
    assert run_it(p, *args) == 2
    assert [f.read_bytes() for f in files_list] == before
    assert "KV1/1" in capsys.readouterr().out


@pytest.mark.parametrize("mode", [
    "X,Y", " x , y ", "three", "rewritten", "outer", "linked", "vanished", "unreadable", "correct-new",
])
@pytest.mark.parametrize("manifest_only", [False, True])
def test_old_sheet_unrecognised_coordinates(project, tmp_path, monkeypatch, mode, manifest_only, capsys):
    import stake_out as t
    # The first reader saw no extra columns at all, the next one only columns named exactly x and y.
    root_dir = tmp_path / "project"
    root_dir.mkdir()
    monkeypatch.chdir(root_dir)
    p = b_project(project, cell=10)
    a = (tmp_path if mode == "outer" else root_dir) / "old.csv"
    b = root_dir / "new.csv"
    header = mode if "," in mode else "X,Y"
    simple = "line_id,seq_no,z_measured\nKV1,1,100\nKV1,2,100.2\n"
    complete = (f"line_id,seq_no,z_measured,{header}\n"
              "KV1,1,100,649800,250250\nKV1,2,100.2,649820,250250\n")
    a.write_text(simple if mode == "three" else complete, encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    assert run_it(p, *args, a) == 0
    sheet = p.path_of.report_dir / "04-stakeout.json"
    for path_of in (sheet, p.path_of.status):
        info = json.loads(path_of.read_text(encoding="utf-8"))
        row_line = info if path_of == sheet else info["steps"]["04-stakeout"]
        row_line["summary"].pop("plan_coords_match")
        if manifest_only:
            row_line["summary"].pop("field_sha256")
            if path_of == sheet:
                info["field"].pop("plan_coords_match")
        elif path_of == sheet:
            info["field"]["plan_coords_match"] = None
        k.write_json(path_of, info)
    if mode == "rewritten":
        a.write_text(simple, encoding="utf-8")
    if mode == "vanished":
        a.unlink()
    if mode == "linked":
        outer = a.rename(tmp_path / "outer.csv")
        a.symlink_to(outer)
    if mode in ("outer", "linked", "unreadable"):
        original = type(a).open

        def local_only(path_of, *args, **kwargs):
            if mode == "unreadable" and path_of == a:
                raise PermissionError(a)
            assert path_of.resolve() != a.resolve()
            return original(path_of, *args, **kwargs)

        monkeypatch.setattr(type(a), "open", local_only)
    layer_name = f"{p.path_of.stakeout}|field_deviations"
    old = k.file_hash(layer_name)
    assert old
    b.write_text(simple.replace("100\n", "100.1\n"), encoding="utf-8")
    if mode not in ("three", "correct-new"):
        files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, sheet, p.path_of.status, b]
        before = [f.read_bytes() for f in files_list]
        for _ in range(2):
            assert run_it(p, *args, b) == 1
            assert [f.read_bytes() for f in files_list] == before and k.file_hash(layer_name) == old
            if "," not in mode:
                message = capsys.readouterr().err
                assert "copy" in message and "x,y" in message and "separate output folder" in message
    if mode != "three":
        def forbidden(*args):
            pytest.fail("A complete new sheet does not need the earlier one to be read again.")

        monkeypatch.setattr(t, "old_sheet_coords", forbidden)
        b.write_text(complete.replace("100,", "100.1,"), encoding="utf-8")
    assert run_it(p, *args, b) == 0
    mark = json.loads(sheet.read_text(encoding="utf-8"))
    assert mark["field"]["shared_offset_shift_m"] == pytest.approx(.15)
    assert mark["field"]["evaluated_count"] == 2 and k.file_hash(layer_name) != old


@pytest.mark.parametrize(("header", "surplus"), [("GRID_X,GRID_Y", "0,0"), ("date", "2026-01-01")])
def test_unknown_column_is_not_a_three_column_measurement(project, header, surplus, capsys):
    p = b_project(project, cell=10)
    a = p.root_dir / "metrics.csv"
    a.write_text(f"line_id,seq_no,z_measured,{header}\nKV1,1,100,{surplus}\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--guidelines", "--field", a) == 1
    assert "x,y" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists() and not p.path_of.status.exists()


@pytest.mark.parametrize("mode", ["file_path", "folder", "reference_text", "gpkg"])
def test_field_sheet_fingerprint_cannot_be_another_files(project, mode, capsys):
    p = b_project(project, cell=10)
    old = p.root_dir / "A.csv"
    old.write_text("line_id,seq_no,z_measured,x,y\nKV1,1,134,649800,250250\nKV1,2,100,649820,250250\n",
                    encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    assert run_it(p, *args, old) == 2
    new = p.root_dir / {"file_path": "A.csv|new.csv", "folder": "A.csv|new/new.csv",
                     "reference_text": "A.csv|others.csv", "gpkg": "metrics.GPKG"}[mode]
    new.parent.mkdir(exist_ok=True)
    new.write_text("line_id,seq_no,z_measured\nKV1,1,100\nKV1,2,100\n", encoding="utf-8")
    if mode == "reference_text":
        (p.root_dir / "new.csv").symlink_to(new)
        new = p.root_dir / "new.csv"
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.status, p.path_of.report_dir / "04-stakeout.json"]
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, *args, new) == 1
    assert (".gpkg" if mode == "gpkg" else "|") in capsys.readouterr().err
    assert [f.read_bytes() for f in files_list] == before


@pytest.mark.parametrize("manifest_only", [True, False])
def test_old_unidentified_place_cannot_remove_a_flag(project, manifest_only):
    from project_status import check

    p = b_project(project, cell=10)
    a, b = p.root_dir / "original.csv", p.root_dir / "repair_fix.csv"
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    a.write_text("line_id,seq_no,z_measured\nKV1,1,134\nKV1,2,101\n", encoding="utf-8")
    assert run_it(p, *args, a) == 2
    # The old program skipped unknown columns. The file fingerprint covers the whole sheet.
    a.write_text("line_id,seq_no,z_measured,GRID_X,GRID_Y\nKV1,1,134,0,0\nKV1,2,101,0,1\n", encoding="utf-8")
    sheet = p.path_of.report_dir / "04-stakeout.json"
    for path_of in (p.path_of.status, sheet):
        info = json.loads(path_of.read_text(encoding="utf-8"))
        row_line = info if path_of == sheet else info["steps"]["04-stakeout"]
        if path_of == p.path_of.status:
            row_line["input_sha256"][str(a)] = k.file_hash(a)
        else:
            assert len(info["field"]["flagged"]) == 2
        summary_data = row_line["summary"]
        summary_data.pop("three_column_field_sheet", None)
        if manifest_only:
            summary_data.pop("plan_coords_match")
            summary_data.pop("field_sha256")
        else:
            assert summary_data["plan_coords_match"] is None
            summary_data["field_sha256"] = k.file_hash(a)
        k.write_json(path_of, info)
    b.write_text("line_id,seq_no,z_measured\nKV1,1,100\nKV1,2,100\n", encoding="utf-8")
    files_list = [p.path_of.status, p.path_of.stakeout, p.path_of.stakeout_csv, sheet, a, b]
    before = [f.read_bytes() for f in files_list]
    assert check(p.cfg)[-1]["stale"]
    assert run_it(p, *args, b) == 1
    assert [f.read_bytes() for f in files_list] == before
    b.write_text("line_id,seq_no,z_measured,x,y,z_plan_m\n"
                 "KV1,1,100,649800,250250,100\nKV1,2,100,649820,250250,100\n", encoding="utf-8")
    assert run_it(p, *args, b) == 0
    field = json.loads(sheet.read_text(encoding="utf-8"))["field"]
    assert field["plan_coords_match"] is True
    assert field["previous_field_sha256"] == k.file_hash(a)
    assert not check(p.cfg)[-1]["stale"]


@pytest.mark.parametrize("header,in_place", [("", False), ("X,Y", False), ("GRID_X,GRID_Y", True)])
def test_repeating_09_also_counts_the_04_field_sheet(project, header, in_place):
    p = b_project(project, cell=10)
    write_blocks(p, [box(-230, 10, 230, 490)], mode="straight", direction_deg=0.)
    write_rows(p, [LineString([(-200, 300), (200, 300)])], mode="straight")
    a, b, c = (p.root_dir / title for title in ("first.csv", "second.csv", "repair_fix.csv"))
    if in_place:
        b = a
    base = "line_id,seq_no,z_measured\nKV1,1,100\nKV1,2,100\n"
    args = ("stake_out", "--quiet", "--field")
    a.write_text(base, encoding="utf-8")
    assert run_it(p, *args, a, "--guidelines") == 0
    # An older release evaluated only the three base fields of the step 04 sheet, but identified the whole sheet.
    if header:
        a.write_text(f"line_id,seq_no,z_measured,{header}\nKV1,1,100,0,0\nKV1,2,100,0,0\n", encoding="utf-8")
    mark = k.file_hash(a)
    b.write_text(base.replace("1,100", "1,134"), encoding="utf-8")
    assert run_it(p, *args, b) == 2
    info = k.read_status(p.cfg)
    info["steps"]["04-stakeout"]["input_sha256"][str(a)] = mark
    files_list = [p.path_of.status, p.path_of.stakeout, p.path_of.stakeout_csv]
    for step in ("04-stakeout", "09-stakeout"):
        path_of = p.path_of.report_dir / (step + ".json")
        files_list.append(path_of)
        row_line = json.loads(path_of.read_text(encoding="utf-8"))
        if step == "09-stakeout":
            assert [v["deviation_m"] for v in row_line["field"]["flagged"]] == [17, -17]
        for key_of in ("field_sha256", "plan_coords_match", "three_column_field_sheet", "adopted_04_field_sha256"):
            row_line["summary"].pop(key_of, None)
        info["steps"][step]["summary"] = row_line["summary"]
        k.write_json(path_of, row_line)
    k.write_json(p.path_of.status, info)
    before = [f.read_bytes() for f in files_list]
    c.write_text(base, encoding="utf-8")
    assert run_it(p, *args, c) == (1 if header else 0)
    if header:
        assert [f.read_bytes() for f in files_list] == before


@pytest.mark.parametrize("mode", ["same", "missing", "two"])
def test_old_sheet_only_in_the_input_manifest(project, tmp_path, mode):
    p = b_project(project, cell=10)
    a, b = tmp_path / "survey", tmp_path / "new.csv"
    a.write_text("line_id,seq_no,z_measured\nKV1,1,134\nKV1,2,101\n", encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    assert run_it(p, *args, a) == 2
    info = k.read_status(p.cfg)
    previous = info["steps"]["04-stakeout"]
    old = previous["summary"].pop("field_sha256")
    previous["summary"].pop("plan_coords_match")
    if mode == "missing":
        previous.pop("input_sha256")
    if mode == "two":
        previous["input_sha256"]["other.csv"] = old
    k.write_json(p.path_of.status, info)
    if mode == "same":
        a.rename(b)
        assert run_it(p, *args, b) == 2
        mark = json.loads((p.path_of.report_dir / "04-stakeout.json").read_text(encoding="utf-8"))
        assert mark["field"]["previous_field_sha256"] == old
        assert mark["field"]["metrics_file_changed"] is False
    else:
        b.write_text("line_id,seq_no,z_measured\nKV1,1,100\nKV1,2,100\n", encoding="utf-8")
        original = k.stakeout_fingerprint(p.path_of)
        assert run_it(p, *args, b) == 1
        assert k.stakeout_fingerprint(p.path_of) == original and k.read_status(p.cfg) == info


@pytest.mark.parametrize("case_item", [
    "missing_layer", "missing_layer-manifest-without", "partial_sheet", "other-stake", "vanished", "complete", "no-measured",
])
def test_old_measurement_with_incomplete_layer(project, monkeypatch, case_item, capsys):
    """The old version kept a stake without DEM only on the field sheet and in the count."""
    import stake_out as t

    p = b_project(project, cell=10)
    x, y = local_grid(p)
    first = "KV1,1,134,649800,250250\n"
    second = "KV1,2,100,649820,250250\n"
    third = "KV1,3,100,649840,250250\n"
    head_depth = "line_id,seq_no,z_measured,x,y\n"
    a, b = p.root_dir/"old.csv", p.root_dir/"new.csv"
    a.write_text(head_depth + ("" if case_item == "no-measured" else first) + second, encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet")
    if not case_item.startswith("missing_layer"):
        p.surface.write_grid(p.path_of.work_dem, np.where((x == -200) & (y == 250), np.nan, p.surface.z))
    with monkeypatch.context() as old:
        # The previous release still wrote output after a failed elevation check.
        old.setattr(t, "stake_dem_coverage", lambda *_: {})
        assert run_it(p, *args, "--field", a) == 2
    p.surface.write_grid(p.path_of.work_dem)
    sheet = p.path_of.report_dir/"04-stakeout.json"
    for path_of in (p.path_of.status, sheet):
        info = json.loads(path_of.read_text(encoding="utf-8"))
        row_line = info if path_of == sheet else info["steps"]["04-stakeout"]
        for title in ("field_sha256", "plan_coords_match", "stakeout_sha256"):
            row_line["summary"].pop(title)
        if case_item == "missing_layer-manifest-without":
            row_line.pop("input_sha256", None)
        k.write_json(path_of, info)
    if case_item.startswith("missing_layer"):
        p.path_of.stakeout.rename(p.root_dir/"set_aside.gpkg")
    else:
        old = json.loads(sheet.read_text(encoding="utf-8"))["field"]
        assert old["evaluated_count"] == 1 and old["metrics_count"] == (1 if case_item == "no-measured" else 2)
        if case_item == "vanished":
            a.unlink()
        new = {"complete": first.replace("134", "100"), "other-stake": third}.get(case_item, "")
        b.write_text(head_depth + new + second, encoding="utf-8")
        args += ("--field", b)
    if case_item in ("complete", "no-measured"):
        assert run_it(p, *args) == 0
        return
    files_list = [p.path_of.status, sheet, p.path_of.stakeout_csv] + ([p.path_of.stakeout] if p.path_of.stakeout.exists() else [])
    before = [f.read_bytes() for f in files_list]
    assert run_it(p, *args) == 1
    assert [f.read_bytes() for f in files_list] == before
    if case_item == "vanished":
        assert "cannot be verified" in capsys.readouterr().err


@pytest.mark.parametrize("partial_sheet", [False, True])
def test_carried_over_field_sheet_with_stakes_without_dem(project, monkeypatch, partial_sheet):
    import stake_out as t

    p = b_project(project, cell=10)
    x, y = local_grid(p)
    # Both the measured stake 1 and the unmeasured stake 3 lacked a DEM value.
    p.surface.write_grid(p.path_of.work_dem, np.where(((x == -200) | (x == -160)) & (y == 250), np.nan, p.surface.z))
    a, b = p.root_dir / "old.csv", p.root_dir / "new.csv"
    head_depth = "line_id,seq_no,z_measured,x,y\n"
    second = "KV1,2,100,649820,250250\n"
    a.write_text(head_depth + "KV1,1,100,649800,250250\n" + second, encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    with monkeypatch.context() as old:
        old.setattr(t, "stake_dem_coverage", lambda *_: {})
        assert run_it(p, *args, a) == 2
    p.surface.write_grid(p.path_of.work_dem)
    a.rename(b)
    if partial_sheet:
        b.write_text(head_depth + second, encoding="utf-8")
    previous = k.stakeout_fingerprint(p.path_of)
    assert run_it(p, *args, b) == (1 if partial_sheet else 0)
    if partial_sheet:
        assert k.stakeout_fingerprint(p.path_of) == previous


@pytest.mark.parametrize("case_item", [
    "remove_it", "exchange", "exchange-new", "manifest", "overwrite", "rename", "complete",
    "layer_name", "partial_sheet", "deviation_m", "flag", "z_dem_m", "place",
])
def test_old_sheet_keys(project, case_item, capsys):
    """The keys of the oldest layer, which has no fingerprint, are not enough on their own."""
    import pyogrio
    from project_status import check

    p = b_project(project, cell=10)
    sheet = p.root_dir/"04-stakeout.csv"
    head_depth = "line_id,seq_no,z_measured,x,y\n"
    first = "KV1,1,100,649800,250250\n"
    other = "KV1,2,100,649820,250250\n"
    sheet.write_text(head_depth+first+other, encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    assert run_it(p, *args, sheet) == 0
    report = p.path_of.report_dir/"04-stakeout.json"
    for path_of in (p.path_of.status, report):
        info = json.loads(path_of.read_text(encoding="utf-8"))
        row_line = info if path_of == report else info["steps"]["04-stakeout"]
        for title in ("field_sha256", "plan_coords_match", "stakeout_sha256"):
            row_line["summary"].pop(title)
        if case_item == "manifest" and path_of == p.path_of.status:
            row_line["input_sha256"].pop(str(sheet))
        k.write_json(path_of, info)

    new = p.root_dir/"new.csv"
    if case_item == "rename":
        sheet.rename(new)
        assert run_it(p, *args, new) == 0
        return
    if case_item == "complete":
        assert not check(p.cfg)[-1]["stale"]
        new.write_text((head_depth+first+other).replace(",100,", ",100.1,"), encoding="utf-8")
        assert run_it(p, *args, new) == 0
        return
    if case_item == "layer_name":
        copy_of = p.root_dir / "copy_of.gpkg"
        for title in k.gpkg_layers(p.path_of.stakeout):
            if title != "field_deviations":
                pyogrio.write_dataframe(k.read_gpkg(p.path_of.stakeout, title), copy_of, layer=title)
        copy_of.replace(p.path_of.stakeout)
        other = ""
    elif case_item == "partial_sheet":
        other = ""
    elif case_item in ("deviation_m", "flag", "z_dem_m", "place"):
        for title in ("stake_points", "field_deviations"):
            df = k.read_gpkg(p.path_of.stakeout, title)
            if case_item == "place":
                df.at[0, "geometry"] = df.geometry.translate(xoff=1)[0]
            elif case_item in df:
                df.at[0, case_item] = 1
            else:
                continue
            pyogrio.write_dataframe(df, p.path_of.stakeout, layer=title)
    elif case_item != "manifest":
        title = "field_deviations"
        df = pyogrio.read_dataframe(p.path_of.stakeout, layer=title)
        if case_item.startswith("exchange"):
            point_item = pyogrio.read_dataframe(p.path_of.stakeout, layer="stake_points")
            df.loc[1, "seq_no"] = 3
            df.loc[1, "geometry"] = point_item[point_item.seq_no == 3].geometry.iloc[0]
            if case_item == "exchange":
                other = "KV1,3,100,649840,250250\n"
            else:
                other += "KV1,3,100,649840,250250\n"
        else:
            df = df.iloc[:1]
            other = ""
        pyogrio.write_dataframe(df, p.path_of.stakeout, layer=title)
    if case_item == "overwrite":
        new = sheet
    new.write_text(head_depth+first+other, encoding="utf-8")
    old = check(p.cfg)[-1]
    files_list = (p.path_of.stakeout, p.path_of.stakeout_csv, report, p.path_of.status, new)
    before = [n.read_bytes() for n in files_list]
    assert run_it(p, *args, new) == 1
    assert [n.read_bytes() for n in files_list] == before
    assert old["stale"] == (case_item != "partial_sheet")
    reason = {"layer_name": "earlier field measurement layer is missing", "partial_sheet": "previously measured stakes",
          "deviation_m": "elevation differs", "z_dem_m": "elevation differs",
          "flag": "flag differs", "place": "location differs"}.get(case_item)
    if reason:
        assert reason in capsys.readouterr().err
