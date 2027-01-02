"""The absolute valley distance at the anchor is generally not zero."""
import json

import numpy as np
import pytest
from shapely.geometry import LineString, box

import stake_out as kit
import common as k
from conftest import write_blocks, run_it, write_guidelines, write_config, write_rows, write_valley_distance
from test_stake_out import CONTOUR_LINE, b_project, stakes, write_guide_line


def anchor_project(project, x, type_name="keyline", z=100.):
    p = b_project(project, cell=10)
    write_config(p, {"guidelines.skew_pct": 1., "bundle.straightness_m": 0.})
    field_names = {} if x is None else dict(anchor_x=650000.+x, anchor_y=250250.)
    write_guidelines(p, [CONTOUR_LINE], type_name=type_name, skew_pct=1., z_m=z, **field_names)
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_blocks(p, [box(-200, 180, 200, 240)], mode="bundle")
    write_rows(p, [LineString([(-180, 200), (180, 200)])], mode="bundle", k=[0])
    write_guide_line(p, 95.5)
    return p


@pytest.mark.parametrize("x", [0., -37.72, 37.72, 80.])
@pytest.mark.parametrize("type_name", ["keyline", "guideline"])
def test_step_04_then_09(project, x, type_name):
    p = anchor_project(project, x, type_name)
    for step, switches in [("04-stakeout", ["--guidelines"]), ("09-stakeout", [])]:
        assert run_it(p, "stake_out", *switches) == 0
        a = stakes(p)
        h = a[a.line_id=="KV1"]
        assert len(h) == 21
        expected = 100.+.01*(abs(x)-np.abs(h.x-650000))
        np.testing.assert_allclose(h.z_plan_m, expected, atol=.000051, rtol=0)
        st = k.read_status(p.cfg)["steps"][step]
        assert st["summary"]["anchor_member_m"] == {"KV1": round(abs(x)/100, 4)}
        assert kit.manifest_error(p.cfg, p.path_of, step, st) is None
        if not switches:
            # The bundle already gave the guide level on the skewed surface.
            h = a[a.line_id=="A-k-0"]
            assert len(h) == 19
            np.testing.assert_allclose(h.z_plan_m, 95.5-.01*np.abs(h.x-650000), atol=.000051, rtol=0)
        before = k.stakeout_fingerprint(p.path_of)
        assert run_it(p, "stake_out", *switches) == 0
        assert before == k.stakeout_fingerprint(p.path_of)


@pytest.mark.parametrize("x,z", [(None, 100.), (np.nan, 100.), (10000., 100.), (10., 100.2)])
def test_bad_anchor(project, x, z, capsys):
    p = anchor_project(project, x, z=z)
    assert run_it(p, "stake_out", "--guidelines") == 1
    assert "anchor" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


@pytest.mark.parametrize("faulty", ["empty_value", "negative", "shifted"])
def test_bad_valley_distance(project, faulty, capsys):
    p = anchor_project(project, 50.)
    if faulty == "shifted":
        import rasterio
        with rasterio.open(p.path_of.valley_distance_raster, "r+") as raster:
            raster.transform = raster.transform @ rasterio.Affine.translation(1,0)
    elif faulty == "negative":
        with pytest.raises(ValueError, match="negative"):
            write_valley_distance(p, lambda x,y: np.where(x==50., -1., np.abs(x)))
    else:
        write_valley_distance(p, lambda x,y: np.where(x==50., np.nan, np.abs(x)))
    assert run_it(p, "stake_out") == 1
    assert "valley distance" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


@pytest.mark.parametrize("complete", [True, False])
@pytest.mark.parametrize("faulty", [None, {"KV1":0.01}, {"others":0.8}])
def test_old_output_is_not_overwritten(project, complete, faulty):
    p = anchor_project(project, 80.)
    args = [] if complete else ["--guidelines"]
    step = "09-stakeout" if complete else "04-stakeout"
    assert run_it(p, "stake_out", *args) == 0
    sheet = p.path_of.report_dir/(step+".json")
    for f in (p.path_of.status, sheet):
        a = json.loads(f.read_bytes())
        summary_data = (a["steps"][step] if f==p.path_of.status else a)["summary"]
        if faulty is None:
            summary_data.pop("anchor_member_m", None)
        else:
            summary_data["anchor_member_m"] = faulty
        k.write_json(f, a)
    old = k.read_status(p.cfg)["steps"][step]
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.status, sheet]
    saved = [f.read_bytes() for f in files_list]
    assert "anchor" in (kit.manifest_error(p.cfg, p.path_of, step, old) or "")
    assert run_it(p, "stake_out", *args) == 1
    if not complete:
        assert run_it(p, "stake_out") == 1
    assert [f.read_bytes() for f in files_list] == saved


def guide_project(project, percent, *, weak=False):
    from shapely.geometry import Point
    from conftest import (write_workable_area, write_ridge_lines, local_grid, write_keypoints, write_layer,
                          write_catchments, write_valley_lines)
    from test_draw_guidelines import VALLEYS
    from test_stake_out import write_coverage

    p = project("b", config={"guidelines.skew_pct": percent},
                decisions={"guide_points": ["GP1"], "guideline_directions": {"GL1":"down"}})
    write_valley_lines(p, [VALLEYS[0]])
    write_ridge_lines(p, [])
    write_catchments(p, [], [])
    write_workable_area(p)
    write_valley_distance(p, lambda x,y: np.abs(x))
    write_keypoints(p, [])
    write_layer(p, "keypoint", "guide_point_candidates", [Point(37.72,250)], id="GP1",
             method="lowest", z_m=100.)
    if weak:
        x, y = local_grid(p)
        error = (x==37) & (y==250)
        assert error.sum() == 1
        write_coverage(p, np.where(error, 2., 4.))
    assert run_it(p, "draw_guidelines", "--quiet") == 0
    return p


@pytest.mark.parametrize("percent", [1., .000049, .456749, .456751])
def test_real_step_04_result_at_higher_precision(project, percent):
    p = guide_project(project, percent)
    assert run_it(p, "stake_out", "--guidelines") == 0
    a = stakes(p)
    assert set(a.line_id) == {"GL1"} and len(a)>=25
    expected = 100.+percent*(37.72-np.abs(a.x-650000))/100.
    np.testing.assert_allclose(a.z_plan_m, expected, atol=.000051, rtol=0)
    st = k.read_status(p.cfg)["steps"]["04-stakeout"]
    assert str(p.path_of.valley_distance_raster) in st["input_sha256"]
    assert kit.manifest_error(p.cfg, p.path_of, "04-stakeout", st) is None


@pytest.mark.parametrize("percent", [0., 1.])
def test_weak_anchor_between_stakes(project, capsys, percent):
    p = guide_project(project, percent, weak=True)
    assert run_it(p, "stake_out", "--guidelines") == 2
    assert "anchor" in capsys.readouterr().out
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


@pytest.mark.parametrize("complete", [True, False])
@pytest.mark.parametrize("mode", ["same_product", "new_guidelines", "other_skew", "report", "type_name"])
def test_change_conflicting_with_earlier_run(project, complete, mode):
    p = anchor_project(project, 80.)
    args = [] if complete else ["--guidelines"]
    step = "09-stakeout" if complete else "04-stakeout"
    assert run_it(p, "stake_out", *args) == 0
    sheet = p.path_of.report_dir/(step+".json")
    if mode == "report":
        a = json.loads(sheet.read_bytes())
        del a["summary"]["anchor_member_m"]
        k.write_json(sheet, a)
    elif mode == "type_name":
        a = k.read_gpkg(p.path_of.guidelines, "start_lines")
        del a["type_name"]
        a.to_file(p.path_of.guidelines, layer="start_lines", driver="GPKG")
    elif mode == "same_product":
        write_config(p, {"guidelines.skew_pct": .5})
        write_guidelines(p, [CONTOUR_LINE], skew_pct=.5, z_m=100., anchor_x=650160., anchor_y=250250.)
    else:
        write_config(p, {"guidelines.skew_pct": 0.})
        if mode == "new_guidelines":
            write_guidelines(p, [CONTOUR_LINE])
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.status, sheet]
    saved = [f.read_bytes() for f in files_list]
    assert run_it(p, "stake_out", *args) == 1
    assert [f.read_bytes() for f in files_list] == saved


@pytest.mark.parametrize("title", ["04-guidelines", "05-bundles"])
@pytest.mark.parametrize("status", ["stopped", "error", "is_missing"])
def test_earlier_output_of_a_stopped_producer(project, title, status):
    p = anchor_project(project, 37.72)
    assert run_it(p, "stake_out") == 0
    original = k.stakeout_fingerprint(p.path_of)
    if status == "is_missing":
        k.write_json(p.path_of.report_dir/(title+".json"), {})
    else:
        k.update_status(p.cfg, title, status, [], [], [], [], {})
    st = k.read_status(p.cfg)["steps"]["09-stakeout"]
    assert kit.manifest_error(p.cfg, p.path_of, "09-stakeout", st) is not None
    assert run_it(p, "stake_out") == 1
    assert k.stakeout_fingerprint(p.path_of) == original


@pytest.mark.parametrize("error", ["deleted", "other_point", "open", "failed"])
def test_own_step_04_is_required_at_zero_skew_too(project, error):
    p = guide_project(project, 0.)
    if error in ("deleted", "other_point"):
        a = k.read_gpkg(p.path_of.guidelines, "start_lines")
        if error == "deleted":
            del a["anchor_x"], a["anchor_y"]
            a["z_m"] += .5
        else:
            # Replaced by another point at the same level of the plane.
            a["anchor_x"] += 80.
        a.to_file(p.path_of.guidelines, layer="start_lines", driver="GPKG")
    else:
        a = k.read_status(p.cfg)
        row_line = a["steps"]["04-guidelines"]
        if error == "open":
            row_line["open_decision"] = "guideline_directions"
        else:
            row_line["status"] = "failed"
        k.write_json(p.path_of.status, a)
    assert run_it(p, "stake_out", "--guidelines") == 1
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()


@pytest.mark.parametrize("faulty", [False, True])
def test_coordinate_rounding_at_ridge_point(project, faulty):
    p = b_project(project)
    # On plane b, 100.0000 written at 250.0006 m is possible
    # if the original y = 250.000551. A difference of 0.2 mm is already too much.
    write_guidelines(p, [CONTOUR_LINE], type_name="below_ridge", anchor_x=650000.,
                anchor_y=250250.0006, z_m=100.0002 if faulty else 100.)
    assert run_it(p, "stake_out", "--guidelines") == (1 if faulty else 0)


@pytest.mark.parametrize("complete", [False, True])
@pytest.mark.parametrize("target,unit", [("work_dem", "feet"), ("valley_distance_raster", "cm"),
                                        ("valley_distance_raster", "-"), ("valley_distance_raster", "Meters")])
def test_intermediate_raster_units(project, complete, target, unit):
    import rasterio

    p = anchor_project(project, 37.72)
    if unit == "-":
        with pytest.raises(ValueError, match="negative"):
            write_valley_distance(p, lambda x, y: np.where(x==10., -1000., np.abs(x)))
    else:
        with rasterio.open(getattr(p.path_of, target), "r+") as ds:
            ds.set_band_unit(1, unit)
    args = [] if complete else ["--guidelines"]
    good = unit == "Meters"
    assert run_it(p, "stake_out", *args) == (0 if good else 1)
    assert p.path_of.stakeout.exists() == p.path_of.stakeout_csv.exists() == good
