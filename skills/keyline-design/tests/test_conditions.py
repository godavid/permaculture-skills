"""The changing inputs of the stakeout when stakes are issued and in the kept step 04."""
import json

import numpy as np
import pytest
from shapely.geometry import LineString, box

import project_status as a
import stake_out as t
import common as k
from conftest import (write_blocks, run_it, write_ridge_lines, write_guidelines, write_layer, write_rows,
                      write_valley_distance, write_valley_lines)
from test_project_status import _saved_stakeout
from test_stake_out import CONTOUR_LINE, write_coverage, write_guide_line


def _add_rip(p):
    write_layer(p, "pattern", "rips", [LineString([(-180, 200), (-80, 200)])],
             id="S1", row_id="A-k-0", block_id="A", k=0, length_m=100.)


def _plan(project, *, coincides=False, skew=.5):
    p = project("b", cell=10., config={"bundle.separate_tree_row_and_rip": not coincides,
                                        "guidelines.skew_pct": .5})
    write_guidelines(p, [CONTOUR_LINE], skew_pct=skew, anchor_x=650000., anchor_y=250250.,
                type_name="keyline" if skew else "below_ridge")
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    write_blocks(p, [box(-200, 180, 200, 260)], mode="bundle")
    write_rows(p, [CONTOUR_LINE if coincides else LineString([(-180, 200), (180, 200)])], mode="bundle")
    if not coincides:
        write_valley_distance(p, lambda x, y: np.abs(x))
        write_guide_line(p, 95.5)
        _add_rip(p)
    write_coverage(p, np.full_like(p.surface.z, 4))
    for step in ("02-landform", "03-keypoints", "04-guidelines", "05-bundles", "07-measure"):
        k.update_status(p.cfg, step, 0, [p.path_of.work_dem], [], [], [], {})
    return p


def _measure(p):
    sheet = p.root_dir / "sheet.csv"
    args = ("stake_out", "--field", sheet, "--quiet")
    for switches, z in ((["--guidelines"], 100), ([], 100.1)):
        sheet.write_text(f"line_id,seq_no,z_measured,x,y\nKV1,1,{z},649800,250250\n", encoding="utf-8")
        assert run_it(p, *args, *switches) == 0
    assert run_it(p, "project_status", "--quiet") == 0
    assert any(s.get("finalized_metrics") for s in a.check(p.cfg))
    return args


@pytest.mark.parametrize("old", [False, True])
@pytest.mark.parametrize("step, inputs", [
    ("04-stakeout", "coverage_raster"), ("04-stakeout", "valley_distance_raster"), ("04-stakeout", "ridge_lines"),
    ("09-stakeout", "coverage_raster"), ("09-stakeout", "valley_distance_raster"),
    ("09-stakeout", "guideline_lines"), ("09-stakeout", "rips")])
def test_missing_manifest_entry_stops_adoption(project, step, inputs, old):
    p = _plan(project)
    args = _measure(p)
    info = k.read_status(p.cfg)
    row_line = info["steps"][step]
    if old:
        file_path = p.path_of.report_dir / (step + ".json")
        sheet = json.loads(file_path.read_text(encoding="utf-8"))
        for place in (row_line, sheet):
            place["summary"].pop("input_manifest_sha256")
        k.write_json(file_path, sheet)
        k.write_json(p.path_of.status, info)
        assert run_it(p, "project_status", "--quiet") == 0
    title = (str(getattr(p.path_of, inputs)) if inputs.endswith("_raster") else
           f"{p.path_of.landform if inputs == 'ridge_lines' else p.path_of.pattern}|{inputs}")
    del row_line["input_sha256"][title]
    k.write_json(p.path_of.status, info)
    before = _saved_stakeout(p)
    assert run_it(p, "project_status", "--quiet") == 2
    assert not any(s.get("finalized_metrics") for s in a.check(p.cfg))
    assert _saved_stakeout(p) == before
    if step == "04-stakeout":
        assert run_it(p, *args) == 1
        assert _saved_stakeout(p) == before
    else:
        # The step 09 manifest can be rebuilt from the current, intact inputs.
        assert run_it(p, *args) == 0
        assert run_it(p, "project_status", "--quiet") == 0


@pytest.mark.parametrize("status", [True, False])
def test_one_sided_fingerprint_removal(project, status):
    p = _plan(project)
    args = _measure(p)
    file_path = p.path_of.status if status else p.path_of.report_dir / "04-stakeout.json"
    info = json.loads(file_path.read_text(encoding="utf-8"))
    row_line = info["steps"]["04-stakeout"] if status else info
    del row_line["summary"]["input_manifest_sha256"]
    k.write_json(file_path, info)
    before = _saved_stakeout(p)
    assert run_it(p, "project_status", "--quiet") == 2
    assert run_it(p, *args) == 1 and _saved_stakeout(p) == before


def test_coinciding_bundle_needs_no_own_guideline(project):
    p = _plan(project, coincides=True, skew=0.)
    assert run_it(p, "stake_out") == 0
    assert run_it(p, "project_status") == 0
    # The guideline is level. The coinciding row is not staked twice.
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_guide_line(p, 95.5)
    _add_rip(p)
    assert run_it(p, "project_status") == 0
    # A previously missing ridge line can change the stake places, though.
    write_ridge_lines(p, [LineString([(93, 480), (93, 20)])])
    assert run_it(p, "project_status") == 2
    assert run_it(p, "stake_out") == 0
    assert run_it(p, "project_status") == 0


def test_only_the_bundle_needs_valley_distance(project):
    p = _plan(project, skew=0.)
    _measure(p)
    steps = k.read_status(p.cfg)["steps"]
    assert str(p.path_of.valley_distance_raster) not in steps["04-stakeout"]["input_sha256"]
    assert str(p.path_of.valley_distance_raster) in steps["09-stakeout"]["input_sha256"]
    write_valley_distance(p, lambda x, y: np.abs(x)+1)
    assert run_it(p, "project_status") == 2
    assert not any(s.get("finalized_metrics") for s in a.check(p.cfg))


def test_guideline_swapped_while_reading(project, monkeypatch):
    p = _plan(project)
    args = _measure(p)
    before = _saved_stakeout(p)
    read_file = t.read_layer

    def exchange(cfg, path_of, title, **kw):
        layer_name = read_file(cfg, path_of, title, **kw)
        if title == "guideline_lines":
            write_guide_line(p, 94.)
        return layer_name

    monkeypatch.setattr(t, "read_layer", exchange)
    assert run_it(p, *args) == 1
    assert _saved_stakeout(p) == before


def test_vanished_ridge_rewritten_to_null_in_manifest(project):
    p = _plan(project)
    # The layer does not cross the lines. The stake counts cannot prove that it existed.
    write_ridge_lines(p, [LineString([(210, 480), (210, 20)])])
    args = _measure(p)
    p.path_of.landform.rename(p.root_dir / "earlier_one.gpkg")
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    info = k.read_status(p.cfg)
    for step in ("04-stakeout", "09-stakeout"):
        info["steps"][step]["input_sha256"][f"{p.path_of.landform}|ridge_lines"] = None
    k.write_json(p.path_of.status, info)
    before = _saved_stakeout(p)
    assert run_it(p, "project_status") == 2
    assert run_it(p, *args) == 1 and _saved_stakeout(p) == before


@pytest.mark.parametrize("exchange", [None, "04-other"])
def test_stakeout_does_not_replace_the_guideline_step(project, exchange, capsys):
    p = _plan(project)
    _measure(p)
    info = k.read_status(p.cfg)
    row_line = info["steps"].pop("04-guidelines")
    if exchange:
        info["steps"][exchange] = row_line
    k.write_json(p.path_of.status, info)
    before = _saved_stakeout(p)
    capsys.readouterr()
    assert run_it(p, "project_status") == 2
    assert "Required steps not run yet: 04" in capsys.readouterr().out
    assert not any(s.get("finalized_metrics") for s in a.check(p.cfg))
    assert _saved_stakeout(p) == before


def test_lost_entry_of_an_existing_04_report(project):
    p = _plan(project)
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert run_it(p, "stake_out") == 0
    assert run_it(p, "project_status") == 0
    info = k.read_status(p.cfg)
    del info["steps"]["04-stakeout"]
    k.write_json(p.path_of.status, info)
    before = _saved_stakeout(p)
    assert run_it(p, "project_status") == 2
    assert run_it(p, "stake_out") == 1 and _saved_stakeout(p) == before
