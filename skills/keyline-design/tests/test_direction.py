"""Polyline branches, identity of issued stakes and the source of the skew."""
import json

import numpy as np
import pytest
from shapely.geometry import LineString, box

import check_stake_spans as spacing
import stake_out as kit
import common as k
from conftest import write_blocks, run_it, write_guidelines, write_config, write_rows, toml_text, write_valley_distance, write_valley_lines
from test_stake_out import CONTOUR_LINE, b_project, stakes, field_csv

CORNER = LineString([(-60, 120), (-50, 120), (-50, 130)])


def _plan(project, g=CORNER, deg=37., mode="polyline"):
    p = b_project(project, cell=10)
    write_blocks(p, [box(-100, 60, -10, 180)], mode="straight", direction_deg=deg)
    write_rows(p, [g], mode=mode)
    return p


def _polyline_stakes(p):
    return stakes(p).query("line_id == 'A-t-0'")


def _saved_stakeout(p):
    return {f: f.read_bytes() for f in (p.path_of.status, p.path_of.stakeout, p.path_of.stakeout_csv,
                                         *p.path_of.report_dir.glob("*-stakeout.json"))}


@pytest.mark.parametrize("reversed,azimuth,angle", [(False, [90, 0], [0, 90]), (True, [180, 270], [90, 0])])
def test_corner_in_the_middle_of_a_single_gap(project, reversed, azimuth, angle, capsys):
    g = CORNER.reverse() if reversed else CORNER
    p = _plan(project, g)
    assert run_it(p, "stake_out") == 0
    points = _polyline_stakes(p)
    assert list(points.seq_no) == [1, 2, 3]
    assert [(r.x, r.y) for r in points.itertuples()] == list(k.level_geom(g).coords)
    sheet = json.loads((p.path_of.report_dir / "09-stakeout.json").read_text())
    row_line, = [v for v in sheet["lines"] if v["line_id"] == "A-t-0"]
    assert row_line["direction_deg"] is None and row_line["max_spacing_m"] == 10
    assert [s["direction_deg"] for s in row_line["segments"]] == angle
    assert [s["azimuth_deg"] for s in row_line["segments"]] == azimuth
    front_end, kink, finish_end = points.verification
    assert "kink point" in kink
    text_value = capsys.readouterr().out
    for i, deg in enumerate(azimuth, 1):
        direction = f"{i} → {i+1}: {deg}.0000°"
        assert direction in kink and direction in (front_end if i == 1 else finish_end) and direction in text_value
        assert direction not in (finish_end if i == 1 else front_end)
    branch = k.read_gpkg(p.path_of.stakeout, "baselines").sort_values("direction_deg")
    assert list(branch.direction_deg) == [0, 90] and list(branch.length_m) == [10, 10]
    assert all((r.geometry.bounds[0] == r.geometry.bounds[2]) == (r.direction_deg == 90)
               for r in branch.itertuples())
    assert sheet["summary"]["baseline_count"] == 1
    lines, _ = spacing.produce(p.cfg, p.path_of, True)
    assert lines["A-t-0"][1] == [0, 10, 20]
    # The field sheet keeps the same identifier and the same geometry.
    metrics = field_csv(p, .1)
    assert run_it(p, "stake_out", "--field", metrics) == 0
    m = k.read_gpkg(p.path_of.stakeout, "field_deviations").query("line_id == 'A-t-0'")
    assert dict(zip(m.seq_no, m.geometry)) == dict(zip(points.seq_no, points.geometry))


def test_kink_near_and_at_the_same_stake(project):
    g = LineString([(-85, 100), (-75, 100), (-65, 100), (-65, 100), (-65, 120.1), (-45.1, 120.1)])
    p = _plan(project, g, deg=np.nan)
    write_valley_lines(p, [LineString([(-75, 90), (-55, 110)])])
    assert run_it(p, "stake_out") == 0
    t = _polyline_stakes(p)
    # At 20 m a kink, a crossing and a regular spacing point coincide.
    # At 40.1 m the real kink is 10 cm from the 40 m spacing point.
    assert list(t.seq_no) == [1, 2, 3, 4, 5]
    assert list(t.type_name) == ["end", "valley", "spacing", "spacing", "end"]
    assert list(t.verification.str.contains("kink point")) == [False, True, False, True, False]
    lines, _ = spacing.produce(p.cfg, p.path_of, True)
    assert lines["A-t-0"][1] == pytest.approx([0, 20, 40, 40.1, 60])
    assert len(k.read_gpkg(p.path_of.stakeout, "baselines")) == 3


@pytest.mark.parametrize("mode,deg", [("polyline", 0.), ("straight", np.nan)])
def test_single_branch_geometric_direction(project, mode, deg):
    p = _plan(project, LineString([(-50, 100), (-40, 110), (-30, 120)]), deg, mode)
    assert run_it(p, "stake_out") == 0
    assert list(k.read_gpkg(p.path_of.stakeout, "baselines").direction_deg) == [45.]


@pytest.mark.parametrize("measured", [False, True])
def test_old_sequence_number_must_not_move_to_a_new_place_at_a_kink(project, monkeypatch, measured):
    p = _plan(project)
    with monkeypatch.context() as m:
        # Before, only the two end points got a stake.
        m.setattr(kit, "base_breaks", lambda g: [], raising=False)
        assert run_it(p, "stake_out") == 0
        assert list(_polyline_stakes(p).seq_no) == [1, 2]
        args = ["--field", field_csv(p, .1)] if measured else []
        if measured:
            assert run_it(p, "stake_out", *args) == 0
    before = _saved_stakeout(p)
    old = k.read_status(p.cfg)["steps"]["09-stakeout"]
    assert kit.manifest_error(p.cfg, p.path_of, "09-stakeout", old)
    lines, _ = spacing.produce(p.cfg, p.path_of, True)
    assert lines["A-t-0"][1] == [0, 20]
    assert run_it(p, "stake_out", *args) == 1
    assert _saved_stakeout(p) == before


def test_old_three_column_sheet_at_first_issue(project):
    p = _plan(project)
    sheet = p.root_dir / "sheet.csv"
    sheet.write_text("line_id,seq_no,z_measured\nA-t-0,2,100\n")
    assert run_it(p, "stake_out", "--field", sheet) == 1
    assert not p.path_of.stakeout.exists() and not p.path_of.stakeout_csv.exists()
    sheet.write_text("line_id,seq_no,z_measured,x,y\nA-t-0,2,100,649950,250120\n")
    assert run_it(p, "stake_out", "--field", sheet) == 0


@pytest.mark.parametrize("skew", [-.5, float("nan"), None, "bad", "0.5"])
def test_config_does_not_replace_bad_line_data(project, skew, capsys):
    p = b_project(project, cell=10)
    write_config(p, {"guidelines.skew_pct": .5})
    write_guidelines(p, [CONTOUR_LINE], skew_pct=.5, anchor_x=650000., anchor_y=250250.)
    write_valley_distance(p, lambda x, y: np.abs(x))
    assert run_it(p, "stake_out", "--guidelines") == 0
    before = _saved_stakeout(p)
    g = k.read_gpkg(p.path_of.guidelines, "start_lines")
    if skew is None:
        del g["skew_pct"]
    else:
        g["skew_pct"] = skew
    g.to_file(p.path_of.guidelines, layer="start_lines", driver="GPKG")
    assert run_it(p, "stake_out", "--guidelines") == 1
    assert "skew_pct" in capsys.readouterr().err
    assert _saved_stakeout(p) == before


def test_negative_config_stops_producers_and_issue(project, capsys):
    p = b_project(project, cell=10)
    p.cfg["guidelines"]["skew_pct"]["value"] = -.1
    p.config.write_text(toml_text(p.cfg))
    for title in ("draw_guidelines", "draw_bundles", "stake_out"):
        assert run_it(p, title) == 1
        assert "guidelines.skew_pct" in capsys.readouterr().err
    assert not p.path_of.stakeout.exists() and not p.path_of.pattern.exists()


def test_the_own_zero_of_a_line_stays(project):
    p = b_project(project, cell=10)
    write_config(p, {"guidelines.skew_pct": 1.})
    write_guidelines(p, [CONTOUR_LINE], type_name="below_ridge", skew_pct=0., z_m=100.)
    assert run_it(p, "stake_out", "--guidelines") == 0
    assert set(stakes(p).z_plan_m) == {100.}


def test_no_two_stakes_at_the_same_place(project):
    p = b_project(project, cell=10)
    v = {"line_id": "P", "kind": "guidelines", "skew": 0., "z_m": 100.,
         "geom": k.level_geom(LineString([(0, 100), (20, 100), (0, 100.0004)]))}
    with pytest.raises(SystemExit) as error:
        kit.line_stakes_of(v, 20, p.surface, None, [], [])
    assert error.value.code == 1
