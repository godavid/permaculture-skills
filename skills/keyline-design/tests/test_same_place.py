"""Independent checks of the place given on the raw sheet and of the project CRS."""
import csv
import json

import pyogrio
import pytest
from shapely.geometry import LineString, box

import common as k
from project_status import check
from conftest import write_blocks, run_it, write_workable_area, write_config, write_layer, write_rows
from test_conditions import _measure, _plan
from test_stake_out import b_project


@pytest.mark.parametrize("step,type_name", [
    ("02-landform", "boundary"),
    ("03-keypoints", "layer_name"),
    ("04-guidelines", "file_path"),
    ("05-block-curved", "layer_name"),
    ("05-block-straight", "layer_name"),
    ("05-bundles", "layer_name"),
    ("06-pattern", "file_path"),
    ("07-measure", "layer_name"),
])
def test_unchanged_points_in_another_crs(project, step, type_name):
    p = project("b", cell=10)
    if type_name == "boundary":
        file_path, title = p.path_of.boundary, "boundary"
        input_files = [p.path_of.work_dem, p.path_of.slope_raster, file_path]
    elif step == "07-measure":
        write_rows(p, [LineString([(-200, 300), (200, 300)])], mode="straight")
        file_path, title = p.path_of.pattern, "rows"
        input_files = [f"{file_path}|{title}"]
    else:
        write_workable_area(p)
        file_path, title = p.path_of.landform, "workable_area"
        input_files = [file_path if type_name == "file_path" else f"{file_path}|{title}"]
    k.update_status(p.cfg, step, 0, input_files, [], [], [], {})
    assert not check(p.cfg)[0]["stale"]
    mark = k.file_hash(input_files[-1])
    df = k.read_gpkg(file_path, title).set_crs("EPSG:3857", allow_override=True)
    pyogrio.write_dataframe(df, file_path, layer=title)
    assert mark and mark == k.file_hash(input_files[-1])
    assert k.layer_crs_error(p.cfg, file_path, title)
    row_line = check(p.cfg)[0]
    assert row_line["stale"] and any("CRS" in h and title in h for h in row_line["reasons"])


@pytest.mark.parametrize("title", ["data/source.gpkg", "data/source.gpkg|boundary"])
def test_original_crs_of_a_reprojected_boundary(project, title):
    p = project("b", decisions={"dem_accepted": True})
    source = "data/source.gpkg"
    df = k.read_gpkg(p.path_of.boundary, "boundary").to_crs("EPSG:4326")
    pyogrio.write_dataframe(df, source, layer="boundary")
    write_config(p, {"project.boundary": "data/new.gpkg|boundary"})
    assert run_it(p, "prepare_terrain", "--boundary-source", title) == 0
    assert not check(p.cfg)[0]["stale"]
    mark = k.file_hash(title)
    pyogrio.write_dataframe(df.set_crs(p.crs, allow_override=True), source, layer="boundary")
    assert k.file_hash(title) == mark
    assert any("boundary source" in h and "4326" in h for h in check(p.cfg)[0]["reasons"])


def test_crs_of_a_finalized_measurement(project):
    p = _plan(project)
    write_layer(p, "pattern", "headlands", [box(190, 210, 212, 220)], id="F1")
    write_layer(p, "pattern", "mode_comparison", 1, block_id="A")
    k.update_status(p.cfg, "07-measure", 0, [p.path_of.pattern], [], [], [], {})
    _measure(p)
    df = k.read_gpkg(p.path_of.pattern, "headlands").set_crs("EPSG:3857", allow_override=True)
    pyogrio.write_dataframe(df, p.path_of.pattern, layer="headlands")
    assert run_it(p, "project_status") == 2
    assert not any(s.get("finalized_metrics") for s in check(p.cfg))


def _old_release(p, step):
    """The early program kept the fingerprints of the inputs."""
    report = p.path_of.report_dir/(step+".json")
    for path_of in (p.path_of.status, report):
        info = json.loads(path_of.read_bytes())
        row_line = info if path_of == report else info["steps"][step]
        for title in ("field_sha256", "plan_coords_match", "stakeout_sha256",
                    "input_manifest_sha256", "three_column_field_sheet", "adopted_04_field_sha256"):
            row_line["summary"].pop(title, None)
        if path_of == report and row_line["field"]:
            row_line["field"].pop("plan_coords_match", None)
        k.write_json(path_of, info)
    assert not check(p.cfg)[-1]["stale"]
    return report


@pytest.mark.parametrize("complete", [False, True])
@pytest.mark.parametrize("offset", [0, 1])
@pytest.mark.parametrize("xy", [True, False])
def test_old_sheet_with_points_moving_together(project, complete, offset, xy):
    # The horizontal line was supplied independently, with the same stake counts.
    p = b_project(project, cell=10, valley_x=230.)
    if complete:
        write_blocks(p, [box(-230, 10, 230, 490)], mode="straight", direction_deg=0.)
        write_rows(p, [LineString([(-200, 300), (200, 300)])], mode="straight")
    first, new = p.root_dir/"old.csv", p.root_dir/"new.csv"
    head_depth = "line_id,seq_no,z_measured,x,y\n"
    first.write_text(head_depth+"KV1,1,100,649800,250250\n" if xy else
                    "line_id,seq_no,z_measured\nKV1,1,100\n", encoding="utf-8")
    args = ("stake_out", "--quiet", *([] if complete else ["--guidelines"]), "--field")
    assert run_it(p, *args, first) == 0
    report = _old_release(p, "09-stakeout" if complete else "04-stakeout")
    if offset:
        for file_path, title in ((p.path_of.guidelines, "start_lines"),
                          (p.path_of.stakeout, "stake_points"), (p.path_of.stakeout, "field_deviations")):
            df = k.read_gpkg(file_path, title)
            t = df["id" if title == "start_lines" else "line_id"] == "KV1"
            df.loc[t, "geometry"] = df[t].geometry.translate(xoff=offset)
            if title == "stake_points":
                df.loc[t, "x"] += offset
            pyogrio.write_dataframe(df, file_path, layer=title)
        # The field instrument's table was carried over from the other release too.
        with p.path_of.stakeout_csv.open(newline="", encoding="utf-8") as f:
            rows = list(csv.reader(f))
        for row_line in rows[1:]:
            if row_line[0] == "KV1":
                row_line[2] = f"{float(row_line[2])+offset:.3f}"
        with p.path_of.stakeout_csv.open("w", newline="", encoding="utf-8") as f:
            csv.writer(f, lineterminator="\n").writerows(rows)
        assert check(p.cfg)[-1]["stale"]
    new.write_text(head_depth+f"KV1,1,100.1,{649800+offset},250250\n", encoding="utf-8")
    files_list = [first, new, p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.status, report]
    original = [f.read_bytes() for f in files_list]
    assert run_it(p, *args, new) == (1 if offset else 0)
    if offset:
        assert [f.read_bytes() for f in files_list] == original


@pytest.mark.parametrize("spacing", [16., 20.])
def test_old_release_with_another_stake_spacing(project, spacing):
    p = b_project(project, cell=10, valley_x=230.)
    first, new = p.root_dir/"first.csv", p.root_dir/"new.csv"
    first.write_text("line_id,seq_no,z_measured\nKV1,2,100\n", encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    assert run_it(p, *args, first) == 0
    report = _old_release(p, "04-stakeout")
    # The same 400 m line in two releases, with 21 and 26 stakes.
    old = {f: f.read_bytes() for f in (p.path_of.status, report)}
    files_list = [*old, p.path_of.stakeout, p.path_of.stakeout_csv]
    for f in files_list:
        f.rename(f.with_suffix(".saved"+f.suffix))
    write_config(p, {"stakeout.stake_spacing_m": 16.})
    assert run_it(p, *args, first) == 0
    for f, content in old.items():
        f.write_bytes(content)
    write_config(p, {"stakeout.stake_spacing_m": spacing})
    new.write_text(f"line_id,seq_no,z_measured,x,y\nKV1,2,100.1,{649800+spacing},250250\n", encoding="utf-8")
    original = [f.read_bytes() for f in files_list]
    assert check(p.cfg)[-1]["stale"]
    assert run_it(p, *args, new) == 1
    assert [f.read_bytes() for f in files_list] == original


@pytest.mark.parametrize("header", [" X , Y ", "GRID_X,GRID_Y"])
def test_fixing_old_wrong_columns_at_verified_place(project, header):
    p = b_project(project, cell=10)
    first, new = p.root_dir/"old.csv", p.root_dir/"new.csv"
    base = "line_id,seq_no,z_measured"
    first.write_text(base+"\nKV1,2,100\n", encoding="utf-8")
    args = ("stake_out", "--guidelines", "--quiet", "--field")
    assert run_it(p, *args, first) == 0
    _old_release(p, "04-stakeout")
    # The reader of that time skipped the wrong columns and identified the whole sheet.
    first.write_text(base+f",{header}\nKV1,2,100,0,0\n", encoding="utf-8")
    info = k.read_status(p.cfg)
    info["steps"]["04-stakeout"]["input_sha256"][str(first)] = k.file_hash(first)
    k.write_json(p.path_of.status, info)
    assert check(p.cfg)[-1]["stale"]
    new.write_text(base+",x,y\nKV1,2,100.1,649820,250250\n", encoding="utf-8")
    assert run_it(p, *args, new) == 0
    assert not check(p.cfg)[-1]["stale"]


@pytest.mark.parametrize("change_delta", [None, "x", "z_plan_m"])
def test_old_stake_table_before_field_measurement(project, change_delta):
    p = b_project(project, cell=10)
    args = ("stake_out", "--guidelines", "--quiet")
    assert run_it(p, *args) == 0
    report = _old_release(p, "04-stakeout")
    if change_delta is None:
        assert run_it(p, *args) == 0
        return
    with p.path_of.stakeout_csv.open(newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    i = rows[0].index(change_delta)
    rows[2][i] = f"{float(rows[2][i])+0.1:.3f}"
    with p.path_of.stakeout_csv.open("w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)
    files_list = [p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.status, report]
    original = [f.read_bytes() for f in files_list]
    assert check(p.cfg)[-1]["stale"]
    assert run_it(p, *args) == 1
    assert [f.read_bytes() for f in files_list] == original
