"""Where `project_status.py` continues: a "done, but a condition is not met" (code 2) step is not a
continuation point; stopped, faulty, stale and open-decision steps are."""
import numpy as np
import pytest
from shapely.geometry import LineString, box

import common as k
from conftest import run_it


def _staked_project(project, old=False):
    from conftest import write_blocks, write_rows
    from test_stake_out import b_project, write_coverage, CONTOUR_LINE
    from conftest import write_guidelines

    p = b_project(project, cell=10)
    write_guidelines(p, [CONTOUR_LINE], anchor_x=650000., anchor_y=250250.)
    if old:
        k.update_status(p.cfg, "01-prepare", 0, [p.path_of.source_dem, p.path_of.boundary], [], [],
                          [p.path_of.work_dem, p.path_of.slope_raster], {})
    else:
        write_coverage(p, np.full_like(p.surface.z, 4))
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 0
    write_blocks(p, [box(-230, 10, 230, 490)], mode="straight", direction_deg=0.)
    write_rows(p, [LineString([(-200, 300), (200, 300)])], mode="straight")
    assert run_it(p, "stake_out", "--quiet") == 0
    return p


def _set_status(p, codes, open=None):
    for step in ("02-landform", "03-keypoints", "04-guidelines", "05-block-straight",
                  "05-block-curved", "06-pattern", "07-measure"):
        k.update_status(p.cfg, step, codes.get(step, 0), [p.path_of.work_dem], ["dem.*"], [],
                          [p.path_of.work_dem], {}, (open or {}).get(step))


def _output_lines(capsys):
    return capsys.readouterr().out.splitlines()


def test_failed_step_is_not_a_continuation_point(project, capsys):
    p = _staked_project(project)
    # Both variants of step 05 have code 2. The stakeout history is intact.
    _set_status(p, {"05-block-straight": 2, "05-block-curved": 2})
    assert run_it(p, "project_status") == 2
    output = _output_lines(capsys)
    assert not any(s.startswith("Continue") for s in output)
    assert any("05-block-curved, 05-block-straight" in s for s in output)
    assert output[-1].startswith("Nothing to continue")


def test_open_decision_is_the_continuation_point(project, capsys):
    p = _staked_project(project)
    _set_status(p, {"05-block-straight": 2, "07-measure": 2}, {"07-measure": "deviations_accepted"})
    assert run_it(p, "project_status") == 2
    output = _output_lines(capsys)
    assert "Continue at step 07-measure." in output
    assert any(s.endswith("05-block-straight") for s in output if s.startswith("Done, but"))


def test_stopped_and_done(project, capsys):
    p = _staked_project(project)
    _set_status(p, {"03-keypoints": 3, "05-block-curved": 2})
    assert run_it(p, "project_status") == 2
    assert "Continue at step 03-keypoints." in _output_lines(capsys)
    _set_status(p, {})
    assert run_it(p, "project_status") == 0
    assert _output_lines(capsys)[-1] == "All required steps are done and up to date."


def _saved_stakeout(p):
    return [f.read_bytes() for f in (p.config, p.path_of.status, p.path_of.stakeout, p.path_of.stakeout_csv,
                                     p.path_of.report_dir/"04-stakeout.json", p.path_of.report_dir/"09-stakeout.json")]


def test_old_project_coverage_is_not_verified(project, capsys):
    from project_status import check

    p = _staked_project(project, old=True)
    _set_status(p, {})
    previous = _saved_stakeout(p)
    rows = check(p.cfg)
    assert not any(e["stale"] for e in rows)
    assert [e["step"] for e in rows if e["coverage_unchecked"]] == ["01-prepare", "09-stakeout"]
    capsys.readouterr()
    assert run_it(p, "project_status", "--quiet") == 2
    output = capsys.readouterr().out
    assert output.count("NOT VERIFIED") == 2
    assert "source coverage of the stakeout elevation samples is unchecked" in output and "up to date" not in output
    assert "preparation in a separate output folder" in output
    assert _saved_stakeout(p) == previous


@pytest.mark.parametrize("title", ["work_dem", "slope_raster"])
def test_old_preparation_listed_grid_was_removed(project, title, capsys):
    from project_status import check

    p = _staked_project(project, old=True)
    previous = _saved_stakeout(p)
    path_of = getattr(p.path_of, title)
    path_of.unlink()
    prepare, guidelines, complete = check(p.cfg)
    assert prepare["stale"] and any(path_of.name in reason and "missing" in reason for reason in prepare["reasons"])
    assert guidelines["stale"] and complete["stale"]
    assert run_it(p, "stake_out", "--quiet") == 1
    assert str(path_of) in capsys.readouterr().err
    assert _saved_stakeout(p) == previous


@pytest.mark.parametrize("title", ["work_dem", "slope_raster", "coverage_raster"])
def test_closed_working_grid_gets_a_new_external_mask(project, title):
    import rasterio
    from project_status import check
    from conftest import write_guidelines, write_valley_lines

    p = project("b", decisions={"dem_accepted": True})
    write_guidelines(p, [LineString([(-200, 250), (200, 250)])])
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    assert run_it(p, "prepare_terrain", "--quiet") == 0
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 0
    assert not any(e["stale"] for e in check(p.cfg))
    previous = k.stakeout_fingerprint(p.path_of), p.path_of.status.read_bytes()
    path_of = getattr(p.path_of, title)
    original = k.grid_fingerprint(p.path_of)
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"):
        with rasterio.open(path_of, "r+") as f:
            f.write_mask(np.zeros(f.shape, dtype=bool))
    assert k.grid_fingerprint(p.path_of) == original
    prepare, stakeout = check(p.cfg)
    assert prepare["stale"] and path_of.name in " ".join(prepare["reasons"])
    assert stakeout["stale"]
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 1
    assert (k.stakeout_fingerprint(p.path_of), p.path_of.status.read_bytes()) == previous
    path_of.with_name(path_of.name + ".msk").unlink()
    assert not any(e["stale"] for e in check(p.cfg))


@pytest.mark.parametrize("key_of", ["NODATA_VALUES", "NoData_Values"])
def test_raster_nodata_mark_holds_beside_an_internal_mask(project, key_of):
    import rasterio

    path_of = project("b", cell=10).path_of.work_dem
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"), rasterio.open(path_of, "r+") as ds:
        info = ds.read(1)
        info[1, :4] = [5, 6, 7, 8]
        ds.write(info, 1)
        ds.nodata = 6
        mask_arr = np.ones(ds.shape, bool)
        mask_arr[1, 2] = False
        ds.write_mask(mask_arr)
        ds.update_tags(**{key_of: "5"})
    expected = [np.nan, np.nan, np.nan, 8.]
    np.testing.assert_array_equal(k.Surface.open_raster(path_of).z[1, :4], expected)
    with rasterio.open(path_of) as ds:
        np.testing.assert_array_equal(k.valid_values(ds, ((1, 2), (0, 4)))[0], expected)


def test_companion_file_cannot_replace_the_raster_nodata_mark(project):
    import rasterio

    path_of = project("b", cell=10).path_of.work_dem
    with rasterio.Env(GDAL_PAM_ENABLED="YES", GDAL_DISABLE_READDIR_ON_OPEN="FALSE"):
        with rasterio.open(path_of, "r+") as ds:
            info = ds.read(1)
            info[1, :2] = [5, 6]
            ds.write(info, 1)
            ds.update_tags(NODATA_VALUES="5")
        original = k.file_hash(path_of)
        sidecar = path_of.with_name(path_of.name + ".aux.xml")
        sidecar.write_text('<PAMDataset><Metadata><MDI key="NoData_Values">6</MDI>'
                             '</Metadata></PAMDataset>', encoding="utf-8")
        assert k.file_hash(path_of) == original
        error = k.work_grid_error(path_of)
        assert error and "sidecar" in error
        with pytest.raises(ValueError, match="sidecar"):
            k.Surface.open_raster(path_of)
        sidecar.write_text('<PAMDataset><PAMRasterBand band="1"><Metadata>'
                             '<MDI key="STATISTICS_MINIMUM">6</MDI>'
                             '</Metadata></PAMRasterBand></PAMDataset>', encoding="utf-8")
        assert k.work_grid_error(path_of) is None
        np.testing.assert_array_equal(k.Surface.open_raster(path_of).z[1, :2], [np.nan, 6.])


@pytest.mark.parametrize("type_name, strips, mark", [
    ("float32", 1, "5 6"), ("float32", 1, "faulty"), ("float32", 1, "1_0"),
    ("float32", 1, "inf"), ("float32", 1, "1e40"), ("float32", 1, "1e-60"),
    ("uint8", 1, "5.1"), ("uint8", 1, "256"), ("int64", 1, "9007199254740993"),
    ("float32", 2, "5 6"),
])
def test_invalid_or_ambiguous_raster_nodata_mark(tmp_path, type_name, strips, mark):
    import rasterio

    path_of = tmp_path / "missing.tif"
    with rasterio.open(path_of, "w", driver="GTiff", width=2, height=2, count=strips, dtype=type_name,
                       transform=rasterio.transform.from_origin(650000, 250000, 1, 1)) as ds:
        ds.update_tags(NODATA_VALUES=mark)
    with rasterio.open(path_of) as ds:
        with pytest.raises(ValueError, match="NODATA_VALUES"):
            k.standalone_raster(ds)
        with pytest.raises(ValueError, match="NODATA_VALUES"):
            k.valid_values(ds)


def test_changes_behind_a_closed_source(project):
    import numpy as np
    import rasterio
    from rasterio.shutil import copy
    from project_status import check

    p = project("b")
    source = p.path_of.source_dem
    step = "01-prepare"

    def save():
        k.update_status(p.cfg, step, 0, [source, p.path_of.boundary], ["dem.*"], [], [p.path_of.work_dem], {}, None)

    save()
    assert not check(p.cfg)[0]["stale"]
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"):
        with rasterio.open(source, "r+") as f:
            mask_arr = np.ones(f.shape, bool)
            mask_arr[1:4, 1:4] = False
            f.write_mask(mask_arr)
    assert "mask" in " ".join(check(p.cfg)[0]["reasons"])
    others = source.with_name("outer.tif")
    source.rename(others)
    source.with_name(source.name+".msk").unlink()
    copy(str(others), str(source), driver="VRT")
    save()
    assert "VRT" in " ".join(check(p.cfg)[0]["reasons"])


@pytest.mark.parametrize("field_name, modification", [
    ("stake_dem_coverage", {"examined_count": 0}),
    ("stake_dem_coverage", {"weak_count": 1}),
    ("stake_dem_coverage", {"weak_count": False}),
    ("median_coverage", {"examined_count": 20}),
    ("median_coverage", {"weak_count": 1}),
    ("median_coverage", {"status": "no_pattern"}),
    (None, {"curved_line_count": 2}),  # One of the two lines is the required start line.
    (None, {"median_sample_count": 0, "median_coverage": {"status": "no_pattern", "examined_count": 0,
                                                  "weak_count": 0}}),
    (None, {"stake_count": 0, "stake_dem_coverage": {"status": "complete", "examined_count": 0, "weak_count": 0}}),
])
def test_stakeout_dem_check_counts(project, field_name, modification):
    from conftest import write_blocks, write_rows
    from project_status import check
    from test_stake_out import b_project, write_coverage

    p = b_project(project, cell=10)
    write_blocks(p, [box(10, 180, 50, 220)], mode="curved")
    write_rows(p, [LineString([(20, 200), (40, 200)])])
    write_coverage(p, np.full_like(p.surface.z, 3))
    assert run_it(p, "stake_out") == 0
    assert not check(p.cfg)[-1]["stale"]
    info = k.read_status(p.cfg)
    summary_data = info["steps"]["09-stakeout"]["summary"]
    (summary_data[field_name] if field_name else summary_data).update(modification)
    k.write_json(p.path_of.status, info)
    row_line = check(p.cfg)[-1]
    assert row_line["stale"] and any("coverage" in reason for reason in row_line["reasons"])


def _full_stakeout_on_same_sheet(project, coordinates=True, case_item=None):
    from conftest import write_blocks, write_guidelines, write_rows, write_valley_lines

    p = project("b", decisions={"dem_accepted": True})
    write_guidelines(p, [LineString([(-200, 250), (200, 250)])], anchor_x=650000., anchor_y=250250.)
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    write_blocks(p, [box(-230, 10, 230, 490)], mode="straight", direction_deg=0.)
    write_rows(p, [LineString([(-200, 300), (200, 300)])], mode="straight")
    assert run_it(p, "prepare_terrain", "--quiet") == 0
    misc = p.root_dir/"guidelines.txt"
    misc.write_text("original", encoding="utf-8")
    k.update_status(p.cfg, "04-guidelines", 0, [misc], [], [], [p.path_of.guidelines], {})
    sheet = p.root_dir/"field.csv"
    head_depth = "line_id,seq_no,z_measured" + (",x,y" if coordinates else "")
    place = ",649800,250250" if coordinates else ""
    for elevation, switches in (("100", ["--guidelines"]), ("100.1", [])):
        deviation = coordinates and case_item in ("deviation", "separate")
        failed = deviation and bool(switches)
        other = "KV1,2,100,649820,250250\n" if deviation else ""
        target = p.root_dir/"original.csv" if case_item == "separate" and switches else sheet
        target.write_text(f"{head_depth}\nKV1,1,{134 if failed else elevation}{place}\n{other}", encoding="utf-8")
        title = target.name if (case_item == "relative" and switches) or (case_item == "absolute" and not switches) else target
        if case_item == "copy_of" and not switches:
            title = p.root_dir/"copy_of.csv"
            title.write_bytes(sheet.read_bytes())
        assert run_it(p, "stake_out", "--field", title, "--quiet", *switches) == (2 if failed else 0)
        if case_item == "old" and switches:
            import json
            for path_of in (p.path_of.status, p.path_of.report_dir/"04-stakeout.json"):
                info = json.loads(path_of.read_text(encoding="utf-8"))
                row_line = info if path_of != p.path_of.status else info["steps"]["04-stakeout"]
                for key_of in ("field_sha256", "plan_coords_match"):
                    row_line["summary"].pop(key_of)
                k.write_json(path_of, info)
    return p, sheet, misc


def test_closed_measurement_on_same_sheet(project, capsys):
    from project_status import check

    p, sheet, misc = _full_stakeout_on_same_sheet(project)
    assert not any(e["stale"] for e in check(p.cfg))
    capsys.readouterr()
    # The synthetic project lacks steps 02, 03, 05–07. The field sheet need not force a restart.
    assert run_it(p, "project_status") == 2
    assert any("closed measurement" in row_line for row_line in _output_lines(capsys))
    # A second correction is also checked by the full stakeout.
    sheet.write_text(sheet.read_text(encoding="utf-8").replace("100.1", "100.2"), encoding="utf-8")
    assert check(p.cfg)[-1]["stale"]
    assert run_it(p, "stake_out", "--field", sheet, "--quiet") == 0
    assert not any(e["stale"] for e in check(p.cfg))
    misc.write_text("new", encoding="utf-8")
    row_line = {e["step"]: e for e in check(p.cfg)}
    assert row_line["04-guidelines"]["stale"] and row_line["09-stakeout"]["stale"]


def test_closed_measurement_needs_verified_output(project):
    from project_status import check

    p, _, _ = _full_stakeout_on_same_sheet(project)
    def earlier_is_stale():
        return next(e["stale"] for e in check(p.cfg) if e["step"] == "04-stakeout")

    for file_path in (p.path_of.stakeout, p.path_of.stakeout_csv, p.path_of.report_dir/"09-stakeout.json"):
        content = file_path.read_bytes()
        file_path.unlink()
        assert earlier_is_stale()
        file_path.write_bytes(content)
    original = p.path_of.status.read_bytes()
    for key_of, value in (("status", "failed"), ("open_decision", "open"),
                         ("stakeout_sha256", None), ("field_sha256", None),
                         ("plan_coords_match", None)):
        info = k.read_status(p.cfg)
        done = info["steps"]["09-stakeout"]
        (done if key_of in done else done["summary"])[key_of] = value
        k.write_json(p.path_of.status, info)
        assert earlier_is_stale()
        p.path_of.status.write_bytes(original)
    assert not earlier_is_stale()


def test_closed_measurement_without_old_places_is_not_verified(project):
    from project_status import check

    p, _, _ = _full_stakeout_on_same_sheet(project, coordinates=False)
    row_line = {e["step"]: e for e in check(p.cfg)}
    assert row_line["04-stakeout"]["stale"] and row_line["09-stakeout"]["stale"]


def test_same_name_and_count_do_not_prove_takeover(project):
    import json
    from project_status import check

    p, _, _ = _full_stakeout_on_same_sheet(project, case_item="deviation")
    for path_of in (p.path_of.status, p.path_of.report_dir / "09-stakeout.json"):
        info = json.loads(path_of.read_text(encoding="utf-8"))
        row_line = info if path_of != p.path_of.status else info["steps"]["09-stakeout"]
        row_line["summary"].pop("adopted_04_field_sha256")
        k.write_json(path_of, info)
    original = _saved_stakeout(p)
    first = next(s for s in check(p.cfg) if s["step"] == "04-stakeout")
    assert first["stale"] and not first.get("finalized_metrics")
    assert "transfer of the measurements cannot be verified" in " ".join(first["reasons"])
    assert _saved_stakeout(p) == original


def test_adopted_measurement_with_missing_04_entry(project, capsys):
    p, _, _ = _full_stakeout_on_same_sheet(project)
    _set_status(p, {})
    assert run_it(p, "project_status") == 0
    info = k.read_status(p.cfg)
    info["steps"].pop("04-stakeout")
    k.write_json(p.path_of.status, info)
    assert run_it(p, "project_status") == 2
    assert "history of the field sheet taken over in step 09 cannot be verified" in capsys.readouterr().out


@pytest.mark.parametrize("seq_no", [1, 2])
def test_old_separate_sheets_with_equal_counts(project, seq_no, capsys):
    import json

    p, _, _ = _full_stakeout_on_same_sheet(project, coordinates=False, case_item="separate")
    _set_status(p, {})
    a = p.root_dir / "original.csv"
    head_depth = "line_id,seq_no,z_measured\n"
    # Neither of the two old issues stored an adoption ID. Step 09 has only KV1/1.
    a.write_text(f"{head_depth}KV1,{seq_no},100\n", encoding="utf-8")
    info = k.read_status(p.cfg)
    info["steps"]["04-stakeout"]["input_sha256"][str(a)] = k.file_hash(a)
    for step in ("04-stakeout", "09-stakeout"):
        path_of = p.path_of.report_dir / (step + ".json")
        row_line = json.loads(path_of.read_text(encoding="utf-8"))
        row_line["summary"].pop("three_column_field_sheet")
        if step == "04-stakeout":
            row_line["summary"]["field_sha256"] = k.file_hash(a)
        else:
            row_line["summary"].pop("adopted_04_field_sha256")
            row_line["field"]["previous_field_sha256"] = None
        info["steps"][step]["summary"] = row_line["summary"]
        k.write_json(path_of, row_line)
    k.write_json(p.path_of.status, info)
    original = _saved_stakeout(p)
    assert run_it(p, "project_status") == (0 if seq_no == 1 else 2)
    c = p.root_dir / "repair_fix.csv"
    c.write_text(head_depth + "KV1,1,100.2\n", encoding="utf-8")
    if seq_no == 2:
        assert "step 04 field sheet" in capsys.readouterr().out
        assert run_it(p, "stake_out", "--field", c, "--quiet") == 1
        assert "previously measured stakes" in capsys.readouterr().err
        assert _saved_stakeout(p) == original
        c.write_text(head_depth + "KV1,1,100.2\nKV1,2,100.2\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--field", c, "--quiet") == 0
    assert k.read_status(p.cfg)["steps"]["09-stakeout"]["summary"]["adopted_04_field_sha256"] == k.file_hash(a)
    assert run_it(p, "project_status") == 0


@pytest.mark.parametrize("surplus,place,correct", [
    ("", "", True), ("UTM_X,UTM_Y", "0,0", False), ("x,UTM_Y", "0,0", False),
    ("date,note", "0,0", False), ("X,Y", "0,0", False), (" x , y ", "649800,250250", True),
])
def test_old_field_sheet_columns(project, capsys, surplus, place, correct):
    import json
    from project_status import check

    p = _staked_project(project)
    _set_status(p, {})
    sheet = p.root_dir / "metrics.csv"
    sheet.write_text("line_id,seq_no,z_measured\nKV1,1,100\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--field", sheet, "--quiet") == 0
    assert run_it(p, "project_status") == 0
    # The earlier version identified the whole sheet, unknown columns included.
    if surplus:
        sheet.write_text(f"line_id,seq_no,z_measured,{surplus}\nKV1,1,100,{place}\n", encoding="utf-8")
    for path_of in (p.path_of.status, p.path_of.report_dir / "09-stakeout.json"):
        info = json.loads(path_of.read_text(encoding="utf-8"))
        row_line = info if path_of != p.path_of.status else info["steps"]["09-stakeout"]
        if path_of == p.path_of.status:
            row_line["input_sha256"][str(sheet)] = k.file_hash(sheet)
        row_line["summary"].pop("three_column_field_sheet", None)
        row_line["summary"]["field_sha256"] = k.file_hash(sheet)
        k.write_json(path_of, info)
    original = _saved_stakeout(p)
    capsys.readouterr()
    assert run_it(p, "project_status") == (0 if correct else 2)
    if not correct:
        error = capsys.readouterr().out
        assert "header" in error and "x,y" in error and "up to date" not in error
    assert _saved_stakeout(p) == original
    sheet.unlink()
    reasons = " ".join(check(p.cfg)[-1]["reasons"])
    assert "input is missing" in reasons and "header" not in reasons


@pytest.mark.parametrize("header,adoption", [
    ("UTM_X,UTM_Y", True), ("X,Y", False), (" x , y ", False), ("x,UTM_Y", False),
])
def test_unknown_04_columns_only_closed_by_verified_09(project, capsys, header, adoption):
    import json

    p, sheet, _ = _full_stakeout_on_same_sheet(project, coordinates=False, case_item="separate")
    _set_status(p, {})
    assert run_it(p, "project_status") == 0
    # The old reader skipped two columns of the step 04 sheet; the step 09 sheet really has three.
    old = p.root_dir / "original.csv"
    old.write_text(f"line_id,seq_no,z_measured,{header}\nKV1,1,100,0,0\n", encoding="utf-8")
    mark = k.file_hash(old)
    info = k.read_status(p.cfg)
    info["steps"]["04-stakeout"]["input_sha256"][str(old)] = mark
    for step, key_of in (("04-stakeout", "field_sha256"), ("09-stakeout", "adopted_04_field_sha256")):
        path_of = p.path_of.report_dir / (step + ".json")
        row_line = json.loads(path_of.read_text(encoding="utf-8"))
        row_line["summary"].pop("three_column_field_sheet")
        row_line["summary"][key_of] = mark
        if step == "09-stakeout":
            row_line["field"]["previous_field_sha256"] = mark
            if not adoption:
                row_line["summary"].pop("adopted_04_field_sha256")
        info["steps"][step]["summary"] = row_line["summary"]
        k.write_json(path_of, row_line)
    k.write_json(p.path_of.status, info)
    capsys.readouterr()
    assert run_it(p, "project_status") == 2
    output = capsys.readouterr().out
    assert "header" in output and "Continue at step 09-stakeout" in output
    sheet.write_text("line_id,seq_no,z_measured,x,y\nKV1,1,100.1,649800,250250\n", encoding="utf-8")
    assert run_it(p, "stake_out", "--field", sheet, "--quiet") == 0
    assert k.read_status(p.cfg)["steps"]["09-stakeout"]["summary"]["adopted_04_field_sha256"] == mark
    assert run_it(p, "project_status") == 0


@pytest.mark.parametrize("layer_name", ["stake_points", "baselines", "field_deviations", "start_lines"])
def test_closed_stakeout_in_another_crs(project, layer_name):
    import pyogrio
    from project_status import check

    p, _, _ = _full_stakeout_on_same_sheet(project)
    assert not any(e["stale"] for e in check(p.cfg))
    path_of = p.path_of.guidelines if layer_name == "start_lines" else p.path_of.stakeout
    df = pyogrio.read_dataframe(path_of, layer=layer_name)
    pyogrio.write_dataframe(df.set_crs("EPSG:32633", allow_override=True), path_of, layer=layer_name)
    row_line = {e["step"]: e for e in check(p.cfg)}
    assert not row_line["04-stakeout"].get("finalized_metrics")
    assert row_line["09-stakeout"]["stale"]
    assert any("CRS" in reason and layer_name in reason for e in row_line.values() for reason in e["reasons"])


@pytest.mark.parametrize("title", ["valley_distance_raster", "flow_raster"])
def test_derived_raster_external_mask(project, title):
    import rasterio
    from project_status import check
    from conftest import write_guidelines, write_flow, write_valley_distance, write_valley_lines

    p = project("b", decisions={"dem_accepted": True}, config={"guidelines.skew_pct": .5})
    write_guidelines(p, [LineString([(-200, 250), (200, 250)])], skew_pct=.5, anchor_x=650000., anchor_y=250250.)
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    assert run_it(p, "prepare_terrain", "--quiet") == 0
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_flow(p, 1.)
    k.update_status(p.cfg, "03-keypoints", 0, [p.path_of.flow_raster], [], [], [], {})
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 0
    assert not any(e["stale"] for e in check(p.cfg))
    path_of = getattr(p.path_of, title)
    original = k.file_hash(path_of)
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"):
        with rasterio.open(path_of, "r+") as f:
            f.write_mask(np.zeros(f.shape, dtype=bool))
    assert k.file_hash(path_of) == original
    prepare, keypoint, stakeout = check(p.cfg)
    assert not prepare["stale"] and stakeout["stale"]
    affected = keypoint if title == "flow_raster" else stakeout
    assert path_of.name in " ".join(affected["reasons"])
    path_of.with_name(path_of.name + ".msk").unlink()
    assert not any(e["stale"] for e in check(p.cfg))


@pytest.mark.parametrize("case_item", ["relative", "absolute", "old", "copy_of", "deviation", "separate"])
def test_field_sheet_handover(project, case_item, capsys):
    from project_status import check

    p, sheet, _ = _full_stakeout_on_same_sheet(project, case_item=case_item)
    if case_item in ("deviation", "separate"):
        # Besides closing step 04, every required step must be done.
        for step in ("02-landform", "03-keypoints", "05-bundles", "07-measure"):
            k.update_status(p.cfg, step, 0, [], [], [], [], {})
        assert run_it(p, "stake_out", "--field", sheet, "--quiet") == 0
    info = k.read_status(p.cfg)
    row_line = {e["step"]: e for e in check(p.cfg)}
    old = row_line["04-stakeout"]
    if case_item == "copy_of":
        assert not old.get("finalized_metrics") and row_line["09-stakeout"]["stale"]
        return
    assert old.get("finalized_metrics") and not any(e["stale"] for e in row_line.values())
    if case_item in ("deviation", "separate"):
        assert old["status"] == "failed" and row_line["09-stakeout"]["status"] == "done"
        capsys.readouterr()
        assert run_it(p, "project_status") == 0
        rows = _output_lines(capsys)
        assert any("04-stakeout" in s and "earlier field deviation (2), closed in step 09" in s
                   for s in rows)
        # The original step 04 report and status must stay untouched.
        assert k.read_status(p.cfg) == info
        info["steps"]["04-stakeout"]["summary"]["failed"].append("An end stake is missing")
        k.write_json(p.path_of.status, info)
        assert not next(e for e in check(p.cfg) if e["step"] == "04-stakeout").get("finalized_metrics")
        assert run_it(p, "project_status") == 2
    if case_item == "old":
        original = p.path_of.status.read_bytes()
        manifest = info["steps"]["04-stakeout"].pop("input_sha256")
        k.write_json(p.path_of.status, info)
        assert check(p.cfg)[-1]["stale"]
        manifest.pop(str(sheet))
        info["steps"]["04-stakeout"]["input_sha256"] = manifest
        k.write_json(p.path_of.status, info)
        assert check(p.cfg)[-1]["stale"]
        p.path_of.status.write_bytes(original)
        (p.path_of.report_dir/"04-stakeout.json").unlink()
        assert check(p.cfg)[-1]["stale"]
    sheet.write_text(sheet.read_text(encoding="utf-8").replace("100.1", "100.2"), encoding="utf-8")
    assert check(p.cfg)[-1]["stale"]


@pytest.mark.parametrize("step,file_path", [
    ("04-stakeout", "work_dem"), ("09-stakeout", "work_dem"),
    ("04-stakeout", "landform|valley_lines"), ("04-stakeout", "guidelines|start_lines"),
    ("09-stakeout", "blocks|blocks"), ("09-stakeout", "pattern|rows"),
])
def test_stakeout_missing_input(project, step, file_path):
    from project_status import check
    p, _, _ = _full_stakeout_on_same_sheet(project)
    assert not any(r["stale"] for r in check(p.cfg))
    info = k.read_status(p.cfg)
    path_of, mark, layer_name = file_path.partition("|")
    info["steps"][step]["input_sha256"].pop(str(getattr(p.path_of, path_of))+mark+layer_name)
    k.write_json(p.path_of.status, info)
    row_line = {r["step"]: r for r in check(p.cfg)}
    assert row_line[step]["stale"] and row_line["09-stakeout"]["stale"]
    assert not row_line["04-stakeout"].get("finalized_metrics")

@pytest.mark.parametrize("end", [".msk", ".MSK", ".aux.xml"])
@pytest.mark.parametrize("file_path", ["work_dem", "source_dem"])
def test_hidden_companion_file_cannot_give_valid_cells(project, end, file_path):
    import rasterio
    from pathlib import Path
    from project_status import check

    p = _staked_project(project)
    _set_status(p, {})
    path_of = getattr(p.path_of, file_path)
    previous = _saved_stakeout(p)
    if end == ".aux.xml":
        Path(str(path_of)+end).write_text('<PAMDataset><Metadata><MDI key="NODATA_VALUES">100</MDI>'
                                    '</Metadata></PAMDataset>', encoding="utf-8")
    else:
        with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"), rasterio.open(path_of, "r+") as ds:
            mask_arr = np.ones(ds.shape, bool)
            mask_arr[12, 12] = False
            ds.write_mask(mask_arr)
        Path(str(path_of)+".msk").rename(str(path_of)+end)
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_PAM_ENABLED="NO"):
        assert check(p.cfg)[0]["stale"]
        with pytest.raises(ValueError, match="sidecar"):
            k.Surface.open_raster(path_of)
        assert run_it(p, "stake_out", "--quiet") == 1
        assert _saved_stakeout(p) == previous


def test_old_masking_does_not_verify_the_stakeout(project, monkeypatch, capsys):
    """From the same file, the old version also counted the missing-data value."""
    import rasterio
    from project_status import check
    from conftest import write_guidelines, write_valley_lines

    p = project("b", decisions={"dem_accepted": True})
    write_guidelines(p, [LineString([(-200, 250), (200, 250)])])
    write_valley_lines(p, [LineString([(0, 480), (0, 20)])])
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"), rasterio.open(p.path_of.source_dem, "r+") as ds:
        ij = ds.index(650000.5, 250250.5)
        ds.write_mask(np.ones(ds.shape, bool))
        z = ds.read(1)
        z[ij] = 123.456
        ds.write(z, 1)
        ds.update_tags(NODATA_VALUES="123.456")
    with monkeypatch.context() as old:
        old.setattr(k, "_raster_nodata", lambda ds: None)
        assert run_it(p, "prepare_terrain", "--quiet") == 0
        assert run_it(p, "stake_out", "--guidelines", "--quiet") == 0
    info = k.read_status(p.cfg)
    info["steps"]["01-prepare"]["summary"].pop("nodata_values_checked", None)
    k.write_json(p.path_of.status, info)
    previous = k.stakeout_fingerprint(p.path_of), p.path_of.status.read_bytes()
    assert k.Surface.open_raster(p.path_of.coverage_raster).z[ij] == 4
    assert all(e["stale"] for e in check(p.cfg))
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 1
    assert "NODATA_VALUES" in capsys.readouterr().err
    assert (k.stakeout_fingerprint(p.path_of), p.path_of.status.read_bytes()) == previous
    assert run_it(p, "prepare_terrain", "--quiet") == 0
    assert not check(p.cfg)[0]["stale"]
    assert k.Surface.open_raster(p.path_of.coverage_raster).z[ij] == 0
    assert run_it(p, "stake_out", "--guidelines", "--quiet") == 2

@pytest.mark.parametrize("error", ["is_missing", "other_content", "empty_list", "wrong_list"])
def test_stakeout_and_status_require_the_same_source(project, error):
    from project_status import check

    p = _staked_project(project)
    _set_status(p, {})
    info = k.read_status(p.cfg)
    step = info["steps"]["01-prepare"]
    if error == "is_missing":
        del step["input_sha256"][str(p.path_of.source_dem)]
    elif error == "other_content":
        p.path_of.source_dem.write_bytes("another source".encode())
    else:
        step["summary"]["rasters"] = [] if error == "empty_list" else [str(p.path_of.source_dem), {}]
    k.write_json(p.path_of.status, info)
    previous = _saved_stakeout(p)
    assert all(e["stale"] for e in check(p.cfg))
    assert run_it(p, "stake_out", "--quiet") == 1
    assert _saved_stakeout(p) == previous
