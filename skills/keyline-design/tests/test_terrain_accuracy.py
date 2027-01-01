"""terrain_accuracy: what a stated vertical accuracy resolves, on synthetic planes."""
import hashlib
import json
import math
import re

import pytest
from shapely import LineString

import plan_io
import terrain_accuracy
from plan_folder import finished_plan, listener, remote_raster

BASIS = "Survey report 2031, 42 check points: RMSE 0.10 m (synthetic test text)"


def line(y, x0=0.0, x1=120.0):
    return LineString([(x0, y), (x1, y)])


def plane(project, slope=0.05, **plan):
    """A finished plan with three level rows on a plane that rises `slope` (ratio) to the north."""
    return finished_plan(project("b", s=slope), [line(200), line(225), line(250)], **plan)


def run(folder, *arguments, accuracy="0.1", basis=BASIS):
    return terrain_accuracy.main([str(folder), "--vertical-accuracy", accuracy, "--basis", basis, *arguments])


def report(folder, name="long"):
    return json.loads((folder / "result" / f"{name}-accuracy.json").read_text(encoding="utf-8"))


def files(folder):
    return {str(f.relative_to(folder)): hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(folder.rglob("*")) if f.is_file()}


def test_ten_cm_on_a_five_percent_slope_is_two_metres(project):
    folder = plane(project)
    assert run(folder) == 0
    r = report(folder)
    assert r["vertical_accuracy_m"] == 0.1 and r["row_spacing_m"] == 25.0
    for group in ("guide_rows", "all_rows"):
        s = r["sideways"][group]
        assert s["median_m"] == pytest.approx(2.0, abs=0.01)
        assert s["p10_m"] == pytest.approx(2.0, abs=0.01) and s["p90_m"] == pytest.approx(2.0, abs=0.01)
        assert s["share_above_row_spacing"] == 0.0 and s["share_undefined"] == 0.0
    # The guide rows are the rows with k = 0: one row of 120 m out of three.
    assert r["sideways"]["guide_rows"]["length_m"] == pytest.approx(120.0)
    assert r["sideways"]["all_rows"]["length_m"] == pytest.approx(360.0)


def test_share_of_length_above_the_row_spacing(project):
    folder = plane(project)
    assert run(folder, accuracy="2") == 0      # 2 m on 5 %: 40 m, more than the 25 m between rows
    s = report(folder)["sideways"]["all_rows"]
    assert s["median_m"] == pytest.approx(40.0, abs=0.2) and s["share_above_row_spacing"] == 1.0


def test_flat_ground_is_undefined(project):
    folder = plane(project, slope=0.0)
    assert run(folder) == 0
    text = (folder / "result" / "long-accuracy.json").read_text(encoding="utf-8")
    assert "Infinity" not in text and "NaN" not in text
    r = json.loads(text)
    for group in ("guide_rows", "all_rows"):
        s = r["sideways"][group]
        assert s["share_undefined"] == 1.0 and s["share_above_row_spacing"] == 0.0
        assert s["median_m"] is None and s["p10_m"] is None and s["p90_m"] is None
    assert r["sideways"]["slope_floor_pct"] == terrain_accuracy.SLOPE_FLOOR_PCT
    assert "undefined" in (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")


def test_partly_flat_row_gives_its_share(project):
    # Surface c with Sk = 0: on y = 250 the slope is 0.05 * |x| / 240, so it is under the 0.5 %
    # floor for |x| < 24 m: 48 m of the 400 m row.
    folder = finished_plan(project("c", Sk=0.0, ds=0.05), [line(250, -200, 200)])
    assert run(folder) == 0
    s = report(folder)["sideways"]["all_rows"]
    assert s["share_undefined"] == pytest.approx(0.12, abs=0.02)
    # The flattest part that still counts is at the floor: 0.1 m / 0.005 = 20 m.
    assert 2.0 < s["median_m"] < s["p90_m"] <= 20.0


def test_gradient_noise_formula_and_window(project):
    folder = plane(project)
    assert run(folder) == 0
    n = report(folder)["gradient_noise"]
    assert n["window_m"] == 30.0 and n["accuracy_used_m"] == 0.1
    assert n["noise_pct"] == pytest.approx(math.sqrt(2) * 0.1 / 30.0 * 100.0, rel=1e-3)


def test_gradient_noise_follows_the_window_of_the_plan(project):
    folder = plane(project, settings={"metrics.window_m": 60.0})
    assert run(folder) == 0
    n = report(folder)["gradient_noise"]
    assert n["window_m"] == 60.0
    assert n["noise_pct"] == pytest.approx(math.sqrt(2) * 0.1 / 60.0 * 100.0, rel=1e-3)


def test_relative_accuracy_replaces_the_figure_in_the_noise_only(project):
    folder = plane(project)
    assert run(folder, "--relative-accuracy", "0.02") == 0
    r = report(folder)
    assert r["relative_accuracy_m"] == 0.02 and r["gradient_noise"]["accuracy_used_m"] == 0.02
    # 0.02 m is already the error of a height difference: 0.02 / 30 = 0.0667 %, no sqrt(2).
    assert r["gradient_noise"]["noise_pct"] == pytest.approx(0.06667, abs=1e-5)
    assert r["gradient_noise"]["formula"] == "accuracy_used_m / window_m * 100"
    level = next(x for x in r["thresholds"] if x["key"] == "LEVEL_PCT")
    assert level["ratio"] == pytest.approx(0.3 / (0.02 / 30.0 * 100.0), rel=1e-3)
    assert level["window_to_leave_noise_m"] == pytest.approx(2 * 0.02 * 100.0 / 0.3, abs=1e-3)
    text = (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")
    assert "0.02 m ÷ 30 m = **0.067 %**" in text and "√2 · 0.02" not in text
    assert r["sideways"]["all_rows"]["median_m"] == pytest.approx(2.0, abs=0.01)     # still from 0.1 m
    assert r["contour_tolerance"]["ratio"] == pytest.approx(0.5)                      # 0.05 m against 0.1 m


def test_thresholds_are_classified(project):
    folder = plane(project)
    assert run(folder) == 0
    r = report(folder)
    noise = math.sqrt(2) * 0.1 / 30.0 * 100.0      # 0.471 %
    t = {x["key"]: x for x in r["thresholds"]}
    assert set(t) == {"metrics.deadband_percent", "metrics.p90_max_pct", "metrics.max_max_pct",
                      "metrics.sensitivity_thresholds_pct[0]", "metrics.sensitivity_thresholds_pct[1]",
                      "metrics.sensitivity_thresholds_pct[2]", "metrics.sensitivity_thresholds_pct[3]",
                      "bundle.design_margin_pct", "guidelines.skew_margin_max_pct", "LEVEL_PCT",
                      "metrics.p90_max_pct - bundle.design_margin_pct",
                      "metrics.max_max_pct - bundle.design_margin_pct"}
    expected = {"metrics.deadband_percent": (0.02, True), "metrics.p90_max_pct": (1.0, False),
                "metrics.max_max_pct": (2.0, False), "metrics.sensitivity_thresholds_pct[1]": (1.5, False),
                "bundle.design_margin_pct": (0.1, True), "guidelines.skew_margin_max_pct": (1.0, False),
                "LEVEL_PCT": (0.3, True),
                # The limits the design cuts by: the configured p90 of 1.0 % is above the noise, 0.9 % is not.
                "metrics.p90_max_pct - bundle.design_margin_pct": (0.9, True),
                "metrics.max_max_pct - bundle.design_margin_pct": (1.9, False)}
    for key, (value, within) in expected.items():
        assert t[key]["value_pct"] == value and t[key]["within_noise"] is within
        assert t[key]["ratio"] == pytest.approx(value / noise, rel=1e-3)
        # At this window the threshold is exactly twice the noise.
        assert t[key]["window_to_leave_noise_m"] == pytest.approx(2 * math.sqrt(2) * 0.1 * 100.0 / value, rel=1e-3)
    text = (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")
    assert "within noise" in text and "metrics.deadband_percent" in text and "LEVEL_PCT" in text


def test_design_limits_are_the_ones_the_planner_cuts_by(project):
    import draw_bundles
    folder = plane(project, settings={"bundle.design_margin_pct": 0.25})
    assert run(folder) == 0
    t = {x["key"]: x["value_pct"] for x in report(folder)["thresholds"]}
    p = draw_bundles.parameters(plan_io.load(folder, None, draft=True).config)
    assert t["metrics.p90_max_pct - bundle.design_margin_pct"] == pytest.approx(100 * p.T)
    assert t["metrics.max_max_pct - bundle.design_margin_pct"] == pytest.approx(100 * p.Tm)


def test_skew_is_a_threshold_only_above_zero(project):
    folder = plane(project, settings={"guidelines.skew_pct": 0.5})
    assert run(folder) == 0
    t = {x["key"]: x for x in report(folder)["thresholds"]}
    assert t["guidelines.skew_pct"]["value_pct"] == 0.5 and t["guidelines.skew_pct"]["within_noise"] is True


def test_skew_of_a_graded_plan_is_a_threshold(project):
    # The planner's own graded trial: the skew is in the plan's entry, and its configuration file says 0.
    folder = plane(project, skew_pct=0.2)
    plan = plan_io.load(folder)
    assert plan.config["guidelines"]["skew_pct"]["value"] == 0 and plan.info["skew_pct"] == 0.2
    assert run(folder) == 0
    t = {x["key"]: x for x in report(folder)["thresholds"]}
    assert t["guidelines.skew_pct"]["value_pct"] == 0.2 and t["guidelines.skew_pct"]["within_noise"] is True
    assert "`guidelines.skew_pct` | 0.2 %" in (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")


def test_level_constant_equals_make_plan():
    import make_plan
    assert terrain_accuracy.LEVEL_PCT == make_plan.LEVEL_PCT


def test_contour_tolerance_and_context(project):
    folder = plane(project)
    assert run(folder) == 0
    r = report(folder)
    assert r["contour_tolerance"] == {"key": "guidelines.contour_tol_m", "value_m": 0.05, "ratio": 0.5,
                                      "within_noise": True}
    assert r["context"] == {"terrain": None, "roughness_noise_std_m": None}     # missing files are no error

    (folder / "data" / "terrain.json").write_text(
        json.dumps({"source_id": "own", "name": "Your own terrain model", "native_cell_m": 0.5}), encoding="utf-8")
    prepared = folder / "base" / "report" / "01-prepare.json"
    prepared.parent.mkdir(parents=True)
    prepared.write_text(json.dumps({"noise_std_m": 0.034}), encoding="utf-8")
    assert run(folder) == 0
    r = report(folder)
    assert r["context"]["terrain"] == {"source_id": "own", "name": "Your own terrain model", "native_cell_m": 0.5}
    assert r["context"]["roughness_noise_std_m"] == 0.034
    text = (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")
    assert "roughness" in text and "not an accuracy" in text and "Your own terrain model" in text


@pytest.mark.parametrize("arguments", [
    ["--basis", BASIS],                                         # no accuracy
    ["--vertical-accuracy", "0.1"],                             # no basis
    ["--vertical-accuracy", "0.1", "--basis", ""],
    ["--vertical-accuracy", "0.1", "--basis", "   "],
    ["--vertical-accuracy", "", "--basis", BASIS],
    ["--vertical-accuracy", "0", "--basis", BASIS],
    ["--vertical-accuracy", "-0.1", "--basis", BASIS],
    ["--vertical-accuracy", "nan", "--basis", BASIS],
    ["--vertical-accuracy", "ten", "--basis", BASIS],
    ["--vertical-accuracy", "0.1", "--basis", BASIS, "--relative-accuracy", "0"],
    ["--vertical-accuracy", "--basis", BASIS],                  # an option without its value
    ["--vertical-accuracy", "0.1", "--basis"],
    ["--vertical-accuracy", "0.1", "--basis", BASIS, "--relative-accuracy"],
])
def test_bad_figures_are_refused(project, arguments, capsys):
    folder = plane(project)
    before = files(folder)
    assert terrain_accuracy.main([str(folder), *arguments]) == 1
    assert files(folder) == before      # no report
    assert "Error" in capsys.readouterr().err


def test_basis_and_assumptions_are_in_both_files(project):
    folder = plane(project)
    basis = 'Provider sheet "LiDAR 2030": RMSEz 0.10 m, & 95 % within 0.20 m'
    assert run(folder, basis=basis) == 0
    r = report(folder)
    text = (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")
    assert r["basis"] == basis and basis in text
    assert r["formulas_are"] == "inference" and "inference" in text.lower()
    both = " ".join(r["assumptions"]).lower()
    for words in ("standard error", "independent", "absolute", "relative", "convention"):
        assert words in both and words in text.lower()


def test_failed_plan_is_a_draft_and_nothing_else_changes(project, tmp_path_factory):
    folder = plane(project, ok=False)
    before = files(folder)
    assert run(folder, "--plan", "long") == 0
    after = files(folder)
    new = {"result/draft-long-accuracy.json", "result/draft-long-accuracy.md"}
    assert set(after) - set(before) == new
    assert {name: digest for name, digest in after.items() if name not in new} == before
    r = report(folder, "draft-long")
    assert r["draft"] is True and r["plan"].startswith("DRAFT ")
    assert (folder / "result" / "draft-long-accuracy.md").read_text(encoding="utf-8").startswith("# DRAFT ")

    out = tmp_path_factory.mktemp("elsewhere") / "reports"     # outside the run folder; the tool makes it
    assert run(folder, "--plan", "long", "--out", str(out)) == 0
    assert sorted(f.name for f in out.iterdir()) == ["draft-long-accuracy.json", "draft-long-accuracy.md"]
    assert files(folder) == after


def test_unreadable_folder_gives_code_1(project, tmp_path):
    assert run(tmp_path / "nothing") == 1
    folder = plane(project)
    (folder / "raster" / "work-dem.tif").unlink()
    assert run(folder) == 1
    assert not (folder / "result" / "long-accuracy.json").exists()


def test_output_that_cannot_be_written_names_the_output(project, capsys):
    folder = plane(project)
    (folder / "taken").write_text("a file, not a folder", encoding="utf-8")
    before = files(folder)
    assert run(folder, "--out", str(folder / "taken")) == 1
    error = capsys.readouterr().err
    assert "cannot be written" in error and "taken" in error and "cannot be read" not in error
    assert files(folder) == before


def test_context_file_of_another_shape_is_code_1(project, capsys):
    folder = plane(project)
    (folder / "data" / "terrain.json").write_text("7", encoding="utf-8")
    assert run(folder) == 1
    assert "terrain.json" in capsys.readouterr().err


def test_texts_from_files_are_no_markup_in_the_report(project):
    folder = plane(project)
    file = folder / "result" / "plan.json"
    file.write_text(json.dumps({**json.loads(file.read_text(encoding="utf-8")), "name": "<script>x</script>"}),
                    encoding="utf-8")
    (folder / "data" / "terrain.json").write_text(
        json.dumps({"source_id": "own", "name": "a\n# b ![c](http://example.org/c.png)"}), encoding="utf-8")
    assert run(folder, basis="<img src=x>") == 0
    text = (folder / "result" / "long-accuracy.md").read_text(encoding="utf-8")
    assert "\\<script>" in text and "\\<img" in text and "!\\[c\\](" in text
    assert not re.search(r"(?<!\\)<(script|/script|img)", text) and "\n# b" not in text
    assert report(folder)["basis"] == "<img src=x>"


def test_a_raster_that_describes_a_remote_one_is_not_opened(project, capsys):
    folder = plane(project)
    with listener() as (address, asked):
        remote_raster(folder / "raster" / "work-dem.tif", address)
        assert run(folder) == 1
    assert "not a GeoTIFF" in capsys.readouterr().err and asked == []
