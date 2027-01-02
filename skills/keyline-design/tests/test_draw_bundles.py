"""Tests of the bundle pattern (`draw_bundles.py`, the main path of steps 05–06) and of the
bundle-mode row spacing rule of step 07.

Surface: the synthetic `a` (valley with keypoint, d0 = 10 m), the keypoint on the valley axis
(x = 0, y = 330 m), the valley line is the x = 0 axis. The limit is 3% / 6% so that the bundles fit
on the whole surface; the other values are those of the fixture (row spacing 25 m, machine width
5 m, turning radius 10 m → headland 2 · 10 = 20 m).
"""
import hashlib
import json

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, Point, Polygon, box

import common as k
import draw_bundles
from conftest import (write_blocks, write_headlands, run_it, write_workable_area, write_ridge_lines,
                      write_guidelines, write_excluded, write_keypoints, write_rows, write_valley_distance, write_valley_lines)

THRESHOLDS = {"metrics.p90_max_pct": 3.0, "metrics.max_max_pct": 6.0}
VALLEY = LineString([(0, 500), (0, 0)])
KNOWN_REASONS = {"conflict", "short_run", "headland", "valley_crossing", "gradient_max", "gradient_p90",
               "short_or_gap", "spacing_wide", "postcut_valley_crossing", "postcut_spacing_wide",
               "postcut_gradient", "postcut_tight_spacing"}


def bundle_input(project, **config):
    """The inputs of the bundle pattern on surface `a` (as if steps 01–03 had run), with guides on the contour."""
    p = project("a", d0=10, config={**THRESHOLDS, "bundle.straightness_m": 0.0, **config},
                decisions={"keypoints": ["V1-A1"]})
    write_workable_area(p)
    write_valley_lines(p, [VALLEY])
    write_ridge_lines(p, [])
    write_excluded(p, [])
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_keypoints(p, [Point(0, 330)])
    return p


def rows(p):
    df = k.read_gpkg(p.path_of.pattern, "rows")
    return [(r.id, r.block_id, int(r.k), r.geometry) for r in df.itertuples()]


def report(p, title="05-bundles"):
    return json.loads((p.path_of.report_dir / f"{title}.json").read_text(encoding="utf-8"))


def test_koteg_sorkoz_ivsugar_es_vagasi_okok(project):
    """Within a bundle the facing spacing to the neighbouring row is row spacing ± tolerance, no two
    rows are anywhere closer than row spacing − tolerance, every curve is at least the machine's
    turning radius, and the report gives the cut length by reason, the wedge by slope class and the
    row length distribution; the trimmed segments layer carries the same reasons."""
    p = bundle_input(project)
    code = run_it(p, "draw_bundles")
    assert code in (0, 2)
    row_list = rows(p)
    assert len(row_list) >= 5 and len({b for _, b, _, _ in row_list}) >= 2
    assert all(s[0].split("-")[1].startswith("k") for s in row_list)
    row_spacing, tolerance, R = 25.0, 0.5, 10.0
    # within a bundle: the facing spacing to rows k ± 1 is 24.5–25.5 m
    measured = 0
    for sid, b, code_k, g in row_list:
        neighbours = [x[3] for x in row_list if x[1] == b and abs(x[2] - code_k) == 1]
        ngb_spacing = k.neighbor_spacings(g, neighbours, 2.0, k.BUNDLE_SEARCH_MULTIPLIER * row_spacing)
        ngb_spacing = ngb_spacing[np.isfinite(ngb_spacing)]
        measured += ngb_spacing.size
        assert ((ngb_spacing >= row_spacing - tolerance - 1e-3) & (ngb_spacing <= row_spacing + tolerance + 1e-3)).all(), sid
    assert measured > 100
    # nowhere a spacing below 24.5 m between two rows
    min_spacing_val = k.minimal_dists([x[3] for x in row_list], 1000.0)
    assert np.nanmin(min_spacing_val) >= row_spacing - tolerance - 1e-3
    # every curve of every row is above the machine's turning radius (with the step 07 measurement)
    for sid, _, _, g in row_list:
        Rs = k.curvature_radii(g, 10.0)
        assert np.min(Rs) >= R, sid
    mark = report(p)
    t = mark["plan"]
    assert t["minimal_dist_between_two_rows_m"] is None or \
        t["minimal_dist_between_two_rows_m"] >= row_spacing - tolerance - 1e-3
    assert t["min_R_m"] is None or t["min_R_m"] >= R
    # cut length by reason, wedge by slope class, row length distribution
    assert set(t["trimmed_length_m"]) <= KNOWN_REASONS and t["trimmed_length_m"]["headland"] > 0
    assert "valley_crossing" in t["trimmed_length_m"] or "postcut_valley_crossing" in t["trimmed_length_m"]
    assert sum(t["wedge_slope_class_ha"].values()) == pytest.approx(
        t["wedge_ha"], rel=0.02, abs=0.02)
    assert t["row_length_distribution"]["n_items"] == len(row_list)
    assert t["row_length_m"] == pytest.approx(sum(g.length for *_, g in row_list), abs=0.5)
    assert t["row_strip_ha"] + t["headland_ha"] + t["wedge_ha"] == pytest.approx(t["workable_ha"],
                                                                         rel=1e-3)
    cut_list = k.read_gpkg(p.path_of.pattern, "trimmed_segments")
    assert set(cut_list["reason"]) <= KNOWN_REASONS - {"conflict"}
    # the report length is the number of sample points × step, the layer length is the arc length of
    # the runs (one step shorter per run, a one-point run is left out); the post-measurement trim is
    # arc length in both
    for reason, h in cut_list.groupby("reason")["length_m"].sum().items():
        if reason.startswith("postcut_"):
            assert h == pytest.approx(t["trimmed_length_m"][reason], abs=0.5), reason
        else:
            assert 0.6 * t["trimmed_length_m"][reason] <= h <= t["trimmed_length_m"][reason] + 0.01, reason
    # the headland is at the row ends: no row crosses it (with the shrink of step 07)
    fs = shapely.union_all(list(k.read_gpkg(p.path_of.pattern, "headlands").geometry)) \
        .buffer(-0.01)
    assert all(g.intersection(fs).length <= 0.01 for *_, g in row_list)
    # the block layer is the bundles: the block of every row is in it, mode = bundle
    bl = k.read_gpkg(p.path_of.blocks, "blocks")
    assert set(bl["mode"]) == {"bundle"} and {b for _, b, _, _ in row_list} <= set(bl["id"])
    # the wedges are also the remainder patches
    assert set(k.read_gpkg(p.path_of.pattern, "remainder_patches")["id"]) == \
        set(k.read_gpkg(p.path_of.pattern, "wedges")["id"])


def test_bundles_two_runs_identical(project):
    """Every output of two runs in a row is the same in content."""
    p = bundle_input(project)
    layers = [(p.path_of.pattern, r) for r in ("rows", "headlands", "remainder_patches", "wedges",
                                         "trimmed_segments", "guideline_lines")] + \
        [(p.path_of.blocks, "blocks")]
    run_it(p, "draw_bundles")
    first = [k.file_hash(f"{f}|{r}") for f, r in layers] + [report(p)]
    run_it(p, "draw_bundles")
    second = [k.file_hash(f"{f}|{r}") for f, r in layers] + [report(p)]
    assert first == second


def test_bundles_stop_without_decision(project):
    """Without the step 03 decision (neither keypoint nor guide point) exit code 3; an unknown
    keypoint id: exit code 1."""
    p = bundle_input(project)
    from conftest import write_decision
    write_decision(p, "keypoints", None)
    assert run_it(p, "draw_bundles") == 3
    write_decision(p, "keypoints", ["V9-A1"])
    assert run_it(p, "draw_bundles") == 1


# --- The bundle-mode row spacing rule of step 07 -----------------------------------------------

def measure_input(p):
    write_valley_lines(p, [])
    write_ridge_lines(p, [])
    write_excluded(p, [])
    write_valley_distance(p, lambda x, y: np.abs(x))
    write_guidelines(p, [LineString([(-100, 330), (100, 330)])])
    write_headlands(p, [])


def row_metrics_items(p):
    df = k.read_gpkg(p.path_of.metrics, "row_metrics_items")
    return {r.row_id: (set(r.reasons.split(";")) if r.reasons else set()) for r in df.itertuples()}


@pytest.mark.parametrize("ys, bundles, code_k, expected_failing", [
    # two bundles, 35 m between them: the wider gap is a wedge, not a fault
    ((200, 225, 260, 285), ["K1", "K1", "K2", "K2"], [0, 1, 0, 1], set()),
    # the two bundles 20 m apart: tight spacing is a fault everywhere (the two neighbouring rows fail)
    ((200, 225, 245, 270), ["K1", "K1", "K2", "K2"], [0, 1, 0, 1], {"K1-k1", "K2-k0"}),
    # 27 m within a bundle: wide spacing within a bundle is a fault
    ((200, 227, 252), ["K1", "K1", "K1"], [0, 1, 2], {"K1-k0", "K1-k1"}),
])
def test_bundle_mode_row_spacing_measurement(project, ys, bundles, code_k, expected_failing):
    p = project("b")
    measure_input(p)
    write_blocks(p, [box(-200, 150, 200, 300)] * len(set(bundles)), mode="bundle", guideline_id="-",
             direction="-", id=sorted(set(bundles)))
    write_rows(p, [LineString([(-150, y), (150, y)]) for y in ys], block_id=bundles, mode="bundle",
           k=code_k, id=[f"{b}-k{x}" for b, x in zip(bundles, code_k)])
    code = run_it(p, "measure_rows")
    m = row_metrics_items(p)
    assert {s for s, o in m.items() if "row_spacing" in o} == expected_failing
    assert code == (2 if expected_failing else 0)
    mark = report(p, "07-measure")
    spacing_report = mark["plan"]["bundle_row_spacing"]
    assert spacing_report["tightest_allowed_m"] == pytest.approx(24.5)
    if not expected_failing:
        assert spacing_report["between_bundles_wide_length_ratio"] > 0
        assert spacing_report["tight_measure_point_count"] == 0


def test_block_measurement_uses_block_rule(project):
    """The same geometry with block rows (mode = curved): the 35 m gap is still a spacing fault (the
    measurement of block plans is different)."""
    p = project("b")
    measure_input(p)
    write_blocks(p, [box(-200, 150, 200, 240), box(-200, 240, 200, 300)])
    write_rows(p, [LineString([(-150, y), (150, y)]) for y in (200, 225, 260, 285)],
           block_id=["A", "A", "B", "B"], k=[0, 1, 0, 1],
           id=["A-i-0", "A-i-1", "B-i-0", "B-i-1"])
    assert run_it(p, "measure_rows") == 2
    m = row_metrics_items(p)
    assert "row_spacing" in m["A-i-1"] and "row_spacing" in m["B-i-0"]
    assert report(p, "07-measure")["plan"]["bundle_row_spacing"] is None


# --- Wedge filling: infill rows ----------------------------------------------------------------

WEDGE_MIN = 12.5


def rows_with_infill(p):
    df = k.read_gpkg(p.path_of.pattern, "rows")
    infill = df["infill_row"] if "infill_row" in df.columns else [0] * len(df)
    return [(r.id, r.block_id, int(r.k), r.geometry, int(x) == 1)
            for r, x in zip(df.itertuples(), infill)]


@pytest.fixture
def wedge_off_on(project):
    """The same project twice: first with wedge filling off (`nan`), then with 12.5 m.
    Returns (project, rows when off, union of the wedges when off, report when off, exit code when
    on)."""
    from conftest import write_config
    p = bundle_input(project)
    assert run_it(p, "draw_bundles") == 0
    output = rows_with_infill(p)
    wedges = shapely.union_all(list(k.read_gpkg(p.path_of.pattern, "wedges").geometry))
    report_off = report(p)
    write_config(p, {"bundle.wedge_min_spacing_m": WEDGE_MIN})
    code = run_it(p, "draw_bundles")
    return p, output, wedges, report_off, code


def test_wedge_filling_off_keeps_basic_output(wedge_off_on):
    """With the key off (`nan`, the default) there is no infill row, no `infill_row` field, and the
    report and wedges have the basic shape."""
    _, output, _, report_off, _ = wedge_off_on
    assert not any(x[4] for x in output)
    assert "infill_row" not in report_off["plan"] and "wedge_min_spacing_m" not in report_off["parameters"]
    assert set(report_off["plan"]["wedge_cells_by_reason_ha"]) == set(
        ("between_bundles", "valley_crossing", "gradient_max", "gradient_p90", "short", "spacing_wide"))


def test_wedge_filling_infill_row_in_the_gap(wedge_off_on):
    """On: an infill row appears in a wedge of the plan made with the key off; the non-infill rows are
    the same as in that plan; at least 12.5 m from a row of another bundle, at least row spacing −
    tolerance from its own; every row passes (code 0); the wedge is smaller."""
    p, output, wedges_off, report_off, code = wedge_off_on
    assert code == 0
    incoming = rows_with_infill(p)
    infill = [x for x in incoming if x[4]]
    assert infill, "no infill row"
    # the non-infill rows are unchanged
    non_infill = sorted((x[0], x[1], x[2], x[3].wkb) for x in incoming if not x[4])
    assert non_infill == sorted((x[0], x[1], x[2], x[3].wkb) for x in output)
    # the infill row runs in a wedge of the plan made with the key off (outside row strips and headland)
    wedge_buffer = wedges_off.buffer(0.6)
    for sid, _, _, g, _ in infill:
        assert g.intersection(wedge_buffer).length >= 0.9 * g.length, sid
    # smallest spacing: row of another bundle ≥ 12.5 m, own bundle ≥ 24.5 m, two non-infill rows ≥ 24.5 m
    for i, (sid, b, _, g, is_infill) in enumerate(incoming):
        for j, (sid2, b2, _, g2, is_infill2) in enumerate(incoming):
            if j <= i:
                continue
            d = g.distance(g2)
            limit_dist = 24.5 if (b == b2 or not (is_infill or is_infill2)) else WEDGE_MIN
            assert d >= limit_dist - 1e-3, (sid, sid2, d)
    t = report(p)["plan"]
    assert t["infill_row"]["n_items"] == len(infill) and t["infill_row"]["wedge_min_spacing_m"] == WEDGE_MIN
    assert t["infill_row"]["length_m"] == pytest.approx(sum(x[3].length for x in infill), abs=0.5)
    assert t["infill_row"]["minimal_dist_foreign_m"] is None or \
        t["infill_row"]["minimal_dist_foreign_m"] >= WEDGE_MIN - 1e-3
    assert t["wedge_ha"] < report_off["plan"]["wedge_ha"]
    assert t["row_strip_ha"] + t["headland_ha"] + t["wedge_ha"] == pytest.approx(t["workable_ha"],
                                                                         rel=1e-3)
    assert set(t["wedge_cells_by_reason_ha"]) >= {"tight_slot", "boundary", "headland"}
    # the headland is at the row ends: no row crosses it
    fs = shapely.union_all(list(k.read_gpkg(p.path_of.pattern, "headlands").geometry)) \
        .buffer(-0.01)
    assert all(x[3].intersection(fs).length <= 0.01 for x in incoming)
    # the trimmed segments layer marks the dropped infill candidates
    cut_list = k.read_gpkg(p.path_of.pattern, "trimmed_segments")
    assert "infill_row" in cut_list.columns
    # step 07 measures the infill row by its own rule, and every row passes
    measure_input_bundle(p)
    assert run_it(p, "measure_rows") == 0
    spacing_report = report(p, "07-measure")["plan"]["bundle_row_spacing"]
    assert spacing_report["infill_row_count"] == len(infill) and spacing_report["infill_row_tight_count"] == 0


def measure_input_bundle(p):
    """The extra input of step 07 after the bundle path (guidelines, ridge lines)."""
    write_guidelines(p, [LineString([(-100, 330), (100, 330)])])


def test_wedge_filling_two_runs_identical(wedge_off_on):
    """With wedge filling every output of two runs in a row is the same in content."""
    p = wedge_off_on[0]
    layers = [(p.path_of.pattern, r) for r in ("rows", "headlands", "wedges", "trimmed_segments")]
    first = [k.file_hash(f"{f}|{r}") for f, r in layers] + [report(p)]
    run_it(p, "draw_bundles")
    second = [k.file_hash(f"{f}|{r}") for f, r in layers] + [report(p)]
    assert first == second


def test_wedge_filling_bad_value(project):
    """The minimum spacing lies between the machine width (5 m) and row spacing − tolerance (24.5 m):
    otherwise exit code 1."""
    p = bundle_input(project, **{"bundle.wedge_min_spacing_m": 4.0})
    assert run_it(p, "draw_bundles") == 1
    from conftest import write_config
    write_config(p, {"bundle.wedge_min_spacing_m": 25.0})
    assert run_it(p, "draw_bundles") == 1


@pytest.mark.parametrize("y_infill, infill_row, expected_failing", [
    # the K2 row 15 m from the outer K1 row: passes as an infill row (≥ 12.5 m)
    (240, 1, set()),
    # the same not as an infill row: the tight spacing fails both rows
    (240, 0, {"K1-k1", "K2-k0"}),
    # as an infill row at 10 m: below the minimum spacing, both fail
    (235, 1, {"K1-k1", "K2-k0"}),
])
def test_bundle_mode_infill_row_measurement(project, y_infill, infill_row, expected_failing):
    """Step 07 applies `bundle.wedge_min_spacing_m` between an infill row and a row of another bundle;
    between non-infill rows the full rule stays."""
    p = project("b", config={"bundle.wedge_min_spacing_m": WEDGE_MIN})
    measure_input(p)
    write_blocks(p, [box(-200, 150, 200, 300)] * 2, mode="bundle", guideline_id="-", direction="-",
             id=["K1", "K2"])
    write_rows(p, [LineString([(-150, y), (150, y)]) for y in (200, 225, y_infill)],
           block_id=["K1", "K1", "K2"], mode="bundle", k=[0, 1, 0],
           id=["K1-k0", "K1-k1", "K2-k0"], infill_row=[0, 0, infill_row])
    code = run_it(p, "measure_rows")
    m = row_metrics_items(p)
    assert {s for s, o in m.items() if "row_spacing" in o} == expected_failing
    assert code == (2 if expected_failing else 0)
    spacing_report = report(p, "07-measure")["plan"]["bundle_row_spacing"]
    if infill_row:
        assert spacing_report["infill_row_count"] == 1 and spacing_report["wedge_min_spacing_m"] == WEDGE_MIN
        # the smallest distance is reported up to wedge_min_spacing_m + 1 m (beyond that None)
        if y_infill - 225 < WEDGE_MIN + 1.0:
            assert spacing_report["minimal_dist_infill_foreign_m"] == pytest.approx(y_infill - 225, abs=1e-3)
        else:
            assert spacing_report["minimal_dist_infill_foreign_m"] is None
        # the spacing of the infill row and the foreign row does not count among the tight measuring points
        assert spacing_report["tight_measure_point_count"] == 0
    else:
        assert "infill_row_count" not in spacing_report


# --- Separate tree row and rip; L1, L3 ---------------------------------------------------------

SWITCHES = {"bundle.separate_tree_row_and_rip": True, "bundle.no_headland_beside_foreign_row": True,
             "bundle.foreign_spacing_in_bundle_build": True, "bundle.wedge_min_spacing_m": WEDGE_MIN}
NEW_LAYERS = ("rips", "no_rip", "row_ends")


def row_fingerprint(p):
    """The rows (id, length to the cm, vertex count, both end points to the cm), and the area of the
    headlands and wedges (to 0.1 m²): a fingerprint of the output geometry."""
    row_line = k.read_gpkg(p.path_of.pattern, "rows")
    fs = k.read_gpkg(p.path_of.pattern, "headlands")
    wedge = k.read_gpkg(p.path_of.pattern, "wedges")
    return {"rows": sorted([r.id, round(r.geometry.length, 2), len(r.geometry.coords),
                             [round(c, 2) for c in r.geometry.coords[0]],
                             [round(c, 2) for c in r.geometry.coords[-1]]]
                            for r in row_line.itertuples()),
            "headland_m2": round(float(sum(g.area for g in fs.geometry)), 1),
            "wedge_m2": round(float(sum(g.area for g in wedge.geometry)), 1)}


# The output with all switches off on this surface: 29 rows, 7401.46 m, headland 15642.0 m²,
# wedge 40127.0 m²; the SHA-256 of the JSON (sort_keys) of `row_fingerprint`.
OFF_FINGERPRINT = "2b35f05f1c4bd02db5d74a70999cad961fdede05da967219cf03d54c42fdf6d9"


def test_switches_off_keep_basic_output(project):
    """With the switches off (the default) there is no new layer and no new report key, and the row
    geometry, length, headland and wedge area equal the recorded fingerprint."""
    p = bundle_input(project)
    assert run_it(p, "draw_bundles") == 0
    assert not set(NEW_LAYERS) & set(k.gpkg_layers(p.path_of.pattern))
    t = report(p)["plan"]
    assert not {"tree_row_rip", "row_ends", "switches", "minimal_spacing_m"} & set(t)
    assert "rip_length_m" not in k.read_gpkg(p.path_of.pattern, "rows").columns
    u = row_fingerprint(p)
    assert (len(u["rows"]), round(sum(x[1] for x in u["rows"]), 2), u["headland_m2"],
            u["wedge_m2"]) == (29, 7401.46, 15642.0, 40127.0)
    assert hashlib.sha256(json.dumps(u, sort_keys=True).encode()).hexdigest() == OFF_FINGERPRINT


@pytest.fixture
def tree_row_rip(project):
    """All three switches on (foreign spacing 12.5 m), steps 05–06 and 07.
    Returns (project, exit code of draw_bundles, exit code of measure_rows)."""
    p = bundle_input(project, **SWITCHES)
    draw_code = run_it(p, "draw_bundles")
    measure_input_bundle(p)
    return p, draw_code, run_it(p, "measure_rows")


def test_tree_row_crosses_valley_rip_breaks(tree_row_rip):
    """The tree row crosses the valley line also at a wrong-direction crossing, the rip is
    interrupted there: some tree row meets the valley axis at a point farther than 10 m from its own
    rip, and the `no_rip` layer marks it with reason `valley_crossing`."""
    p, draw_code, _ = tree_row_rip
    assert draw_code == 0
    row_line = k.read_gpkg(p.path_of.pattern, "rows")
    rip = k.read_gpkg(p.path_of.pattern, "rips")
    no_rip_layer = k.read_gpkg(p.path_of.pattern, "no_rip")
    valley = k.level_geom(VALLEY)
    crossing_count = 0
    for r in row_line.itertuples():
        x = r.geometry.intersection(valley)
        if x.is_empty:
            continue
        own = shapely.union_all(list(rip[rip["row_id"] == r.id].geometry))
        for pt in getattr(x, "geoms", [x]):
            if own.is_empty or pt.distance(own) > 10.0:
                crossing_count += 1
                assert no_rip_layer[(no_rip_layer["row_id"] == r.id)].geometry.distance(pt).min() < 1e-6
    assert crossing_count >= 1
    assert "valley_crossing" in set(no_rip_layer["reason"])
    t = report(p)["plan"]["tree_row_rip"]
    assert t["tree_row_without_rip_length_m_by_reason"]["valley_crossing"] > 0
    assert t["rip_bad_valley_crossing_count"] == 0 and t["rip_sloping_to_valley_segment_count"] == 0
    assert t["tree_row_length_m"] == pytest.approx(t["rip_length_m"]
                                               + t["tree_row_without_rip_length_m"], abs=0.5)
    assert sum(t["tree_row_without_rip_length_m_by_reason"].values()) == pytest.approx(
        t["tree_row_without_rip_length_m"], abs=0.5)


def test_rip_lies_on_tree_row(tree_row_rip):
    """Every rip runs on its own tree row (vertices within 1 cm), the `rip_length_m` field of the
    tree row is the length of its rips, and the rips of one tree row do not overlap."""
    p = tree_row_rip[0]
    row_line = {r.id: r for r in k.read_gpkg(p.path_of.pattern, "rows").itertuples()}
    rip = k.read_gpkg(p.path_of.pattern, "rips")
    assert len(rip) >= 1
    for r in rip.itertuples():
        f = row_line[r.row_id]
        assert r.block_id == f.block_id and int(r.k) == int(f.k)
        d = shapely.distance(f.geometry, shapely.points(shapely.get_coordinates(r.geometry)))
        assert float(d.max()) <= 0.01, r.id
    for sid, f in row_line.items():
        g = list(rip[rip["row_id"] == sid].geometry)
        assert f.rip_length_m == pytest.approx(sum(x.length for x in g), abs=0.01)
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                assert g[i].intersection(g[j]).length < 0.01


def test_rip_keeps_water_rules(tree_row_rip):
    """Step 07 measures the water rules on the rip pieces: all pass (no wrong valley crossing,
    p90 ≤ 3%, max ≤ 6%), code 0; the tree row does have a wrong-direction valley crossing (it
    crosses the valley), and that does not fail the row."""
    p, _, measure_code = tree_row_rip
    assert measure_code == 0
    sm = k.read_gpkg(p.path_of.metrics, "rip_metrics_items")
    assert len(sm) == len(k.read_gpkg(p.path_of.pattern, "rips"))
    assert (sm["passed"] == 1).all() and (sm["valley_crossing_bad_count"] == 0).all()
    assert (sm["p90_pct"] <= 3.0 + 1e-9).all() and (sm["max_pct"] <= 6.0 + 1e-9).all()
    fs = report(p, "07-measure")["plan"]["tree_row_rip"]
    assert fs["tree_row_bad_valley_crossing_count"] >= 1 and fs["rip_valley_crossing_bad_count"] == 0
    assert fs["rip_without_water_error_count"] == fs["rip_passed_count"] == fs["rip_count"]


def test_foreign_spacing_12_5_m(tree_row_rip):
    """L3: at least 12.5 m between rows of two different bundles, at least row spacing − tolerance
    (24.5 m) within a bundle; step 07 measures the same pair rule (code 0)."""
    p, _, measure_code = tree_row_rip
    row_list = rows(p)
    for i, (sid, b, code_k, g) in enumerate(row_list):
        for sid2, b2, kk2, g2 in row_list[i + 1:]:
            limit_dist = 24.5 if b == b2 else WEDGE_MIN
            assert g.distance(g2) >= limit_dist - 1e-3, (sid, sid2)
    assert measure_code == 0
    spacing_report = report(p, "07-measure")["plan"]["bundle_row_spacing"]
    assert spacing_report["foreign_spacing_in_bundle_build"] is True and spacing_report["infill_row_tight_count"] == 0


def test_l3_without_wedge_min_is_an_error(project):
    """L3 uses bundle.wedge_min_spacing_m: if it is nan, exit code 1."""
    p = bundle_input(project, **{"bundle.foreign_spacing_in_bundle_build": True})
    assert run_it(p, "draw_bundles") == 1


@pytest.mark.parametrize("l1", [False, True])
def test_headland_stops_at_exclusion_between_samples(project, l1):
    p = project("b", config={"bundle.no_headland_beside_foreign_row": l1})
    P = draw_bundles.parameters(p.cfg)
    v = k.level_geom(LineString([(-200, 250), (200, 250)]))
    s, xy = k.resample_again(v, P.step)
    x, y = (xy[2] + xy[3]) / 2
    assert s[3] < P.turn_area
    slit = box(x - .05, y - 2, x + .05, y + 2)
    field = k.level_geom(box(-220, 10, 220, 490)).difference(slit)
    assert shapely.contains_xy(field, *xy.T).all()
    ctx = draw_bundles.Environment(p.surface, field, [], P)
    rows, turns, _ = draw_bundles.evaluate_row(ctx, [v], [draw_bundles.Status(P.tight, foreign=False)], [])
    assert len(rows) == 1 and len(turns) == 2
    assert all(g.disjoint(slit) for g in rows + turns)
    assert rows[0].bounds[0] >= x + P.turn_area


@pytest.mark.parametrize("mode", ["row", "infill", "new"])
def test_trimmed_segments_separate_the_two_headlands_at_one_exclusion(project, mode):
    p = project("b")
    P = draw_bundles.parameters(p.cfg)
    line = k.level_geom(LineString([(-200, 250), (200, 250)]))
    _, xy = k.resample_again(line, P.step)
    i = len(xy) // 2
    x, y = (xy[i] + xy[i+1]) / 2
    gap = Polygon([(x, y + 2.99), (x - 5, y + 9), (x + 5, y + 9)])
    field = k.level_geom(box(-220, 10, 220, 490)).difference(gap).buffer(-3)
    assert shapely.contains_xy(field, *xy.T).all() and not field.covers(line)
    ctx = draw_bundles.Environment(p.surface, field, [], P)
    labels = []
    rows, turns, _ = draw_bundles.evaluate_row(ctx, [line], [draw_bundles.Status(P.tight, foreign=False)], labels)
    assert len(rows) == 2 and len(turns) == 4
    stat = {} if mode != "row" else None
    new = np.ones(len(xy), dtype=bool) if mode == "new" else None
    ends = [g for reason, g in draw_bundles._trimmed_segments(ctx, line, labels[0][1], stat=stat, new=new)
            if reason == "headland"]
    assert len(ends) == 4
    assert all(field.covers(g) for g in rows + ends)
    if stat is not None:
        assert stat["headland"] > 0 and stat["row_line"] > 0


def test_between_samples_uses_the_actual_trace():
    field = box(-1, -2, 11, 3).difference(box(4.9, .9, 5.1, 1.1))
    for height, split in [(0, False), (1, True), (2, False)]:
        line = LineString([(0, 0), (5, height), (10, 0)])
        xy = np.array([line.coords[0], line.coords[-1]])
        inside = np.ones(2, dtype=bool)
        runs = list(draw_bundles._free_runs(field, line, np.array([0., line.length]), xy, inside))
        assert runs == ([(0, 0), (1, 1)] if split else [(0, 1)])


def test_between_samples_keeps_both_ends_of_each_gap_in_order():
    x = np.arange(9, dtype=float)
    xy = np.column_stack((x, x*0))
    field = box(-1, -1, 9, 1).difference(shapely.union_all(
        [box(v + .45, -.5, v + .55, .5) for v in (1, 3, 4, 6)]))
    free = np.ones(len(x), dtype=bool)
    assert list(draw_bundles._free_runs(field, LineString(xy), x, xy, free)) == [
        (0, 1), (2, 3), (4, 4), (5, 6), (7, 8)]


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("location, extra_turn", [(-.5, False), (.5, True), (1.2, True), (1.85, True)])
def test_exclusion_between_bundles_needs_a_turn_even_inside_clearance(project, reverse, location, extra_turn):
    p = project("b", config={"bundle.no_headland_beside_foreign_row": True})
    P = draw_bundles.parameters(p.cfg)
    line = k.level_geom(LineString([(-200, 250), (200, 250)]))
    _, xy = k.resample_again(line, P.step)
    # The first two samples already conflict with a foreign row. The third is free.
    base = draw_bundles.Status(1.6 * P.step)
    x, y = xy[0]
    base.add_to([LineString([(x, y-80), (x, y+80)])], [])
    if reverse:
        line = shapely.reverse(line)
    centre = x + location * P.step
    hole = box(centre - .05, y-2, centre + .05, y+2)
    field = k.level_geom(box(-220, 10, 220, 490))

    def layout(area):
        ctx = draw_bundles.Environment(p.surface, area, [], P)
        rows, turns, _ = draw_bundles.evaluate_row(ctx, [line], [base, draw_bundles.Status(P.tight, foreign=False)], [])
        assert len(rows) == 1
        return rows[0], turns

    plain, original = layout(field)
    row, turns = layout(field.difference(hole))
    assert len(original) == 1 and len(turns) == 1 + int(extra_turn)
    if extra_turn:
        assert plain.length - row.length == pytest.approx(P.turn_area, abs=P.step)
    else:
        assert (row, turns) == (plain, original)


def test_nearer_inaccessible_row_does_not_hide_a_second_turning_space():
    area = box(-30, -30, 30, 30).difference(box(2, 2, 3, 3))
    approach = shapely.Point(0, 0)
    foreign = draw_bundles.Status(6.)
    foreign.add_to([LineString([(4, 4), (4, 20)])], [])
    assert foreign.end_obstacle(approach, area) is None
    foreign.add_to([LineString([(6, 0), (7, 0)])], [])   # clearance itself is not a conflict
    assert foreign.end_obstacle(approach, area) is None
    foreign.add_to([LineString([(5, -3), (5, -20)])], [])
    assert foreign.end_obstacle(approach, area) == "foreign"


@pytest.mark.parametrize("reverse", [False, True])
def test_foreign_row_across_a_ditch_cannot_supply_turning_space(project, reverse):
    p = project("b", config={"bundle.no_headland_beside_foreign_row": True})
    P = draw_bundles.parameters(p.cfg)
    x, y = k.level_geom(LineString([(0, 250), (1, 250)])).coords[0]
    ditch = box(x, y-40, x+1., y+40)
    field = k.level_geom(box(-220, 10, 220, 490)).difference(ditch)
    foreign = draw_bundles.Status(6.)
    foreign.add_to([LineString([(x+5.5, y-25), (x+5.5, y+25)])], [])
    # On the left bank the nearest free station is 1.5 m before the ditch.
    line = LineString([(x-161.5, y), (x+.5, y)])
    ctx = draw_bundles.Environment(p.surface, field, [], P)
    rows, turns, _ = draw_bundles.evaluate_row(ctx, [shapely.reverse(line) if reverse else line],
                                                [foreign, draw_bundles.Status(P.tight, foreign=False)], [])
    assert len(rows) == 1 and len(turns) == 2
    assert rows[0].distance(ditch) >= P.turn_area


@pytest.mark.parametrize("occupied_station", [False, True])
def test_clearance_can_end_before_a_narrow_exclusion_in_the_same_step(project, occupied_station):
    p = project("b", config={"bundle.no_headland_beside_foreign_row": True})
    P = draw_bundles.parameters(p.cfg)
    line = k.level_geom(LineString([(-200, 250), (200, 250)]))
    _, xy = k.resample_again(line, P.step)
    x, y = xy[2]
    # The free row starts at x. Heading back towards x-2, the first clearance
    # ends before x-1.2. Only the optional second one reaches the next station.
    occupied = draw_bundles.Status(6.)
    occupied.add_to([LineString([(x-.5, y+5.997), (x-.5, y+50)])], [])
    if occupied_station:
        occupied.add_to([LineString([(x-2, y-5.997), (x-2, y-50)])], [])
    field = k.level_geom(box(-220, 10, 220, 490)).difference(box(x-1.4, y-1, x-1.2, y+1))
    ctx = draw_bundles.Environment(p.surface, field, [], P)
    rows, turns, _ = draw_bundles.evaluate_row(ctx, [line], [occupied, draw_bundles.Status(P.tight, foreign=False)], [])
    assert len(rows) == 1 and len(turns) == 1


@pytest.mark.parametrize("l1, expected_beside_foreign", [(False, 2), (True, 0)])
def test_l1_headland_only_at_boundary(project, l1, expected_beside_foreign):
    """L1 (unit test on the flat `b` surface): a foreign row at right angles splits the contour row
    into two runs. Off, all four run ends get a headland (two beside the foreign row); on, the two
    ends beside the foreign row do not, the two at the workable area boundary do."""
    import draw_bundles
    p = project("b", config={"bundle.no_headland_beside_foreign_row": l1})
    P = draw_bundles.parameters(p.cfg)
    workable = k.level_geom(box(-220, 10, 220, 490))
    ctx = draw_bundles.Environment(p.surface, workable, [], P)
    base = draw_bundles.Status(P.tight)
    foreign = k.level_geom(LineString([(0, 150), (0, 350)]))
    base.add_to([foreign], [])
    v = k.contour_through_point(p.surface, *k.level_coords(0.0, 250.0))
    labels = []
    d, fsv, _ = draw_bundles.evaluate_row(ctx, [v], [base, draw_bundles.Status(P.tight, foreign=False)],
                                     labels)
    assert len(d) == 2
    boundary = workable.boundary
    # the run end is on the sampling grid: at most two steps off
    beside_ends = [g for g in fsv if g.distance(foreign) < P.tight + 2 * P.step + 1.0]
    boundary_ends = [g for g in fsv if g.distance(boundary) <= 2 * P.step]
    assert len(beside_ends) == expected_beside_foreign
    assert len(boundary_ends) == 2
    # the row end beside the foreign row: on, it reaches the run end (row spacing − tolerance + grid)
    end = min(min(x.boundary.geoms[0].distance(foreign), x.boundary.geoms[1].distance(foreign))
              for x in d)
    if l1:
        assert end <= P.tight + 2 * P.step
    else:
        assert end >= P.tight + P.turn_area


# --- L1 after the trim, headland collision, rip trim at a valley crossing ----------------------

def _row_to_trim(P, out0, wide_x):
    """A 200 m straight row (local x = 0…200, y = 0) as input of the post-measurement trim: its start
    is an L1 end without a headland (out0: the outward line, the first point is the row start), the
    spacing within the bundle is wide (`spacing_wide`) at the points wide_x, elsewhere there is no
    facing row."""
    g = k.level_geom(LineString([(0, 0), (200, 0)]))
    n = int(200 // P.step)
    sp = np.linspace(0.0, 200.0, n + 1)
    adj = np.full((n + 1, 2), np.nan)
    for x in wide_x:
        adj[np.abs(sp - x) < 1e-9, 0] = P.wide + 5.0
    out0 = np.array([k.level_coords(x, y) for x, y in out0])
    return {"bundle": "K1", "k": 0, "geom": g, "l1_end": [out0, None], "reasons": [],
            "m": {"crossings": [], "segments": []}, "adj": adj,
            "tight": np.zeros(n + 1, dtype=bool), "id": "K1-k0"}


@pytest.mark.parametrize("out0, foreign, expected", [
    ([(0, 0), (-6, 0)], None, "headland"),           # 6 + 16 m ≥ headland (20 m): open land
    ([(0, 0)], None, "none"),                       # 0 + 16 m < 20 m: stays an L1 end
    ([(0, 0), (-6, 0)], [(-30, 10), (5, 10)], "collides")])   # the headland would hit a foreign row
def test_l1_headland_after_trim(project, out0, foreign, expected):
    """L1 after the post-measurement trim (synthetic case): the row start is an L1 end without a
    headland (the foreign row closed the run 6 m before the end, or right at it); the trim (wide
    spacing at the start, ± `bundle.trimmed_m`) moves the end 16 m inwards. If the end is then more
    than one headland length (20 m) from the run end, it ends in open land: it gets a headland that
    lies on the outward line of the end and touches the row end; if it is not that far, it stays
    without a headland; if the headland would come closer than row spacing − tolerance to a foreign
    row, no headland is made and the row gets `turn_area_conflict` (steps 05–06 then exit with
    code 2)."""
    import draw_bundles
    p = project("b", config={"bundle.no_headland_beside_foreign_row": True})
    P = draw_bundles.parameters(p.cfg)
    assert P.turn_area == pytest.approx(20.0) and P.trimmed == pytest.approx(15.0)
    stat = {"length_m": 0.0, "reason_row_count": {}}
    new, _ = draw_bundles.postcut_trim([_row_to_trim(P, out0, [0.0])], P, stat)
    assert len(new) == 1
    s = {**new[0], "id": "K1-k0"}
    front_end = Point(s["geom"].coords[0])
    assert front_end.distance(k.level_geom(Point(16, 0))) < 1e-6
    rows_ = [s]
    if foreign:
        rows_.append({"bundle": "K2", "k": 0, "geom": k.level_geom(LineString(foreign)),
                       "id": "K2-k0"})
    fs = draw_bundles.l1_headland_postprocess(rows_, [], P, infill_row=False)
    if expected == "headland":
        assert len(fs) == 1 and fs[0][0] is s and not s.get("turn_area_conflict")
        g = fs[0][1]
        assert g.distance(front_end) < 1e-6
        x0, y0, x1, y1 = g.bounds
        hx, hy = k.level_coords(-4.0, -P.row_spacing / 2)
        vx, vy = k.level_coords(16.0, P.row_spacing / 2)
        assert (x0, y0, x1, y1) == pytest.approx((hx, hy, vx, vy), abs=1e-6)
        assert s["l1_end"][0] is None
        # the row end class after the trim is headland
        recs, _ = draw_bundles.row_ends(rows_, [g], k.level_geom(box(-220, -100, 220, 100)), P)
        assert recs[0]["class_id"] == "headland"
    elif expected == "none":
        assert fs == [] and not s.get("turn_area_conflict")
        assert LineString(s["l1_end"][0]).length == pytest.approx(16.0)
    else:
        assert fs == [] and s.get("turn_area_conflict") is True


def test_l1_colliding_headland_exits_2(project, monkeypatch):
    """If the headland of a row end moved into open land by the trim would collide
    (`turn_area_conflict`), steps 05–06 exit with code 2, the row fails with `headland_collides`, and
    the report names the row (here a wrapper of the function signals the collision on the first
    row)."""
    import draw_bundles
    original = draw_bundles.l1_headland_postprocess

    def flagger(rows_, turn_areas, P, infill_row):
        output = original(rows_, turn_areas, P, infill_row)
        if not infill_row:
            rows_[0]["turn_area_conflict"] = True
        return output

    monkeypatch.setattr(draw_bundles, "l1_headland_postprocess", flagger)
    p = bundle_input(project, **SWITCHES)
    assert run_it(p, "draw_bundles") == 2
    mark = report(p)
    faulty = [s["id"] for s in mark["rows"] if "headland_collides" in s["reasons"]]
    assert len(faulty) == 1
    assert mark["plan"]["row_ends"]["post_trim_headland_conflicting_rows"] == faulty


def test_valley_crossing_trim_on_valley_side(project):
    """Post-measurement trim of the rip at a wrong valley crossing (synthetic case, crossing at 100 m
    along the row): on the side sloping towards the valley (backwards) the rip end is at least
    `metrics.axis_distance_m` + one step from the crossing, on the correct side ± `bundle.trimmed_m`;
    the tree row does not change."""
    import draw_bundles
    p = project("b", config={"bundle.separate_tree_row_and_rip": True})
    P = draw_bundles.parameters(p.cfg)
    g = k.level_geom(LineString([(0, 0), (200, 0)]))
    n = int(200 // P.step)
    x = {"type_name": "valley", "s_m": 100.0, "bad": True,
         "outward_backward_pct": -0.5, "outward_forward_pct": 0.5}
    s = {"bundle": "K1", "k": 0, "geom": g, "rip": [(0.0, 200.0)],
         "rip_metrics_list": [{"crossings": [x], "segments": []}], "rip_reasons": [["valley_crossing"]],
         "reasons": [], "adj": np.full((n + 1, 2), np.nan), "tight": np.zeros(n + 1, dtype=bool)}
    new, cut_rows, cut_rips = draw_bundles.postcut_trim_fs([s], P, {"length_m": 0.0, "reason_row_count": {}},
                                               {"length_m": 0.0, "reason_row_count": {}})
    assert len(new) == 1 and cut_rows == [] and new[0]["geom"].length == pytest.approx(200.0)
    curves = new[0]["rip"]
    assert [x for curve in curves for x in curve] == pytest.approx(
        [0.0, 100.0 - P.axis_line - P.step, 100.0 + P.trimmed, 200.0])
    assert 100.0 - curves[0][1] >= P.axis_line
    assert {o for _, o, _ in cut_rips} == {"postcut_rip_valley_crossing"}


def test_rip_end_not_on_side_sloping_to_valley(tree_row_rip):
    """At every valley crossing of a tree row where one side slopes towards the valley (the line at
    `metrics.axis_distance_m` from the crossing is not lower by more than the deadband, the design
    rule on the DEM), no rip end on that side is closer than `metrics.axis_distance_m` to the
    crossing along the tree row; the report counter is 0 too."""
    p = tree_row_rip[0]
    axis_dist = float(k.value(p.cfg, "metrics.axis_distance_m"))
    deadband_ratio = float(k.value(p.cfg, "metrics.deadband_percent")) / 100.0
    rip = k.read_gpkg(p.path_of.pattern, "rips")
    valley = [k.level_geom(VALLEY)]
    checked = 0
    for r in k.read_gpkg(p.path_of.pattern, "rows").itertuples():
        g = r.geometry
        ends = [g.project(Point(c)) for x in rip[rip["row_id"] == r.id].geometry
                 for c in (x.coords[0], x.coords[-1])]

        def z(s_):
            q = g.interpolate(s_)
            return float(p.surface.z_xy(q.x, q.y))

        for s0 in k.crossings(g, valley):
            for mark in (-1.0, 1.0):
                s1 = s0 + mark * axis_dist
                if 0.0 <= s1 <= g.length and (z(s0) - z(s1)) / axis_dist < deadband_ratio:
                    checked += 1
                    assert all(not (-1e-6 <= mark * (e - s0) < axis_dist) for e in ends), (r.id, s0)
    assert checked >= 1
    assert report(p)["plan"]["tree_row_rip"]["rip_end_toward_valley_count"] == 0


# --- The water rule only flags (plough everywhere) ---------------------------------------------

@pytest.fixture
def plough_everywhere(project):
    """The three switches and `bundle.water_rule_flag_only` on, steps 05–06 and 07.
    Returns (project, exit code of draw_bundles, exit code of measure_rows)."""
    p = bundle_input(project, **SWITCHES, **{"bundle.water_rule_flag_only": True})
    draw_code = run_it(p, "draw_bundles")
    measure_input_bundle(p)
    return p, draw_code, run_it(p, "measure_rows")


def test_plough_everywhere_rip_is_whole_tree_row(plough_everywhere):
    """The rip runs on the whole tree row: every tree row has one rip with the same length and end
    points; the `no_rip` layer is empty, the report gives 0 m of tree row without rip."""
    p, draw_code, _ = plough_everywhere
    assert draw_code == 0
    row_line = {r.id: r.geometry for r in k.read_gpkg(p.path_of.pattern, "rows").itertuples()}
    rip = k.read_gpkg(p.path_of.pattern, "rips")
    assert sorted(rip["row_id"]) == sorted(row_line)
    for r in rip.itertuples():
        f = row_line[r.row_id]
        assert r.geometry.length == pytest.approx(f.length, abs=0.01)
        for a, b in ((r.geometry.coords[0], f.coords[0]), (r.geometry.coords[-1], f.coords[-1])):
            assert Point(a).distance(Point(b)) < 0.01
    assert len(k.read_gpkg(p.path_of.pattern, "no_rip")) == 0
    t = report(p)["plan"]
    assert t["switches"]["water_rule_flag_only"] is True
    assert t["tree_row_rip"]["tree_row_without_rip_length_m"] == pytest.approx(0.0, abs=0.05)


def test_plough_everywhere_rip_where_sloping_to_valley(plough_everywhere):
    """There is a rip also on the stretch sloping towards the valley (bad side of a wrong valley
    crossing): the flag length is positive in the reports of steps 05 and 07, and the
    `toward_valley` stretches of the `water_flags` layer run on the rip, beside the wrong crossing."""
    p = plough_everywhere[0]
    flag_report5 = report(p)["plan"]["tree_row_rip"]["water_flag"]
    flag_report7 = report(p, "07-measure")["plan"]["tree_row_rip"]["water_flag"]
    assert flag_report5["length_m"]["toward_valley"] > 0 and flag_report7["length_m"]["toward_valley"] > 0
    assert flag_report5["length_m"]["toward_valley"] == pytest.approx(flag_report7["length_m"]["toward_valley"], abs=1.0)
    flag_layer = k.read_gpkg(p.path_of.metrics, "water_flags")
    valley_lines_df = flag_layer[flag_layer["reason"] == "toward_valley"]
    assert len(valley_lines_df) >= 1
    rip = shapely.union_all(list(k.read_gpkg(p.path_of.pattern, "rips").geometry))
    valley = k.level_geom(VALLEY)
    for g in valley_lines_df.geometry:
        d = shapely.distance(rip, shapely.points(shapely.get_coordinates(g)))
        assert float(d.max()) <= 0.01
        assert g.distance(valley) < 1.0
    assert report(p)["plan"]["tree_row_rip"]["rip_bad_valley_crossing_count"] >= 1


def test_plough_everywhere_step07_code_0_with_flags(plough_everywhere, capsys):
    """Step 07 exits with code 0: the water reasons are flags and fail neither the row nor the rip
    (all `rip_metrics_items` pass, with empty reason), but the report says how many rip pieces
    would fail."""
    p, _, measure_code = plough_everywhere
    assert measure_code == 0
    sm = k.read_gpkg(p.path_of.metrics, "rip_metrics_items")
    assert (sm["passed"] == 1).all() and (sm["valley_crossing_bad_count"] >= 1).any()
    j7 = report(p, "07-measure")
    flag_only = j7["plan"]["tree_row_rip"]["water_flag"]
    assert flag_only["would_fail_rip_count"] >= 1 and "valley_crossing" in flag_only["reasons"]
    fs = j7["plan"]["tree_row_rip"]
    actual = len(sm) - flag_only["would_fail_rip_count"]
    assert fs["rip_without_water_error_count"] == actual < fs["rip_passed_count"]
    assert run_it(p, "measure_rows") == 0
    assert f"{actual}/{len(sm)} pieces without a water rule violation" in capsys.readouterr().out
    assert not any(o in s["reasons"] for s in j7["rows"]
                   for o in ("p90", "max", "valley_crossing", "correct_ratio"))
    assert all("flags" in x for s in j7["rows"] for x in s.get("rips", []))


def test_plough_everywhere_without_separate_rip_is_an_error(project):
    """`bundle.water_rule_flag_only` works only with a separate tree row and rip: without it exit
    code 1."""
    p = bundle_input(project, **{"bundle.water_rule_flag_only": True})
    assert run_it(p, "draw_bundles") == 1


def test_plough_everywhere_off_no_flags(tree_row_rip):
    """With `bundle.water_rule_flag_only` off (tree row and rip separate) there is no flag block and
    no `water_flags` layer; the report gives the switch as `false`."""
    p = tree_row_rip[0]
    t = report(p)["plan"]
    assert t["switches"]["water_rule_flag_only"] is False
    assert "water_flag" not in t["tree_row_rip"]
    assert "water_flag" not in report(p, "07-measure")["plan"]["tree_row_rip"]
    assert "water_flags" not in k.gpkg_layers(p.path_of.metrics)


# --- Straightening of the guideline (`bundle.straightness_m`) -----------------------------------

def wavy_line(length, amplitude=5.0):
    """A 1200 m line with 1 m steps, coordinates of projected size and one sine wave."""
    t = np.arange(1201.0)
    return np.column_stack([600000 + t, 200000 + amplitude * np.sin(2 * np.pi * t / length)])


@pytest.mark.parametrize("length, low, high", [(50, 0.0, 0.1), (200, 0.45, 0.55), (800, 0.95, 1.05)])
def test_straighten_removes_short_waves_only(length, low, high):
    """At a setting of 200 m a 50 m wave vanishes, a 200 m wave is halved and an 800 m wave stays
    (measured away from both ends)."""
    p = draw_bundles.straighten(wavy_line(length), False, 200.0)
    assert low <= np.abs(p[300:-300, 1] - 200000).max() / 5.0 <= high


@pytest.mark.parametrize("wave", [100.0, 800.0, np.inf])
def test_straighten_stays_on_the_keypoint(wave):
    """The line passes through the keypoint at every setting; at inf it is exactly straight."""
    point = (600413.0, 200004.0)
    p = draw_bundles.straighten(wavy_line(150), False, wave, point)
    assert LineString(p).distance(Point(point)) < 0.01
    if np.isinf(wave):
        assert LineString(p[[0, -1]]).hausdorff_distance(LineString(p)) < 1e-3


def test_straighten_closed_ring():
    """A ring stays closed at a finite setting (no kink where it closes) and never shrinks to a
    point; at inf it becomes its long axis, shifted onto the keypoint."""
    t = np.linspace(0, 2 * np.pi, 600, endpoint=False)
    p = np.column_stack([600000 + 150 * np.cos(t), 200000 + 60 * np.sin(t)])
    q = draw_bundles.straighten(p, True, 100.0)
    assert np.hypot(*(np.roll(q, -1, 0) - q).T).max() < 2.0 and np.abs(q - p).max() < 2.0
    assert np.ptp(draw_bundles.straighten(p, True, 5000.0)[:, 0]) > 250
    e = draw_bundles.straighten(p, True, np.inf)
    assert np.allclose(e[:, 1], 200000, atol=1e-3) and np.ptp(e[:, 0]) == pytest.approx(300, abs=1)
    e = draw_bundles.straighten(p, True, np.inf, (600000.0, 200060.0))
    assert np.allclose(e[:, 1], 200060, atol=1e-3)


def test_straighten_open_line_that_curves_back():
    """A hill contour cut open by the terrain edge gets the same long axis as the closed ring."""
    t = np.linspace(0.02, 2 * np.pi - 0.02, 600)
    for turn in (t, t + np.pi / 2):
        p = np.column_stack([600000 + 150 * np.cos(turn), 200000 + 80 * np.sin(turn)])
        q = draw_bundles.straighten(p, False, np.inf)
        assert np.ptp(q[:, 0]) > 290 and np.ptp(q[:, 1]) < 15
    line = wavy_line(150)
    assert draw_bundles.straighten(line, False, np.inf)[-1, 0] > 601000
    assert draw_bundles.straighten(line[::-1], False, np.inf)[-1, 0] < 600100


def test_workable_stretch():
    """The stretch covers the land, reaches a keypoint outside it, and widens a short touch."""
    v, area = LineString([(0, 0), (1000, 0)]), box(300, -10, 600, 10)
    assert draw_bundles.workable_stretch(v, area).bounds[::2] == pytest.approx((300, 600))
    assert draw_bundles.workable_stretch(v, area, (150, 0)).bounds[::2] == pytest.approx((150, 600))
    corner = box(490, 0, 510, 2000)    # touched over 20 m, √area = 200 m
    assert draw_bundles.workable_stretch(v, corner).bounds[::2] == pytest.approx((400, 600))


@pytest.mark.parametrize("straightness", [0.0, 100.0, 20000.0])
def test_straightening_a_straight_contour_changes_nothing(project, straightness):
    """On land that widens downhill the rows of a straight contour still reach both edges."""
    P = draw_bundles.parameters(project("b", config={"bundle.straightness_m": straightness}).cfg)
    land = Polygon([(-50, 0), (50, 0), (1000, -1000), (-1000, -1000)])
    guide = draw_bundles.smooth_guide(LineString([(-1200, -100), (1200, -100)]), P, land, (0, -100))
    row, = draw_bundles.shifted(guide, -800.0, P)
    assert row.intersection(land).length == pytest.approx(
        LineString([(-3000, -900), (3000, -900)]).intersection(land).length, abs=0.1)


def test_straight_parallel_rows(project):
    """Above 10 000 m every row is straight, the smallest spacing holds, the keyline guideline passes
    through the keypoint. The water rules only flag here: otherwise the steep straight keyline would
    be cut away."""
    p = bundle_input(project, **{**SWITCHES, "bundle.water_rule_flag_only": True,
                                 "bundle.straightness_m": 100000.0})
    assert run_it(p, "draw_bundles") in (0, 2)
    row_list = rows(p)
    assert len(row_list) >= 5
    for sid, _, _, g in row_list:
        assert g.length - Point(g.coords[0]).distance(Point(g.coords[-1])) < 0.01, sid
    assert np.nanmin(k.minimal_dists([g for *_, g in row_list], 1000.0)) >= WEDGE_MIN - 1e-3
    guides = k.read_gpkg(p.path_of.pattern, "guideline_lines")
    keyline = guides[guides["source"].str.startswith("keyline")]
    assert len(keyline) == 1
    assert keyline.geometry.iloc[0].distance(k.level_geom(Point(0, 330))) < 0.05


@pytest.mark.parametrize("straightness", [100.0, 20000.0])
def test_offset_of_a_slanted_straight_line_is_one_row(project, straightness):
    """Rounding noise must not split the offset rows, whatever the direction of the line."""
    P = draw_bundles.parameters(project("b", config={"bundle.straightness_m": straightness}).cfg)
    t = np.arange(-600.0, 601.0)
    for angle in np.radians(range(7, 360, 31)):
        line = LineString(np.column_stack([600400 + t * np.cos(angle), 200350 + t * np.sin(angle)]))
        guide = draw_bundles.smooth_guide(line, P, box(600000, 200000, 600800, 200700), (600400, 200350))
        assert [len(draw_bundles.shifted(guide, d, P)) for d in (-200, -25, 25, 200)] == [1, 1, 1, 1]


@pytest.mark.parametrize("value, expected", [(-1.0, 1), (float("nan"), 3)])
def test_straightness_bad_value(project, value, expected):
    assert run_it(bundle_input(project, **{"bundle.straightness_m": value}), "draw_bundles") == expected
