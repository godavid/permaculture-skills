"""A setback is a minimum at both rows, including across groups and at row ends."""
from itertools import combinations
import json

import pyogrio
import pytest

import make_plan as m
from test_make_plan import site, terrain


SITE = {"boundary": "field.geojson", "machine": {"width_m": 4}, "row_spacing_m": 20}


@pytest.mark.parametrize("bad", [True, False, -1, -1e-9, "3", float("inf"), float("nan"), 101])
def test_bad_setback(bad):
    with pytest.raises(m.SiteError, match="row_setback_m"):
        m.answers(dict(SITE, row_setback_m=bad))


def test_zero_keeps_existing_answers():
    assert m.answers(SITE) == m.answers(dict(SITE, row_setback_m=0))


def test_allow_for_both_edges_in_default_spacing():
    a, why = m.answers(dict(SITE, row_spacing_m=None, row_setback_m=2))
    assert a["spacing"] == 5 * 4 + 2 * 2
    assert any("at least 8 m between centres" in note for note in why)


def test_default_orchard_spacing_allows_for_spacing_tolerance():
    a, why = m.answers({"boundary": "field.geojson", "use": "orchard", "machine": {"width_m": 5}, "row_setback_m": 3.5})
    assert a["spacing"] == 12.5
    assert any("spacing tolerance" in note for note in why)


def test_default_spacing_uses_the_tolerance_that_the_expert_set():
    land = {"boundary": "field.geojson", "use": "orchard", "machine": {"width_m": 5}, "row_setback_m": 3.5}
    a, why = m.answers(dict(land, expert={"settings": {"metrics.row_spacing_tol_m": 1.0}}))
    assert a["spacing"] == 13.0 and m.bundle_gap(a, a["spacing"], 1.0) == a["spacing"] - 1.0
    assert any("the 1 m spacing tolerance" in note for note in why)
    for bad in ("1", True, -1, float("nan")):
        with pytest.raises(m.SiteError, match="row_spacing_tol_m"):
            m.answers(dict(land, expert={"settings": {"metrics.row_spacing_tol_m": bad}}))


def test_raise_only_the_smaller_minimum(tmp_path):
    a, _ = m.answers(dict(SITE, row_setback_m=3.5))
    project = m.Project(tmp_path)
    for spacing, expected in [(20, 11), (24, 12)]:
        changes = m.plan_settings(project, a, m.CUT_FOR_WATER, "fitted", spacing)
        assert changes["bundle__wedge_min_spacing_m"] == expected
    strict = dict(m.CUT_FOR_WATER, bundle__wedge_min_spacing_m=19.5)
    assert m.plan_settings(project, a, strict, "", 20)["bundle__wedge_min_spacing_m"] == 19.5


@pytest.mark.parametrize("setback, fixed, message", [
    (3.5, 10.9, "at least 11 m"),
    (3.5, "no", "bundle.wedge_min_spacing_m"),
    (10, 25, "wider plan cannot leave 24 m"),
    (3.5, 24, "bundle.wedge_min_spacing_m"),
])
def test_conflicting_request_before_reading_terrain(tmp_path, setback, fixed, message):
    file = site(tmp_path, row_spacing_m=20, row_setback_m=setback,
                expert={"settings": {"bundle.wedge_min_spacing_m": fixed}})
    with pytest.raises(m.SiteError, match=message):
        m.make(file, tmp_path / "out", 1)
    assert not (tmp_path / "out/result").exists()


@pytest.mark.parametrize("fixed", [{}, {"bundle.water_rule_flag_only": True}])
def test_only_the_wider_plan_fits(tmp_path, fixed):
    terrain(tmp_path)
    file = site(tmp_path, row_setback_m=10, expert={"settings": fixed})
    folder = tmp_path / "out"
    assert m.main([str(file), "--out", str(folder), "--workers", "2"]) == (2 if fixed else 0)
    result = json.loads((folder / "result/plan.json").read_text(encoding="utf-8"))
    wide, = result["plans"]
    assert wide["family"] == "wide"
    assert "better of the two initial layouts" not in wide["about"]
    assert ("Long rows" if fixed else "Water first") in wide["about"]
    assert "better of the two initial layouts" not in (folder / "result/map.html").read_text(encoding="utf-8")
    if fixed:
        assert wide["risk_share"] > m.TOO_RISKY and result["recommended"] is None
    else:
        assert wide["id"] == result["recommended"]
    assert all(r["family"] == "wide" or r["skip_reason"] for r in result["attempts"])
    assert wide["spacing_m"] == 28 and result["answers"]["row_setback_m"] == 10
    assert wide["ok"] and wide["stakes_ok"]
    rows = pyogrio.read_dataframe(folder / "result/wide-plan.gpkg", layer="rows")
    minimum = min(x.distance(y) for x, y in combinations(rows.geometry, 2))
    assert minimum == pytest.approx(wide["layout"]["closest_m"])
    assert minimum >= 4 + 2 * 10 - 1.e-6
    assert wide["layout"]["free_width_m"] == pytest.approx(minimum - 20)
    assert f"{minimum - 20:.3f} m between protected strips" in (folder / "result/map.html").read_text(encoding="utf-8")
    config = m.k.load_config(folder / "config" / f"{wide['id']}-stakes.toml")
    assert m.k.value(config, "bundle.wedge_min_spacing_m") == 24
    assert "at least 24 m between centres" in (folder / "result/map.html").read_text(encoding="utf-8")


def test_no_machine_keeps_room_on_both_sides():
    a, notes = m.answers(dict(SITE, machine="none", row_setback_m=3.5))
    assert m.required_gap(a) == 8
    assert not any("only need" in line for line in notes)


def test_machine_edge_stays_clear_on_inter_row_passes(tmp_path):
    terrain(tmp_path)
    # A request of exactly 4.8 m must not conflict with 3.2 + 2 * 0.8.
    file = site(tmp_path, machine={"width_m": 3.2, "turning_radius_m": 4}, row_setback_m=.8,
                expert={"settings": {"bundle.wedge_min_spacing_m": 4.8}}, rip_between_rows_m=7)
    folder = tmp_path / "out"
    result = m.make(file, folder, 2)
    tested = 0
    for info in result["plans"]:
        # This close spacing can fail the headland check. Even draft passes must respect the setback.
        if not info["ok"]:
            assert not (folder / "result" / f"{info['family']}-stakes.csv").exists()
        plan = folder / "plans" / info["id"]
        rows = pyogrio.read_dataframe(plan / "pattern.gpkg", layer="rows")
        passes = pyogrio.read_dataframe(plan / "passes.gpkg", layer="passes")
        assert min(x.distance(y) for x in rows.geometry for y in passes.geometry) >= 2.4 - 1e-6
        summary = json.loads((plan / "summary.json").read_text(encoding="utf-8"))
        assert summary["passes"]["row_setback_m"] == .8
        tested += len(passes)
    assert tested > 0


def test_only_wider_layout_tried_reports_its_actual_failure(tmp_path):
    terrain(tmp_path)
    file = site(tmp_path, row_spacing_m=24, row_setback_m=10, rip_between_rows_m=28)
    with pytest.raises(m.SiteError) as error:
        m.make(file, tmp_path / "out", 1)
    message = str(error.value)
    assert "cannot fit the minimum spacing" not in message
    assert "pass" in message.lower() or "spacing" in message.lower()
