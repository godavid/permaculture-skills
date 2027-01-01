"""An extra water layout with the target minimum checked across all groups."""
import pytest

import make_plan as m


SITE = {"width": 6., "spacing": 25.}


def water(distance=12.6):
    return dict(ok=True, style="smooth", rule={**m.CUT_FOR_WATER, "guidelines__skew_pct": .2},
                layout=dict(closest_m=distance, tolerance_m=.5))


@pytest.mark.parametrize("distance", [None, 24.5, 26.])
def test_no_trial_when_no_closer_neighbour(tmp_path, distance):
    project = m.Project(tmp_path)
    assert m.gap_trial(project, SITE, water(distance)) is None


def test_trigger_below_display_precision(tmp_path, monkeypatch):
    project = m.Project(tmp_path)
    monkeypatch.setattr(m, "draw", lambda *args: dict(id="gap", family="gap", ok=False))
    m.gap_trial(project, SITE, water(24.4999))
    assert "missed the minimum by less than 1 cm" in project.reasons[-1]


def test_keep_explicit_minimum_and_ignore_drafts(tmp_path):
    project = m.Project(tmp_path)
    assert m.gap_trial(project, SITE, None) is None
    assert m.gap_trial(project, SITE, {"ok": False}) is None
    project.fixed.add("bundle.wedge_min_spacing_m")
    assert m.gap_trial(project, SITE, water()) is None


@pytest.mark.parametrize("ok, count, distance, risk, kept", [
    (True, 2, 24.5, .25, True), (True, 2, None, .15, True),
    (False, 20, 26., .01, False), (True, 1, None, .01, False),
    (True, 4, 24.4999, .02, False), (True, 4, 24.6, .2501, False)])
def test_measure_again_before_publication(tmp_path, monkeypatch, ok, count, distance, risk, kept):
    project = m.Project(tmp_path)
    project.set("pattern.min_row_length_m", 40.)
    project.set("bundle.long_row_m", 150.)
    project.set("block.max_offset_shift_m", 400.)
    original = water()

    def draw(project, a, family, rule, style):
        assert (family, style) == ("gap", "smooth")
        actual = m.plan_settings(project, a, rule, style, a["spacing"])
        assert actual["bundle__wedge_min_spacing_m"] == 24.5
        assert actual["block__max_offset_shift_m"] == 25.
        assert actual["bundle__long_row_m"] == 80.
        assert actual["guidelines__skew_pct"] == .2
        return dict(id="gap-smooth-graded", family=family, rows=count, ok=ok, length_m=800.,
                    risk_share=risk, rule=rule, style=style)

    monkeypatch.setattr(m, "draw", draw)
    monkeypatch.setattr(m, "layout_checks", lambda p, trial: dict(closest_m=distance))
    extra = m.gap_trial(project, SITE, original)
    assert ("skip_reason" not in extra) == kept
    assert original == water()
    assert m.attempts([extra], [extra] if kept else [])[0]["kept"] == kept


def test_fixed_length_limits_remain_in_effect(tmp_path, monkeypatch):
    project = m.Project(tmp_path)
    for key, value in [("bundle.long_row_m", 170.), ("block.max_offset_shift_m", 100.)]:
        project.fixed.add(key)
        project.set(key, value)

    def draw(project, a, family, rule, style):
        settings = m.plan_settings(project, a, rule, style, a["spacing"])
        assert not {"bundle__long_row_m", "block__max_offset_shift_m"}.intersection(settings)
        return dict(id="gap", family=family, ok=False)

    monkeypatch.setattr(m, "draw", draw)
    assert m.gap_trial(project, SITE, water())["skip_reason"]
    assert "170 m" in project.reasons[-1] and "100 m" in project.reasons[-1]
