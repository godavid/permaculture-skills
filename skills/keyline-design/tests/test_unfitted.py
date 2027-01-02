"""Try removing local repairs once when the guide slope can change which drawing is better."""
import math

import pytest

import make_plan as m


def candidate(family, style, length=1000., risk=.09, used=("A", "B"), graded=False):
    name = family + (f"-{style}" if style else "") + ("-graded" if graded else "")
    rule = dict(m.CUT_FOR_WATER)
    if graded:
        rule.update(guidelines__skew_pct=m.TRIAL_SKEW_PCT)
    layout = dict(on_target_share=.3, closest_m=14., tolerance_m=.5, used_points=list(used))
    return dict(id=name, family=family, style=style, ok=True, rows=20, trees=200,
                length_m=length, risk_share=risk, rule=rule, layout=layout, title=family, about="")


@pytest.fixture
def matched(tmp_path, monkeypatch):
    project = m.Project(tmp_path)
    level = [candidate("water", "", risk=.12), candidate("water", "fitted", length=950., risk=.11)]
    water = candidate("water", "fitted", risk=.10, graded=True)
    other = candidate("unfitted", "", length=1010., graded=True)
    monkeypatch.setattr(m, "layout_checks", lambda p, trial: trial["layout"])
    return project, level, water, other


def compare(matched, monkeypatch, use="orchard"):
    project, level, water, other = matched
    calls = []

    def draw(p, a, family, rule, style):
        assert p is project and rule == water["rule"] and family == "unfitted"
        assert style == other["style"]
        calls.append(style)
        return other

    monkeypatch.setattr(m, "draw", draw)
    result = m.unfitted_trial(project, {"spacing": 24, "use": use}, level + [water], water)
    assert len(calls) == int(result is not None)
    return result


@pytest.mark.parametrize("base", ["", "smooth", "round"])
@pytest.mark.parametrize("loss", [True, False])
def test_keep_both_drawings_and_explain_lost_keypoints(matched, monkeypatch, base, loss):
    _, level, water, other = matched
    fitted = f"{base}-fitted" if base else "fitted"
    level[0]["style"] = other["style"] = base
    level[1]["style"] = water["style"] = fitted
    if loss:
        other["layout"]["used_points"] = ["B", "C"]
    report = compare(matched, monkeypatch)
    assert report is other and "skip_reason" not in report
    assert report["lost_points"] == (["A"] if loss else [])
    choice, note = m.recommend([water, other])
    assert choice == (water if loss else other)["id"]
    if loss:
        assert "all rows from A" in note and "all rows from A" in other["about"]
        assert "no rows from A" in other["title"]
    trials = m.attempts([water, other], [water, other])
    assert all(t["kept"] for t in trials)


@pytest.mark.parametrize("key", ["failed", "length", "risk", "wrong_style", "no_fit", "fixed", "retry", "level"])
def test_skip_without_two_comparable_level_drawings(matched, monkeypatch, key):
    project, level, water, _ = matched
    if key == "failed":
        level[0]["ok"] = False
    elif key == "length":
        level[1]["length_m"] = 949.99
    elif key == "risk":
        level[0]["risk_share"] = .2501
    elif key == "wrong_style":
        level[0]["style"] = "smooth"
    elif key == "no_fit":
        water["style"] = ""
    elif key == "fixed":
        project.fixed.add("guidelines.skew_pct")
    elif key == "retry":
        water["rule"].update(block__max_offset_shift_m=24)
    else:
        water["rule"] = m.CUT_FOR_WATER
    assert compare(matched, monkeypatch) is None


@pytest.mark.parametrize("change", [
    {"ok": False}, {"risk_share": .101}, {"length_m": 999.9}, {"length_m": math.inf},
    {"length_m": 1000., "risk_share": .10}, {"risk_share": math.nan}, {"trees": 199},
    {"closest_m": 13.999}, {"on_target_share": .299}, {"on_target_share": math.nan},
])
def test_no_trade_down_in_length_risk_or_spacing(matched, monkeypatch, change):
    _, _, water, other = matched
    (other["layout"] if set(change) <= other["layout"].keys() else other).update(change)
    trial = compare(matched, monkeypatch)
    assert trial["skip_reason"]
    assert not m.attempts([trial], [water])[0]["kept"]


def test_a_spacing_above_the_target_need_not_be_preserved(matched, monkeypatch):
    _, _, water, other = matched
    water["layout"]["closest_m"] = 29
    other["layout"]["closest_m"] = 23.5
    assert "skip_reason" not in compare(matched, monkeypatch)


def test_subsoiling_does_not_count_imaginary_trees(matched, monkeypatch):
    matched[-1]["trees"] = 199
    assert "skip_reason" not in compare(matched, monkeypatch, "subsoiling")


def test_extra_drawing_has_its_own_files_and_does_not_replace_the_default(tmp_path, monkeypatch):
    import plan_io
    from test_make_plan import site, terrain

    # The rank reversal is tested above. Reuse the accepted geometry here to exercise
    # the extra output path regardless of which style wins on this small test valley.
    def also_export(project, a, results, water):
        assert water["ok"]
        extra = m.draw(project, a, "unfitted", water["rule"], water["style"])
        assert extra["ok"]
        extra.update(layout=m.layout_checks(project, extra), lost_points=["V1-A1"])
        return extra

    terrain(tmp_path)
    monkeypatch.setattr(m, "unfitted_trial", also_export)
    out = tmp_path / "out"
    s = m.make(site(tmp_path, layout="water"), out, 2)
    saved = {p["family"]: p for p in s["plans"]}
    assert {"water", "gap", "unfitted"} <= saved.keys()
    assert plan_io.load(out).id == s["recommended"] != saved["unfitted"]["id"]
    assert "all rows from V1-A1" in s["recommendation"]
    for group in ("water", "gap", "unfitted"):
        plan = plan_io.load(out, group)
        assert plan.id == saved[group]["id"]
        assert saved[group]["stakes_ok"] and (out / "result" / f"{group}-stakes.csv").stat().st_size
        assert len(plan.rows) == saved[group]["rows"]
