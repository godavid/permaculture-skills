"""Which drawn plan takes in the most water as soil moisture and slot effects vary?"""
import pytest

import compare_plans as c


def report(north, south=None, *, residual=0., omit=()):
    def plan(name, totals, off):
        cases = {}
        for key, total in zip(("moist", "moist-slot", "wet", "wet-slot", "moist-none", "wet-none"),
                              (*totals, 10., 20. + off), strict=True):
            if (name, key) not in omit:
                cases[key + ".storm"] = dict(infiltration_m3=total, subsoiling_m=0., outflow_m3=0.,
                                               lower_quarter_mm=0., cv=0., peak_l_s=0.)
        return dict(id=name, cases=cases)

    plans = [plan("untreated", (40, 30, 20, 10), 0.), plan("a", north, residual)]
    if south is not None:
        plans.append(plan("b", south, 0.))
    return c.table(dict(area_m2=1000, cell_m=1, plans=plans), {"a": "North", "b": "South (draft)"}, "loam", 40, 60)


@pytest.mark.parametrize("lead", [.01, .001])
def test_same_plan_leads_even_when_untreated_takes_in_more(lead):
    north = (30, 20, 10, 5)
    text = report(north, [total + lead for total in north], residual=.0004)
    assert "South (draft) leads in both main runs and both runs with the slot alone." in text


@pytest.mark.parametrize("south", [(2, 4, 2, 4), (2, 2, 4, 4), (2, 2, 2, 4)])
def test_lead_changes_with_slot_or_soil(south):
    text = report((3, 3, 3, 3), south)
    assert "The lead changes." in text
    assert "Moist soil, main run — North" in text
    assert "Wet soil, slot alone — South (draft)" in text
    assert "leads in both" not in text


@pytest.mark.parametrize("other", [3.00049, 3.00051, 3.0001])
def test_tie_or_gap_below_table_precision(other):
    text = report((3, 3, 3, 3.00049), (2, 2, 2, other))
    assert "No plan leads outright in all four runs." in text
    assert "Wet soil, slot alone — tie" in text
    assert "leads in both" not in text


def test_one_plan_and_failed_control_do_not_establish_a_lead():
    assert "Only one plan was drawn." in report((3, 3, 3, 3))
    text = report((3, 3, 3, 3), (2, 2, 2, 2), residual=.0006)
    assert "Check the runs with both effects off before ranking the plans." in text
    assert "leads in both" not in text


def test_no_comparison_without_all_controls():
    for omit in ([("b", "wet-none")], [(name, state + tag) for name in ("untreated", "a", "b")
                                        for state in c.EMPTY_PORES for tag in ("-slot", "-none")]):
        assert "Total infiltration among drawn plans" not in report((3, 3, 3, 3), (2, 2, 2, 2), omit=omit)
