"""Evidence for selected flattenings, never transferred to a different candidate."""
import geopandas as gpd
import pytest
from shapely import Point

import make_plan as m


def evidence(tmp_path, profile, contour, later=None):
    project = m.Project(tmp_path)
    valley = gpd.GeoDataFrame([dict(id="V1", catchment_m2=30000, length_m=800)], geometry=[Point(3, 1)])
    items = []
    for name, height, flag in [("A1", profile, True), ("A2", later, False), ("B", contour, False)]:
        if height is None:
            continue
        strength = ("-" if contour is None or name == "A2" else "strong" if abs(profile-contour) <= 1 else "weak")
        items.append(dict(id="V1-" + name, valley_id="V1", type_name=name[0], rank=2 if name == "A2" else 1,
                          z_m=height, strength=strength, confluence=int(flag), at_mouth=0, on_workable_area=1,
                          ratio_r=.2, significant=True, gradient_above_pct=5., gradient_below_pct=1., geometry=Point(3, height)))
    points = gpd.GeoDataFrame(items)
    project.layer = lambda file, layer: valley if layer == "valley_main_lines" else points
    return project


@pytest.mark.parametrize("station, phrase, warning", [
    (120., "the same position", False),
    (122., "2.00 m downstream", False),
    (40., "80.00 m upstream", True),
    (None, "no usable break", True),
])
def test_window_evidence_follows_the_chosen_station_not_its_rank(tmp_path, station, phrase, warning):
    project = m.Project(tmp_path)
    project.decide("keypoints", ["V1-A2"])
    valley = dict(A=[dict(id="V1-A1", s_m=15.), dict(id="V1-A2", s_m=120.)],
                  A_windows=[dict(window_m=40., s_m=station), dict(window_m=60., s_m=117.5)])
    m.window_evidence(project, dict(valleys=[valley, dict(A=[])]))
    assert bool(project.warnings) is warning
    text, = project.reasons + project.warnings
    assert "V1-A2" in text and phrase in text and "2.50 m upstream" in text
    assert project.config["decisions"]["keypoints"]["value"] == ["V1-A2"]


def test_window_gap_does_not_imply_agreement(tmp_path):
    project = m.Project(tmp_path)
    project.decide("keypoints", ["V1-A1"])
    m.window_evidence(project, dict(valleys=[dict(A=[dict(id="V1-A1")], A_windows=None)]))
    assert not project.reasons and "missing heights" in project.warnings[0]


@pytest.mark.parametrize("area", [12500., None])
def test_drainage_follows_the_selected_automatic_point(tmp_path, area):
    project = evidence(tmp_path, 100., 100.5, 85.)
    points = project.layer("", "keypoint_candidates")
    points.loc[points.id == "V1-A1", "on_workable_area"] = 0
    profile = dict(valley_id="V1", A=[dict(id="V1-A1", contributing_area_m2=6000.),
                                      dict(id="V1-A2", contributing_area_m2=area)])
    m.choose_keypoints(project, {}, [profile])
    assert project.config["decisions"]["keypoints"]["value"] == ["V1-A2"]
    text = " ".join(project.reasons)
    assert "6,000" not in text
    if area is None:
        assert "m²" not in text
    else:
        assert "12,500 m² (1.25 ha) at V1-A2" in text
        assert "modelled" in text and "edges" in text


def test_profile_limit_explains_missing_automatic_point_once(tmp_path):
    project = evidence(tmp_path, 100., 99.)
    valleys = project.layer("", "valley_main_lines")
    valleys.loc[1] = ["V2", 20000., 180., Point(2, 1)]
    limit = "the 180 m profile is too short for two full gradient windows of 100 m each (200 m needed)"
    m.choose_keypoints(project, {}, [dict(valley_id="V2", A_window_limit=limit)])
    assert project.config["decisions"]["keypoints"]["value"] == ["V1-A1"]
    text = " ".join(project.reasons)
    assert text.count(limit) == 1 and "no clear flattening" not in text


def test_show_weak_agreement_at_a_confluence(tmp_path):
    project = evidence(tmp_path, 100., 97.75)
    m.choose_keypoints(project, {})
    assert project.config["decisions"]["keypoints"]["value"] == ["V1-A1"]
    note = " ".join(project.warnings)
    assert "V1-A1" in note and "V1-B" in note and "2.25 m" in note and "confluence" in note


@pytest.mark.parametrize("choice", ["V1-A1", "V1-B"])
def test_agreement_is_still_explained_for_an_expert_choice(tmp_path, choice):
    project = evidence(tmp_path, 100., 100.5)
    m.choose_keypoints(project, {"keypoints": [choice]})
    assert project.config["decisions"]["keypoints"]["value"] == [choice]
    text = " ".join(project.reasons)
    assert "V1-A1" in text and "V1-B" in text and "0.50 m" in text


def test_second_candidate_does_not_inherit_agreement(tmp_path):
    project = evidence(tmp_path, 100., 100.5, 85.)
    m.choose_keypoints(project, {"keypoints": ["V1-A2"]})
    text = " ".join(project.warnings)
    assert "V1-A2" in text and "0.50 m" not in text and "15.50 m" not in text


def test_missing_contour_comparison(tmp_path):
    project = evidence(tmp_path, 100., None)
    m.choose_keypoints(project, {})
    text = " ".join(project.warnings).lower()
    assert "v1-a1" in text and "contour" in text


def test_contour_without_profile_and_unselected_confluence(tmp_path):
    project = evidence(tmp_path, 100., 99.)
    layer = project.layer
    project.layer = lambda file, name: layer(file, name).query("id != 'V1-A1'")
    m.choose_keypoints(project, {"keypoints": ["V1-B"]})
    text = " ".join(project.warnings)
    assert "V1-B" in text and "profile" in text and "confluence" not in text
