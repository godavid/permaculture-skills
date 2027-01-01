"""A design spacing and a chosen keypoint describe the intention. Measure the rows that survived."""
import json

import geopandas as gpd
import pytest
from shapely import LineString, box

import make_plan as m


def layout(tmp_path, rows, exclusions=()):
    project = m.Project(tmp_path)
    project.decide("keypoints", ["V1-A1", "V2-A1"])
    layers = {
        "rows": gpd.GeoDataFrame({"block_id": [f"K{i}" for i in range(len(rows))]}, geometry=rows),
        "guideline_lines": gpd.GeoDataFrame({"id": ["K0", "K1", "K2", "K9"],
                                           "source": ["keyline V1-A1", "contour", "contour (long)", "keyline V2-A1"]},
                                          geometry=[None] * 4),
        "excluded_areas": gpd.GeoDataFrame(geometry=list(exclusions))}
    project.layer = lambda file, name: layers[name]
    return m.layout_checks(project, {"id": "water", "spacing_m": 25.})


def straight(y, n=100):
    return LineString([(0, y), (n, y)])


def test_count_neighbours_in_other_bundles_and_only_retained_rows(tmp_path):
    result = layout(tmp_path, [straight(0), straight(13), straight(38, 50)])
    assert result["closest_m"] == pytest.approx(13)
    assert result["on_target_share"] == pytest.approx(.2, abs=.015)
    assert result["from_guides_m"] == pytest.approx(100)
    assert result["used_points"] == ["V1-A1"]
    assert result["unused_points"] == ["V2-A1"]


def test_count_pinches_at_the_ends_separately_from_facing_distances(tmp_path):
    result = layout(tmp_path, [straight(0), LineString([(105, 0), (205, 0)])])
    assert result["closest_m"] == pytest.approx(5)
    assert result["unmeasured_share"] == 1
    assert result["on_target_share"] == 0


def test_unmeasured_areas_are_visible_and_do_not_count_as_passing(tmp_path):
    result = layout(tmp_path, [straight(0), straight(25.1)], [box(-10, 10, 110, 15)])
    assert result["unmeasured_share"] == 1
    assert result["on_target_share"] == 0
    assert result["closest_m"] == pytest.approx(25.1)
    result = layout(tmp_path, [straight(0)])
    assert result["unmeasured_share"] == 1
    assert result["closest_m"] is None
    json.dumps(result, allow_nan=False)
