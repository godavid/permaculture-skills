"""Long profiles drawn directly from the two step 03 tables."""
from xml.etree import ElementTree as ET

import pandas as pd
import pytest

from valley_profiles import profiles


def points(*rows):
    return pd.DataFrame(rows, columns=["valley_id", "id", "type_name", "s_m", "z_m"])


def samples(*rows):
    return pd.DataFrame(rows, columns=["valley_id", "s_m", "z_m"])


def test_first_sample_below_the_head_discloses_missing_heights():
    peak = points(("V1", "V1-A1", "A", 8, 100))
    data = samples(("V1", 6, 102), ("V1", 8, 100), ("V1", 10, 99))
    assert "6.0 m from the head. The upper reach is missing." in profiles(peak, data, 2)
    assert "upper reach is missing" not in profiles(peak, data.assign(s_m=[0, 2, 4]), 2)


def test_tail_includes_head_extension_and_allows_for_json_rounding():
    peak = points(("V1", "V1-A1", "A", 8, 100))
    data = samples(("V1", 0, 102), ("V1", 8, 100), ("V1", 10, 99))
    valley = dict(valley_id="V1", length_m=10, valley_head_extension_m=4)
    assert "lower reach is missing up to 14.0 m" in profiles(peak, data, 2, [valley])
    valley.update(length_m=6.0001)
    assert "lower reach is missing" not in profiles(peak, data, 2, [valley])


def test_only_selected_valleys_at_actual_stations():
    data = samples(("V1", 85, 100), ("V2", 0, 999), ("V1", 5, 110), ("V1", 25, 102))
    # B is halfway between the last two irregularly spaced samples.
    doc = ET.fromstring(profiles(points(("V1", "V1-B", "B", 55, 101)), data, 60))
    assert doc.tag == "details" and "V1-B" in "".join(doc.find("summary").itertext())
    assert "V2" not in ET.tostring(doc, encoding="unicode")
    svg = doc.find(".//svg")
    assert svg.get("role") == "img"
    assert "V1-B (type B), 55.0 m downhill, 101.0 m elevation" in svg.get("aria-label")
    assert "different scales" in doc.find("p").text
    line = svg.find("polyline")
    (x0, y0), (x1, y1), (x2, y2) = [map(float, pair.split(",")) for pair in line.get("points").split()]
    assert x0 < x1 < x2 and y0 < y1 < y2
    assert (x1 - x0) / (x2 - x0) == pytest.approx(.25)
    assert (y1 - y0) / (y2 - y0) == pytest.approx(.8)
    mark = svg.find("circle")
    assert float(mark.get("cx")) == pytest.approx((x1 + x2) / 2)
    assert float(mark.get("cy")) == pytest.approx((y1 + y2) / 2)


def test_close_points_share_a_profile_but_have_distinct_labels():
    chosen = points(("V1", "V1-B", "B", 51, 104.9), ("V2", "V2-A1", "A", 15, 100),
                    ("V1", "V1-A1", "A", 50, 105))
    data = samples(("V1", 0, 110), ("V1", 100, 100), ("V2", 15, 100))
    doc = ET.fromstring("<main>" + profiles(chosen, data, 100) + "</main>")
    first, second = doc.findall("details")
    assert "1. V1-A1 · 2. V1-B" in "".join(first.find("summary").itertext())
    assert [el.text for el in first.findall(".//circle/title")] == ["V1-A1", "V1-B"]
    labels = [el.get("x") for el in first.findall(".//text") if el.text in ("V1-A1", "V1-B")]
    assert len(set(labels)) == 2
    assert "Only one elevation sample" in second.find("p").text


@pytest.mark.parametrize("data", [None, pd.DataFrame(), samples(("V1", 0, float("nan")))])
def test_no_data(data):
    assert profiles(None, data, 1) == profiles(pd.DataFrame(), data, 1) == ""
    doc = ET.fromstring(profiles(points(("V1", "V1-A1", "A", 5, 110)), data, 1))
    assert doc.find(".//svg") is None
    assert "No elevation samples" in doc.find("p").text
    assert "5.0 m downhill, 110.0 m elevation" in doc.find("p").text


@pytest.mark.parametrize("missing", [[], [("V1", 2, None)], [("V1", 2, float("inf"))]])
def test_never_connect_across_missing_heights(missing):
    data = samples(("V1", 0, 103), ("V1", 1, 102), *missing, ("V1", 3, 100), ("V1", 4, 99))
    html = profiles(points(("V1", "V1-A1", "A", 1, 102)), data, 1)
    doc = ET.fromstring(html)
    assert "Gaps" in doc.find("p").text
    assert [len(line.get("points").split()) for line in doc.findall(".//polyline")] == [2, 2]
    assert "nan" not in html and "inf" not in html


def test_rounded_noninteger_stations_with_one_omitted_elevation():
    stations = [0, 2.0246, 4.0493, 8.0986, 10.1232]
    data = samples(*[("V1", x, 110 - x) for x in stations])
    html = profiles(points(("V1", "V1-A1", "A", 0, 110)), data, 2)
    doc = ET.fromstring(html)
    assert "Gaps" in doc.find("p").text
    assert [len(line.get("points").split()) for line in doc.findall(".//polyline")] == [3, 2]


def test_flat_profile_and_escaped_data():
    valley = 'V1"><script>'
    data = samples((valley, 5, 100), (valley, 20, 100))
    html = profiles(points((valley, "A&B <b>", '" onclick="alert()"', 20, 100)), data, 15)
    doc = ET.fromstring(html)
    assert not doc.findall(".//script") and not doc.findall(".//b")
    assert "onclick" not in doc.find(".//svg").attrib
    assert doc.find(".//circle/title").text == "A&B <b>"
    assert len({pair.split(",")[1] for pair in doc.find(".//polyline").get("points").split()}) == 1
    assert "nan" not in html and "inf" not in html


def test_unknown_distance_and_nullable_point():
    data = samples(("V1", 0, 100.03), ("V1", None, 100.02), ("V1", 5, 100.01))
    html = profiles(points(("V1", "V1-B", "B", pd.NA, 100)), data, 5)
    doc = ET.fromstring(html)
    assert not doc.findall(".//polyline")
    assert "position unavailable" in doc.find(".//svg").get("aria-label")
    assert "Gaps" in doc.find("p").text
    assert "100.1 m" in html and "100.0 m" in html
