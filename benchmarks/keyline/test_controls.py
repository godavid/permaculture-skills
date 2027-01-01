"""Check the benchmark anchors and row geometry without drawing a full plan."""
from types import SimpleNamespace
from unittest import TestCase, main

import geopandas as gpd
import numpy as np
from rasterio.transform import from_origin
import shapely

from controls import E0, N0, SIDE, first_keyline, k, measures, parallel_rows, patterns


class SelectionTest(TestCase):
    def setUp(self):
        self.decisions = {"keypoints": {"value": ["V1-A2", "V2-A1"]}, "keyline_length": "valley_shape",
                          "guideline_directions": {"KV2": "both", "KV1": "both"}}
        self.cfg = {"decisions": self.decisions}
        self.lines = gpd.GeoDataFrame({
            "id": ["KV2", "KV1-C", "KV1"], "type_name": ["keyline"] * 3,
            "source_id": ["V2-A1", "V1-A2", "V1-A2"], "variant": ["valley_shape", "shared", "valley_shape"],
        }, geometry=[shapely.LineString([(0, 0), (x, 0)]) for x in (250, 200, 100)], crs="EPSG:32633")

    def test_decision_order_and_variant_beat_layer_order_and_length(self):
        for lines in (self.lines, self.lines.iloc[::-1]):
            self.assertEqual(first_keyline(self.cfg, lines).length, 100)
        reversed_points = self.decisions | {"keypoints": ["V2-A1", "V1-A2"]}
        self.assertEqual(first_keyline({"decisions": reversed_points}, self.lines).length, 250)
        self.decisions.update(keyline_length={"KV1": "shared"}, guideline_directions={"KV1-C": "both"})
        self.assertEqual(first_keyline(self.cfg, self.lines).length, 200)

    def test_no_fallback_to_another_keyline(self):
        for change in ({"keypoints": []}, {"keypoints": ["V1-B"]}, {"keyline_length": None},
                       {"guideline_directions": {"KV2": "both"}}, {"guideline_directions": {"KV1": "left"}},
                       {"guideline_directions": {"KV1": "both", "KV1-C": "both"}}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                first_keyline({"decisions": self.decisions | change}, self.lines)
        for lines in (self.lines.iloc[:2], self.lines.iloc[[0, 1, 2, 2]], self.lines.assign(type_name="guideline")):
            with self.assertRaises(ValueError):
                first_keyline(self.cfg, lines)

    def test_invalid_geometry(self):
        for bad in (None, shapely.LineString(), shapely.LineString([(0, 0), (2, 1), (2, 0), (0, 0)]),
                    shapely.LineString([(0, 0), (2, 1), (2, 0), (0, 1)])):
            self.lines.at[2, "geometry"] = bad
            with self.subTest(line=bad), self.assertRaises(ValueError):
                first_keyline(self.cfg, self.lines)


class ControlsTest(TestCase):
    p = SimpleNamespace(row_spacing=22, turn_area=12, machine_width=3, min_row=40)

    def test_same_rows_on_a_plane(self):
        z = np.repeat(np.arange(SIDE, 0, -1)[:, None], SIDE, axis=1)
        surface = k.Surface(z, from_origin(E0, N0 + SIDE, 1, 1), "EPSG:32633")
        guide = shapely.LineString([(E0, N0 + SIDE / 2), (E0 + SIDE, N0 + SIDE / 2)])
        rows = patterns(surface, self.p, guide)
        self.assertEqual(set(rows), {"East-west", "Contours", "Single keyline"})
        for lines in rows.values():
            self.assertEqual(len(lines), 11)
            for j, line in enumerate(lines, -5):
                self.assertAlmostEqual(line.length, SIDE - 3 - 24)
                self.assertAlmostEqual(line.centroid.y, N0 + SIDE / 2 + j * 22)
        for label in ("Contours", "Single keyline"):
            for east, line in zip(rows["East-west"], rows[label]):
                self.assertLess(east.hausdorff_distance(line), 1e-6)

    def test_off_centre_line_reaches_the_far_side(self):
        guide = shapely.LineString([(0, 10), (SIDE, 10)])
        rows = parallel_rows(guide, shapely.box(0, 0, SIDE, SIDE), self.p)
        self.assertEqual([line.centroid.y for line in rows], list(range(10, SIDE, 22)))

    def test_parallel_rows_span_a_field_larger_than_a_benchmark_square(self):
        guide = shapely.LineString([(0, 10), (SIDE, 10)])
        self.assertEqual(parallel_rows(guide, shapely.Polygon(), self.p), [])
        rows = parallel_rows(guide, shapely.box(0, 0, SIDE, SIDE * 3), self.p)
        # The inset area includes its boundary, including the last parallel at 780 m.
        expected = np.arange(10, SIDE * 3 + 1, 22)
        np.testing.assert_allclose([r.centroid.y for r in rows], expected, rtol=0, atol=1e-8)

    def test_unrelated_guide_cannot_seed_the_benchmark(self):
        with self.assertRaisesRegex(ValueError, "benchmark square"):
            patterns(None, self.p, shapely.LineString([(0, 0), (100, 0)]))

    def test_clip_then_trim_every_piece_and_drop_short_remainders(self):
        guide = shapely.LineString([(0, 15), (260, 15)])
        area = shapely.box(0, 0, 260, 30).difference(shapely.box(70, -1, 100, 31))
        area = area.difference(shapely.box(175, -1, 205, 31))
        rows = parallel_rows(guide, area, self.p)
        np.testing.assert_allclose(sorted(line.bounds for line in rows), [(12, 15, 58, 15), (112, 15, 163, 15)],
                                   rtol=0, atol=1e-8)

    def test_bent_guide_keeps_original_corner_and_round_outer_offsets(self):
        guide = shapely.LineString([(0, 0), (100, 0), (100, 100)])
        rows = parallel_rows(guide, shapely.box(-50, -50, 150, 150), self.p)
        by_start = {line.bounds[1]: line for line in rows}
        self.assertTrue(by_start[0].equals(shapely.LineString([(12, 0), (100, 0), (100, 88)])))
        self.assertTrue(by_start[22].equals(shapely.LineString([(12, 22), (78, 22), (78, 88)])))
        for d in (22, 44):
            self.assertAlmostEqual(by_start[-d].length, 176 + np.pi * d / 2, delta=0.03)

    def test_empty_reference_has_no_score(self):
        self.assertEqual(measures(None, [], 6), "0 | 0 m | – | – | –")


if __name__ == "__main__":
    main()
