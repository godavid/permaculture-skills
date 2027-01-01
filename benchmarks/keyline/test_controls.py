"""On a plane that falls south a straight row is its own contour."""
from types import SimpleNamespace
from unittest import TestCase, main

import numpy as np
from rasterio.transform import from_origin

from controls import E0, N0, SIDE, k, measures, patterns


class ControlsTest(TestCase):
    def test_same_rows_on_a_plane(self):
        z = np.repeat(np.arange(SIDE, 0, -1)[:, None], SIDE, axis=1)
        surface = k.Surface(z, from_origin(E0, N0 + SIDE, 1, 1), "EPSG:32633")
        p = SimpleNamespace(row_spacing=22, turn_area=12, machine_width=3, min_row=40)
        rows = patterns(surface, p)
        for lines in rows.values():
            self.assertEqual(len(lines), 11)
            for j, line in enumerate(lines, -5):
                self.assertAlmostEqual(line.length, SIDE - 3 - 24)
                self.assertAlmostEqual(line.centroid.y, N0 + SIDE / 2 + j * 22)
        for east, level in zip(rows["East-west"], rows["Contours"]):
            self.assertLess(east.hausdorff_distance(level), 1e-6)

    def test_empty_reference_has_no_score(self):
        self.assertEqual(measures(None, [], 6), "0 | 0 m | – | – | –")


if __name__ == "__main__":
    main()
