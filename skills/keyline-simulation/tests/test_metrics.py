"""Possible values of the summary with full and partial measuring windows."""
import math
from types import SimpleNamespace
import unittest

from affine import Affine
import numpy as np

from metrics import windows, check_balance, distribution


def grid(side):
    t = SimpleNamespace(cell=1., is_inside=np.ones((16, 20), bool), transform_fn=Affine(1, 0, 0, 0, -1, 16))
    return windows(t, side)


def check(n_items, metrics):
    area_val = int(sum(n_items))
    m3 = metrics["mean_mm"] * area_val / 1000
    case_item = dict(metrics, rain_m3=m3, infiltration_m3=m3, influx_m3=0., outflow_m3=0.,
                surface_m3=0., strip_m3=0., retained_mm=0., retained_ratio=0. if m3 else None)
    check_balance([dict(id="plan", cases={"a": case_item})], area_val, cell_m=1.,
                       rain_mm={"a": metrics["mean_mm"]}, influx_m3={"a": 0.}, window_cells=n_items)


class MeasuringWindows(unittest.TestCase):
    def test_same_precision(self):
        index, n_items = grid(4)
        for v in (np.full(index.size, 33.049026, dtype="float32"),
                  np.linspace(.1, 25., index.size, dtype="float32")):
            with self.subTest(value=v[0]):
                m = distribution(v, (index, n_items))
                self.assertEqual(m, distribution(v.astype(float), (index, n_items)))
                check(n_items, m)

    def test_smallest_window(self):
        for n_items, tenth, quarter, cv in (([20]*4, .4, .7, .3), ([8, 8], .7, .7, .25),
                                      ([2]*5, .6, .8, .25), ([2]*5, .5, .6, .2505)):
            with self.subTest(n_items=n_items), self.assertRaises(ValueError):
                check(n_items, dict(mean_mm=1., lower_quarter_mm=quarter, lower_tenth_mm=tenth,
                                   du=quarter, cv=cv, cell_cv=cv))
        for n_items in ([20]*4, [8, 8], [2]*5, [3, 5, 7], [2, 5, 6, 8]):
            n_items = np.array(n_items)
            index = np.repeat(np.arange(len(n_items)), n_items)
            m = distribution(np.where(index == 0, .7, 1.3), (index, n_items))
            check(n_items, m)
            if 4*min(n_items) >= sum(n_items):
                self.assertAlmostEqual(m["lower_tenth_mm"], m["lower_quarter_mm"])

    def test_impossible_scatters(self):
        for side, cv, cell in ((4, 1., 10.), (3, 1.5, 3.)):
            _, n_items = grid(side)
            self.assertEqual(set(n_items), {16} if side == 4 else {2, 3, 6, 9})
            for du, tenth, window_cv, cell_cv in ((.9, .9, cv, cv), (.99, .98, .02, cell)):
                with self.subTest(side=side, cv=window_cv), self.assertRaisesRegex(ValueError, "measuring windows"):
                    check(n_items, dict(mean_mm=1., lower_quarter_mm=du, lower_tenth_mm=tenth,
                                       du=du, cv=window_cv, cell_cv=cell_cv))

    def test_reachable_bounds(self):
        for side in (3, 4):
            index, n_items = grid(side)
            small = index == n_items.argmin()
            large = index == n_items.argmax()
            m = distribution(1. + small, (index, n_items))
            self.assertAlmostEqual(m["cv"], math.sqrt(len(index)/min(n_items)-1) * (1-m["du"]))
            check(n_items, m)
            check(n_items, distribution(1. - small, (index, n_items)))
            water = np.zeros(len(index))
            water[np.flatnonzero(large)[0]] = 1.
            m = distribution(water, (index, n_items))
            self.assertAlmostEqual(m["cell_cv"]**2, max(n_items)*(m["cv"]**2 + 1)-1)
            check(n_items, m)

    def test_order_at_small_depth(self):
        index, n_items = grid(4)
        for avg in (0., 1e-13):
            check(n_items, distribution(np.full(len(index), avg), (index, n_items)))
        for tenth, quarter, cv in ((.8, .5, .5), (.5, .9, .2)):
            with self.subTest(tenth=tenth), self.assertRaisesRegex(ValueError, "order"):
                check(n_items, dict(mean_mm=1e-13, lower_quarter_mm=quarter*1e-13, lower_tenth_mm=tenth*1e-13,
                                   du=quarter, cv=cv, cell_cv=cv))
        with self.assertRaises(ValueError):
            check(n_items, dict(mean_mm=0., lower_quarter_mm=1e-14, lower_tenth_mm=0.,
                               du=None, cv=None, cell_cv=None))

    def test_scatter_independent_of_scale(self):
        index, n_items = grid(3)
        water = np.arange(1., len(index)+1) / len(index)
        base = distribution(water, (index, n_items))
        for scale_max in (1e-162, 1e-200, 1e200):
            with self.subTest(scale_max=scale_max), np.errstate(all="raise"):
                m = distribution(water*scale_max, (index, n_items))
                check(n_items, m)
                for k in ("du", "cv", "cell_cv"):
                    self.assertAlmostEqual(m[k], base[k], places=13)
                for k in ("mean_mm", "lower_quarter_mm", "lower_tenth_mm"):
                    self.assertAlmostEqual(m[k]/scale_max, base[k], places=13)


if __name__ == "__main__":
    unittest.main()
