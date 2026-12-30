from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_asymmetric import study
from benchmarks.base_axes import readings, real
from benchmarks.base_hex import assemble
from benchmarks.base_time_bound import account_time


class WindowErrors(unittest.TestCase):
    def test_different_channels(self):
        report = dict(vertices_s=[[.1, .7], [.2, .9]])
        for key in ("minimum", "maximum"):
            report[key] = dict(range_rad=[2., 3.], independent_range_rad=[1., 4.])

        def zero(t):
            return np.zeros_like(t), np.zeros(2)

        windows, allowance = account_time(report, [], [0., .5, 1.], np.ones_like, zero, 0.,
                                          second=(lambda t: -3*np.ones_like(t), zero))
        self.assertAlmostEqual(windows[0]["bound_rad"], 1.)
        self.assertAlmostEqual(windows[1]["bound_rad"], 3.)
        self.assertAlmostEqual(allowance, 4.)
        for key in ("minimum", "maximum"):
            np.testing.assert_allclose(report[key]["time_adjusted_rad"], [-2., 7.])
            np.testing.assert_allclose(report[key]["independent_time_adjusted_rad"], [-3., 8.])


@unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                     "requires scikit-fem and extended precision")
class LocalAxes(unittest.TestCase):
    def test_counts(self):
        for counts in ([2, 0], [1.5, 2], [2]):
            with self.assertRaises(ValueError):
                assemble(1, transverse=counts)

    def test_clipped_sensor(self):
        data = study(1, transverse=(1, 2), time_guard_rad=1e-14)
        fixed = readings(1, 1, 2)["readings_rad"]
        self.assertEqual(data["cells"], [2, 1, 2])
        self.assertAlmostEqual(data["nominal_rad"], fixed["nominal"], delta=1e-16)
        self.assertAlmostEqual(data["sensors"]["second"]["coverage"], .5)
        for row in data["sensors"].values():
            self.assertLess(row["weight_error_per_m"], 1.e-13)
        self.assertLess(data["time_bound_rad"], 2.1e-14)
        self.assertTrue(data["first_decreasing"])
        for key in ("minimum", "maximum"):
            row = data[key]
            for prefix in ("", "independent_"):
                lo, hi = row[prefix+"time_adjusted_rad"]
                self.assertLessEqual(lo, row[prefix+"taylor_rad"])
                self.assertGreaterEqual(hi, row[prefix+"taylor_rad"])
        self.assertGreater(data["maximum"]["taylor_rad"], fixed["shared_max"]+1e-10)
