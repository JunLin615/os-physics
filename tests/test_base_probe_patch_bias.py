import unittest

import numpy as np

from benchmarks.base_probe_patch_bias import compare, durations
from benchmarks.base_probe_ritz import study as ritz
from benchmarks.base_probe_sparse_patch import study


class Bias(unittest.TestCase):
    def test_strict_threshold(self):
        t = np.array([0., 2., 3.])
        y = np.array([-1., 1., 1.])
        zero = np.zeros_like(y)
        np.testing.assert_allclose(durations(t, y, zero, 0., 1.), [0., 0.])
        np.testing.assert_allclose(durations(t, y, zero, 0., .5), [2., 2.])
        np.testing.assert_allclose(durations(t, y, zero, .25, .5), [1.5, 2.5])
        np.testing.assert_allclose(durations(t, zero, np.array([0., 0., 2.]), 0., 1.), [0., 1.])

    def test_direct_nominal(self):
        row = compare(1, 2, 9, 10)
        direct = np.array(ritz(2)["predicted_m"])-study(1)["corrected_m"][0]
        for name, expected in zip(("first", "second", "second_minus_first"),
                                  [*direct, direct[1]-direct[0]], strict=True):
            self.assertAlmostEqual(row[name]["nominal_m"], expected, delta=1e-14)
            a, b = row[name]["absolute_exceedance_s"]
            self.assertTrue(0 <= a <= b <= .07200001)
        with self.assertRaises(ValueError):
            compare(1, 2, 9, 10, -1.)
