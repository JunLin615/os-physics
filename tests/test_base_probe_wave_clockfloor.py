import unittest

import numpy as np

from benchmarks.base_probe_wave_clockfloor import search, study


class ClockFloor(unittest.TestCase):
    def test_linear_bias_and_uncertain_margin(self):
        p = np.array([[0., 0.], [1., 0.]])
        values = np.array([[[[1.5, 0.]], [[2., 0.]]], [[[.5, 0.]], [[1., 0.]]]])
        low, high, witness = search(p, values, .01, 1., 0., 1., .01, 20)
        self.assertLessEqual(low, .49)
        self.assertGreaterEqual(high, .51)
        self.assertLess(high-low, .04)
        self.assertLessEqual(witness["witness_peak_upper_nm"], 1.)

    def test_exclusion_and_budget(self):
        self.assertEqual(study(n=3, k=1, cells=1)["status"], "excluded")
        for opts in (dict(cells=0), dict(resolution_us=0.), dict(delay_us=260)):
            with self.assertRaises(ValueError):
                study(**opts)
