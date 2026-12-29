import unittest

import numpy as np

from benchmarks.tank_width import minimum


class IntegratingMeters(unittest.TestCase):
    def test_divide_unit_pulse(self):
        # One pulse is entirely captured by at most two windows. Each
        # permits 5w/11 joules, requiring w>=1.1, attained by equal areas.
        histories = dict(a=[0, 1, 0], b=[0]*3)
        options = dict(delays_s=dict(a=.8, b=0), bias_W=0, radius_W=5/11)
        row = minimum(histories, skew_s=.7, **options)
        self.assertAlmostEqual(row["minimum_period_ppm"], 100000)
        a = row["witness"]["a"]
        np.testing.assert_allclose(np.diff(a["starts_s"]), 1.1)
        np.testing.assert_allclose(sorted(a["averages_W"]), [0, 5/11, 5/11])
        self.assertEqual(minimum(histories, skew_s=.69, **options)["excluded_by"], ["joint"])

    def test_pause_and_zero(self):
        histories = dict(a=[.03, -.05], b=[0, 0])
        options = dict(delays_s=dict(a=.05, b=.05), resets=[1], reset_s=.1,
                       radius_W=0, jump_W=.076, skew_s=0)
        row = minimum(histories, **options)
        a = row["witness"]["a"]
        np.testing.assert_allclose(a["starts_s"], [-.05, 1.05])
        np.testing.assert_allclose(a["zeros_W"], [-.0285, .0475])
        options["jump_W"] = .075
        self.assertEqual(minimum(histories, **options)["excluded_by"], ["a"])
        options["reset_s"] = .101
        with self.assertRaises(ValueError):
            minimum(histories, **options)

    def test_bad_inputs(self):
        for values in ([], [1, 2], [np.nan]):
            with self.assertRaises(ValueError):
                minimum(dict(a=[0], b=values), dict(a=0, b=0))
