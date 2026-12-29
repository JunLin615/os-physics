import unittest

import numpy as np

from benchmarks.tank_rates import minimum


class SegmentedPeriods(unittest.TestCase):
    def test_switch_needed_for_unit_pulse(self):
        # No full window may lie inside the pulse, so at most two share
        # its joule. Their widths must sum to at least 11/5 seconds.
        histories = dict(a=[0, 1, 0], b=[0]*3)
        settings = dict(delays_s=dict(a=.6, b=.6), bias_W=0, radius_W=5/11, skew_s=0)
        result = minimum(histories, widths_s=[.9, 1.1], cuts=[2], **settings)
        self.assertAlmostEqual(result["continuous_lower_ppm"], 100000, places=5)
        self.assertAlmostEqual(result["minimum_menu_ppm"], 100000, places=5)
        for row in result["witness"].values():
            np.testing.assert_allclose(row["widths_s"], [1.1, 1.1, .9])
            np.testing.assert_allclose(row["starts_s"], [.4, 1.5, 2.6])
        np.testing.assert_allclose(result["witness"]["a"]["averages_W"], [5/11, 5/11, 0])
        self.assertTrue(minimum(histories, widths_s=[.9, 1.1], **settings)["continuous_excluded"])

    def test_pause_forces_fast_middle(self):
        # Both sides of a 0.2 s pause are at opposite 0.1 s shift caps.
        data = dict(a=[0]*3, b=[0]*3)
        options = dict(delays_s=dict(a=.1, b=.1), resets=[1, 2], cuts=[1, 2], reset_s=.2)
        row = minimum(data, widths_s=[.7, 1.], **options)
        self.assertTrue(row["menu_excluded"])
        self.assertAlmostEqual(row["continuous_lower_ppm"], 200000, places=5)
        fit = minimum(data, widths_s=[.8, 1.], **options)
        self.assertAlmostEqual(fit["minimum_menu_ppm"], 200000, places=5)

    def test_reset_jump_in_watts(self):
        data = dict(a=[.03, -.05], b=[0, 0])
        options = dict(delays_s=dict(a=.05, b=.05), resets=[1], reset_s=.1,
                       widths_s=[1.], radius_W=0, skew_s=0)
        row = minimum(data, jump_W=.076, **options)
        np.testing.assert_allclose(row["witness"]["a"]["zeros_W"], [-.0285, .0475])
        self.assertTrue(minimum(data, jump_W=.075, **options)["continuous_excluded"])

    def test_zero_energy_tracks_changing_period(self):
        data = dict(a=[.1, .05, .1], b=[0]*3)
        # The 0.095 W bias limit forces both outer windows to include
        # off-record time. The middle zero contributes -0.04 J in 0.8 s.
        options = dict(delays_s=dict(a=.1, b=.1), resets=[1, 2], cuts=[1, 2],
                       reset_s=.2, widths_s=[.8, 1.], radius_W=0, bias_W=.095)
        row = minimum(data, jump_W=.04, **options)["witness"]["a"]
        np.testing.assert_allclose(row["widths_s"], [1., .8, 1.])
        np.testing.assert_allclose(row["zeros_W"], [-.09, -.05, -.09])
        self.assertTrue(minimum(data, jump_W=.039, **options)["menu_excluded"])

    def test_inputs(self):
        for menu in [[], [0], [np.inf], [[1]]]:
            with self.assertRaises(ValueError):
                minimum(dict(a=[0], b=[0]), dict(a=0, b=0), menu)
        with self.assertRaises(ValueError):
            minimum(dict(a=[0], b=[0]), dict(a=0, b=0), [1], cuts=[1])
