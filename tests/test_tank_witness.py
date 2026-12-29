import unittest

import numpy as np

from benchmarks.tank_rates import minimum


class InteriorPeriods(unittest.TestCase):
    def test_pulse_off_menu(self):
        row = minimum(dict(a=[0., 1., 0.], b=[0.]*3), dict(a=.6, b=.6),
                      [.8, 1.2], cuts=[2], bias_W=0., radius_W=5/11, skew_s=0.)
        self.assertAlmostEqual(row["continuous_lower_ppm"], 100000, places=5)
        self.assertAlmostEqual(row["continuous_upper_ppm"], 100000, places=5)
        witness = row["continuous_witness"]["a"]
        np.testing.assert_allclose(witness["widths_s"][:2], [1.1, 1.1])
        np.testing.assert_allclose(witness["averages_W"], [5/11, 5/11, 0.])

    def test_reset_with_nonzero_bias(self):
        settings = dict(histories=dict(a=[.1, .05, .1], b=[0.]*3),
                        delays_s=dict(a=.1, b=.1), widths_s=[.7, 1.1],
                        resets=[1, 2], cuts=[1, 2], reset_s=.2,
                        radius_W=0., bias_W=.095)
        row = minimum(**settings, jump_W=.04)
        self.assertTrue(row["menu_excluded"])
        self.assertAlmostEqual(row["continuous_upper_ppm"], 200000, places=5)
        witness = row["continuous_witness"]["a"]
        np.testing.assert_allclose(witness["widths_s"], [1., .8, 1.])
        np.testing.assert_allclose(witness["zeros_W"], [-.09, -.05, -.09])
        self.assertTrue(minimum(**settings, jump_W=.039)["continuous_unresolved"])
        self.assertTrue(minimum(**settings, jump_W=.039, panels=4)["continuous_excluded"])
