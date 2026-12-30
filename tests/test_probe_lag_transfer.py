from itertools import product
import unittest

import numpy as np

from benchmarks.probe_lag_transfer import transfer
from benchmarks.panel_layer_strip import _project


def independent(tau, depth, outer):
    # Integrate the difference of the two exponential tails directly.
    def gain(lam):
        r, b = .1*lam, 1/tau
        def primitive(t):
            return t+(b*np.expm1(-r*t)/r-r*np.expm1(-b*t)/b)/(b-r)
        return (primitive(.11)-primitive(.09)-primitive(.01))/.02
    def value(scale):
        return _project(depth, scale*depth, 256, 64, gain)["rise_K"]
    return 2*(1-outer)*value(1)+(2*outer-1)*value(.5)


class Transfer(unittest.TestCase):
    def test_signed_pulse_and_retained_lags(self):
        box = [[.8, 1.2], [.95, 1.05]]
        rows = [dict(state="unresolved", lag_scales=box), dict(state="excluded")]
        for weight in (0., .75, 1.):
            out = transfer(dict(leaves=rows), 16, weight, 256, 64)
            self.assertIsNone(out["feasible_boxes_K"])
            a, b = out["all_retained_K"]
            low, high = out["joint_retained_K"]
            self.assertTrue(a <= low <= high <= b)
            for f, s in product([.8, 1., 1.2], [.95, 1., 1.05]):
                expected = (.75*independent(.0025*f, 1/16, weight)
                            +.25*independent(.0045*s, 1/16, weight))
                self.assertLessEqual(a, expected)
                self.assertLessEqual(expected, b)
                self.assertLessEqual(low, expected)
                self.assertLessEqual(expected, high)
                if f == s == 1.:
                    self.assertAlmostEqual(sum(out["nominal_K"])/2, expected, places=12)

    def test_same_lag_for_both_edges(self):
        box = [[.99999, 1.00001], [1., 1.000625]]
        out = transfer(dict(leaves=[dict(state="feasible", lag_scales=box)]),
                       16, .75, 256, 64)
        low, high = out["joint_retained_K"]
        a, b = out["all_retained_K"]
        self.assertTrue(a < low <= high < b)
        for f, s in product(np.linspace(*box[0], 4), np.linspace(*box[1], 7)):
            expected = (.75*independent(.0025*f, 1/16, .75)
                        +.25*independent(.0045*s, 1/16, .75))
            self.assertLessEqual(low, expected)
            self.assertLessEqual(expected, high)
