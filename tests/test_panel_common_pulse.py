from copy import deepcopy
from fractions import Fraction as F
import unittest

from benchmarks.panel_common_pulse import common


def record(x):
    def row(t):
        return [dict(lag_s=t, off_s=.05, bias_K=[-.1, .1],
                     step_K=[x], delayed_K=[[.5], [.25]])]
    fits = [dict(depth_contrast=c, wire_J_K=.002, lag_s=t)
            for c, t in ((.51, .003), (.49, .0031))]
    return dict(observations_K={}, allowance_K=.01, clock_s=.00001,
                timestamp_s=.05, jitter_s=0., fits=fits,
                pulse=dict(relative=0., cap=0., jump_s=[[.01]]*2, times_s=[.1],
                           lag_drift_s=0., allowance_K=.25, endpoints=[row(.003), row(.0031)]))


class SharedPulse(unittest.TestCase):
    def test_step_radius(self):
        a, b = record(1.), record(1.25)
        result = common([a, b])
        self.assertAlmostEqual(result["reserve_K"][0], .125)
        self.assertAlmostEqual(result["uniform_step_radius_K"][0], .0625)
        radius = F(result["uniform_step_radius_K"][0])
        target = F(result["common_K"][0])
        for bias in result["bias_K"]:
            for prediction in (F(.75), F(1.)):
                self.assertLessEqual(abs(target-F(bias)-prediction)+2*radius, F(.25))
        self.assertIn("unresolved", common([a, record(2.)]))

    def test_common_bias(self):
        a = record(1.)
        b = deepcopy(a)
        b["pulse"]["endpoints"][0][0]["bias_K"] = [.2, .3]
        self.assertIn("unresolved", common([a, b]))
        b["fits"][0]["depth_contrast"] = 0.
        with self.assertRaises(ValueError):
            common([a, b])
