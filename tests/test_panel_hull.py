import math
import unittest
from unittest.mock import patch

from benchmarks.panel_hull import bound, gains, study, table


def ramp(fit, t):
    # An insulated bead at 100 mW with a first-order readout.
    lag = fit["lag_s"]
    return 2000/41*(t+lag*math.expm1(-t/lag))


class PulseHull(unittest.TestCase):
    def test_gain_polygon(self):
        self.assertEqual(len(gains(.05, .01)), 6)
        self.assertEqual(len(gains(.05, 0.)), 2)
        self.assertEqual(len(gains(.05, .2)), 4)
        with self.assertRaises(ValueError):
            gains(.05, -.1)

    @patch("benchmarks.panel_hull.direct_rise", side_effect=ramp)
    def test_intermediate_ramp(self, _):
        fits = [dict(joint=dict(feasible=True, bias_K=[0., 0.]), lag_s=.003)]*36
        times = [.003, .01, .05, .052, .1]
        result = study(fits, times, cells=2)
        self.assertEqual(len(result["boxes"]), 4)
        # The two models can share a center cutoff and a constant gain.
        self.assertEqual(len(result["remaining"]), 4)
        data = table(fits[0], times, [.0125, .015], [.04995, .05005], [.00299, .00301])
        other = dict(data, bias_K=[.5, .5])
        check = bound(data, other, 0, 0, .05, .01, .00025)
        self.assertTrue(check["separated"])
        # Compare the conservative projected gap against actual interior
        # pulse histories, including readings immediately around cutoff.
        def reading(t, tau, cutoff, jump, a, b):
            def r(dt):
                return ramp(dict(lag_s=tau), dt) if dt > 0 else 0.
            return a*r(t)+(b-a)*r(t-jump)-b*r(t-cutoff)
        weights = check["weights"]
        for offset in [-.00002, 0., .00002]:
            x = [reading(t, .002996, .05+offset, .013, .96, .95) for t in times]
            y = [reading(t, .003004, .05-offset, .014, .97, .975)+.5 for t in times]
            projected = sum(w*(a-b) for w, a, b in zip(weights, x, y))/sum(map(abs, weights))
            self.assertGreaterEqual(projected-.0005, check["lower_gap_K"][0])

    @patch("benchmarks.panel_hull.direct_rise", side_effect=ramp)
    def test_remainder_shrinks(self, _):
        fit = dict(joint=dict(feasible=True, bias_K=[0., 0.]), lag_s=.003)
        def penalty(h):
            d = table(fit, [.05, .1], [.0125, .0125+h], [.05, .05+h], [.003, .003+h])
            return bound(d, dict(d, bias_K=[1., 1.]), 0, 0, 0., 0., 0.)["interpolation_K"][1]
        self.assertAlmostEqual(penalty(.0001)/penalty(.00005), 4.)

    @patch("benchmarks.panel_hull.direct_rise", side_effect=ArithmeticError("thermal failure"))
    def test_incomplete_table(self, _):
        fits = [dict(joint=dict(feasible=True, bias_K=[0., 0.]), lag_s=.003)]*36
        data = study(fits, [.003, .05], 2)
        self.assertEqual(len(data["remaining"]), 4)
        self.assertEqual(data["tables"][0]["unresolved"], "thermal failure")
