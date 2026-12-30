from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_clock import bound, build, cloud, kernel, minimum, scan
from benchmarks.panel_followup import direct_rise
from benchmarks.panel_hull import gains, table


class Clock(unittest.TestCase):
    def test_clock_uncertainty_paid_twice(self):
        # After cutoff the synthetic ramp shows 20 K/s times cutoff.
        # A 0.6 mK bias can be hidden by a cutoff difference of 30 us.
        fit = dict(joint=dict(feasible=True, bias_K=[0., 0.]))
        data = table(fit, [.1], [.01, .02], [.04995, .05005], [.003, .00301],
                     rise=lambda f, t: 20*t)
        other = dict(data, bias_K=[.0006, .0006])
        for x, y in [(data, other), (other, data)]:
            result = bound(x, y, .00001, relative=0., allowance=0.)
            self.assertTrue(result["separated"])
            self.assertAlmostEqual(result["lower_gap_K"][0]+result["interpolation_K"][0],
                                   .0002, places=12)
            self.assertFalse(bound(x, y, .000016, relative=0., allowance=0.).get("separated"))
        with self.assertRaises(ValueError):
            bound(data, other, -1.)

    def test_product_support(self):
        fit = dict(joint=dict(feasible=True, bias_K=[-.0002, .0001]))
        data = table(fit, [.01, .05, .08], [.01, .02], [.04995, .05, .05005], [.003, .00301],
                     rise=lambda f, t: t*t/f["lag_s"])
        corners = gains(.05, .01)
        points = cloud(data, corners)
        w = [F(.2), F(-.5), F(.03)]
        for rate in (-17, 0, 12):
            actual = minimum(data, corners, w, rate)
            expected = (points @ [*map(float, w), rate/10]).min()+.05*rate
            self.assertAlmostEqual(float(actual), expected, places=13)

    @patch("benchmarks.panel_clock.kernel", return_value=lambda f, t: 20*t)
    def test_coverage_and_failures(self, _):
        fit = dict(joint=dict(feasible=True, bias_K=[0., 0.]), lag_s=.003,
                   ny=4, nz=4, wire_J_K=.002, depth_contrast=0.)
        data = build([fit, dict(unresolved="failed"), dict(joint=dict(feasible=False)),
                      dict(fit, lag_s=0.), fit], 1)
        self.assertEqual(data["excluded"], [2])
        self.assertEqual(set(data["failed"]), {1, 3})
        result = scan(data, .00001)
        self.assertEqual(len(result["remaining"]), 49)
        self.assertEqual(result["checks"][-1]["models"], [0, 4])
        self.assertEqual(result["checks"][-1]["bins"], [6, 6])

    def test_cache_matches_original(self):
        base = dict(ny=4, nz=4, wire_J_K=.002, depth_contrast=.5)
        for model in (base, dict(base, q2=[2, 4, 4], cells=8)):
            rise = kernel(model)
            for lag in (.00291, .00301):
                fit = dict(model, lag_s=lag)
                self.assertAlmostEqual(rise(fit, .01), direct_rise(fit, .01), places=11)
