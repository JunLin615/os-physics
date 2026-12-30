from fractions import Fraction as F
import math
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint, spread_cost
from test_panel_joint_readout import case


class SpreadUncertainty(unittest.TestCase):
    def test_causal_ramp_and_short_lag_fallback(self):
        # A unit ramp filtered by one pole has a closed-form response.
        def rise(tau):
            return t+tau*math.expm1(-t/tau) if tau else t

        for d, radius in [(0., .00001), (.0003, .0001), (.0025, .0005)]:
            cost = spread_cost(.003, d, radius)
            self.assertLessEqual(cost, radius)
            for t in [.001, .003, .01]:
                def mean(x):
                    return (rise(.003-x)+rise(.003+x))/2
                for x in (abs(d-radius), d+radius):
                    self.assertLessEqual(abs(mean(x)-mean(d)), cost)
        self.assertEqual(spread_cost(1, 0, 1), 1)
        self.assertEqual(spread_cost(2, 0, 1), F(9, 16))

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_calibration_and_pulse_both_spend_the_gap(self, _):
        cal, records = case()
        cal["allowance_K"] = records[0]["allowance_K"] = .0001
        for radius in (.00001, .0001):
            bound = joint(cal, records, None, neighborhood_radii=[0.]*5,
                          spread_uncertainty=(radius, 50.))["neighborhood"]
            delay = float(spread_cost(.003, 0, radius))
            expected = .0001-delay*(50+2000/41)
            self.assertAlmostEqual(bound["remaining_K"][0], expected)
            self.assertEqual(bound["conditionally_separated"], expected > 0)
        with self.assertRaises(ValueError):
            joint(cal, records, None, spread_uncertainty=(1.e-6, 50.))
