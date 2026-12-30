from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import causal_costs, joint
from test_panel_joint_readout import case


class ClockRate(unittest.TestCase):
    def test_clock_scales_ages_without_uncovering_future_events(self):
        r = [0, 0, 0, 0, 1]
        times = [0, 2, 3, 4, 5, 6]
        setting = dict(jump_s=3, cutoff_s=5)
        values = causal_costs(times, setting, .25, .25, r, 0, .5)
        for t, cost, weight in zip(times, values, (1.25, 1.25, 1.25, 1.5, 1.5, 2.5)):
            self.assertEqual(cost, F(2000, 41)*F(5, 4)*t/2+F(weight))
        # At the slow clock rate a residual jump shift can reveal a new term.
        r[2] = .75
        self.assertGreater(causal_costs([2], setting, .25, .25, r, 0, .5)[0], values[1])

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_rate_displaces_both_gaps(self, _):
        cal, records = case()
        for fit in records[0]["fits"]:
            fit["lag_s"] = 0.
        for row in records[0]["pulse"]["endpoints"]:
            row[0]["lag_s"] = 0.
        args = dict(neighborhood_radii=[0]*5, causal=True)
        out = joint(cal, records, .0001, clock_rate=.0003, **args)["neighborhood"]
        expected = .0001-2000/41*.01*.0003
        for report in (out, out["causal"]):
            self.assertAlmostEqual(report["remaining_K"][0], expected)
            self.assertFalse(report["conditionally_separated"])
        for rate in (-1., 1., float("nan")):
            with self.assertRaises(ValueError):
                joint(cal, records, .0001, clock_rate=rate, **args)
        with self.assertRaises(ValueError):
            joint(cal, records, .0001, clock_rate=.1)
