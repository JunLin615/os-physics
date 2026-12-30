from fractions import Fraction as F
import math
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint, causal_costs
from test_panel_joint_readout import case


class CausalCosts(unittest.TestCase):
    def test_exponential_moments_and_short_lag(self):
        timing = dict(jump_s=3, cutoff_s=5)
        for t in (.1, 1., 2., 16., 33.):
            for lag, sample in [(1, 0), (0, 1)]:
                # Adjust the reported sample so latest visible age is t.
                value, = causal_costs([t-sample], timing, 0., 0., [lag, 0, 0, sample, 0], 1)
                exact = 1-(1+lag*t)*math.exp(-t)
                self.assertGreaterEqual(float(value*41/2000), exact)
                self.assertLessEqual(value, F(2000, 41))
        value, = causal_costs([1], timing, 0., 0., [1, 0, 0, 0, 0], 0)
        self.assertEqual(value, F(2000, 41))

    def test_delayed_step_is_zero_until_it_can_arrive(self):
        timing = dict(jump_s=3, cutoff_s=5)
        costs = causal_costs([2., 3., 4., 5.], timing, .25, .25, [0, 1, 1, 0, 1], 0)
        self.assertEqual(costs, [1.25, F(3, 2)+F(500, 41), F(3, 2)+F(500, 41),
                                 F(5, 2)+F(3000, 41)])

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_early_sample_cannot_move_with_cutoff(self, _):
        cal, records = case()
        out = joint(cal, records, .0001, neighborhood_radii=[0., .00001, 0., 0., 0.],
                    causal=True)["neighborhood"]
        self.assertFalse(out["conditionally_separated"])
        self.assertTrue(out["causal"]["conditionally_separated"])
        self.assertAlmostEqual(out["causal"]["remaining_K"][0], .0001)
        with self.assertRaises(ValueError):
            joint(cal, records, .0001, causal=True)
