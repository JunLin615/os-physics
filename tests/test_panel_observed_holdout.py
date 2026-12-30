import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from benchmarks.panel_sample_design import observed_holdout
from test_panel_joint_readout import case


class ObservedPulse(unittest.TestCase):
    def test_competing_bias_fits(self):
        # Either prediction b and -b can reach 1. Both together require radius 1.
        args = ([([1, 0], 2), ([-1, 0], 2)], [([2, 0], 0), ([-2, 0], 0)], [1],
                [[[[1, 0]]], [[[-1, 0]]]], [[.25], [.25]])
        r = observed_holdout(*args, {1: 1})
        self.assertEqual(r["together"]["extra_radius_K"], [.75, .75])
        for row in r["by_hypothesis"]:
            self.assertFalse(row["excluded"])
            self.assertEqual(row["extra_radius_K"], [-.25, -.25])
        for bad in ({}, {2: 0}, {1: float("nan")}):
            with self.assertRaises(ValueError):
                observed_holdout(*args, bad)

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_observed_change(self, _):
        d, pulses = case()
        r = joint(d, pulses, .0001, fraction_allowance=0., causal=True,
                  neighborhood_radii=[0.]*5, observations_K={.01: -.00005})
        h = r["neighborhood"]["causal"]["observed_holdout"]
        a, b = h["by_hypothesis"]
        self.assertFalse(a["excluded"])
        self.assertTrue(b["excluded"])
        self.assertTrue(h["together"]["excluded"])
