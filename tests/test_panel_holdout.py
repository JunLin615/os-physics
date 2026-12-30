from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from benchmarks.panel_sample_design import holdout_margin
from test_panel_joint_readout import case


class Holdout(unittest.TestCase):
    def test_common_bias_and_retained_constraints(self):
        # |b| <= 1 and |b-4| <= 1. Retaining t=1 fixes b in [-1,1].
        base = [([1, 0], 6), ([-1, 0], 6)]
        rows = [([1, 0], 1), ([1, 0], 5), ([-1, 0], 1), ([-1, 0], -3)]
        self.assertEqual(holdout_margin(base, rows, [1, 2], [2])["extra_radius_K"], [1., 1.])
        self.assertEqual(holdout_margin(base, rows, [1, 2], [1, 2])["extra_radius_K"], [.5, .5])
        for bad in ([], [1, 1], [3]):
            with self.assertRaises(ValueError):
                holdout_margin(base, rows, [1, 2], bad)
        self.assertIn("unresolved", holdout_margin(base, rows*2+rows, [1, 2, 3], [3]))

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_fixed_gains_and_clock(self, _):
        d, pulses = case()
        for offset in (.0001, .00025):
            r = joint(d, pulses, offset, fraction_allowance=0., causal=True,
                      neighborhood_radii=[0.]*5, holdout_s=[.01])
            h = r["neighborhood"]["causal"]["holdout"]
            self.assertEqual(F(h["exact_extra_radius_K"]), F(.0006)/2-F(offset)-F(.0001))
            self.assertEqual(h["conditionally_separated"], offset == .0001)
