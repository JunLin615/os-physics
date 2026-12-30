from fractions import Fraction as F
from math import sqrt
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from benchmarks.panel_shared_spill import shared_margin
from test_panel_joint_readout import case


class ObservedHistory(unittest.TestCase):
    def test_budget_spent_in_training(self):
        # Training rows require both models to use their full early
        # allowance. The late 1 K observation can then use only sqrt(1/2) K.
        args = ([([0], 0)], [([0], 0)]*24, [1, 2], [[1, 2]]*2, [[1, 1]]*2,
                1, [(0, 1, .5), (1, 2, 1)], F(1, 20), 32, [2])
        grids = [[[0], [0]]]*4
        radii = [[1, 1], [1, 1.5]]
        out = shared_margin(*args, observed=({2: -1}, grids, radii))
        a, b = out["by_hypothesis"]
        self.assertAlmostEqual(a["extra_radius_K"][0], 1-sqrt(.5), places=3)
        self.assertEqual(a, out["together"])
        self.assertFalse(b["conditionally_separated"])
        with self.assertRaises(ValueError):
            shared_margin(*args, observed=({1: 1}, grids, radii))

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_single_sample(self, _):
        cal, records = case()
        r = joint(cal, records, .0001, neighborhood_radii=[0.]*5,
                  causal=True, fraction_allowance=0., spill_fraction=.001,
                  spill_energy_J=1e-8, spill_windows=[(0, .03, 1.)],
                  shared_spill=4, observations_K={.01: -.00005})["neighborhood"]["causal"]
        for name in ("observed_holdout", "shared_observed_holdout"):
            a, b = r[name]["by_hypothesis"]
            self.assertLess(a["extra_radius_K"][0], 0)
            self.assertGreater(b["extra_radius_K"][0], 0)
        self.assertEqual(r["observed_holdout"]["together"]["extra_radius_K"],
                         r["shared_observed_holdout"]["together"]["extra_radius_K"])
