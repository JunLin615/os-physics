from fractions import Fraction as F
from math import sqrt
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from benchmarks.panel_shared_spill import segments, shared_margin
from test_panel_joint_readout import case


class SharedSpill(unittest.TestCase):
    def test_competing_prefixes(self):
        windows = [(0, 1, .5), (1, 2, 1)]
        self.assertEqual(list(segments([.5, 1, 2], 1, windows)),
                         [(F(1, 2), .5, F(1, 40)), (1, .5, F(1, 40)), (2, 1, F(1, 10))])
        # Each model needs unit errors at both times. Allocating f of
        # 50 mJ before 1 s gives sqrt(f), sqrt(1-f/2) respectively.
        # Their minimum is largest at f=2/3. Independent costs give zero gap.
        args = ([([0], 0)], [([0], 0)]*24, [1, 2], [[1, 2]]*2, [[1, 1]]*2,
                1, windows, F(1, 20))
        expected = 1-sqrt(2/3)
        a, b = [shared_margin(*args, n)["extra_radius_K"][0] for n in (1, 32)]
        self.assertGreater(b, a)
        self.assertLessEqual(b, expected)
        self.assertAlmostEqual(b, expected, places=4)
        # Retaining the first time forces f=1. With finitely many tangents
        # the second radius still has a conservative exterior approximation.
        held = shared_margin(*args, 32, [2])
        self.assertAlmostEqual(held["extra_radius_K"][0], 1-sqrt(.5), places=3)
        with self.assertRaises(ValueError):
            shared_margin(*args, 0)

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_readout(self, _):
        cal, records = case()
        r = joint(cal, records, .0001, neighborhood_radii=[0.]*5,
                  causal=True, fraction_allowance=0., spill_fraction=.001,
                  spill_energy_J=1e-8, spill_windows=[(0, .03, 1.)],
                  shared_spill=4, holdout_s=[.01])["neighborhood"]["causal"]
        self.assertEqual(r["shared_spill"], r["shared_holdout"])
        self.assertEqual(r["shared_spill"]["extra_radius_K"], r["remaining_K"])
