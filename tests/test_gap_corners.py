from fractions import Fraction as Q
import unittest
from unittest.mock import patch

from benchmarks.replay_gap_corners import sweep
from benchmarks.replay_gap_patch import area_band, audit


class CornerTests(unittest.TestCase):
    def test_linear_cut(self):
        # lambda_1 > 1/2 occupies one quarter of the reference triangle.
        half = Q(1, 2)
        trace = [half, -half, -half, 0, 0, -half]
        low, high = area_band([trace], 0, 4)
        self.assertLessEqual(low, .25)
        self.assertGreaterEqual(high, .25)
        self.assertLess(high-low, 1.e-14)
        low, high = area_band([trace], Q(3, 20), 4)
        self.assertLessEqual(low, .25**2)
        self.assertGreaterEqual(high, .75**2)

    def test_missing_corner(self):
        with patch("benchmarks.replay_gap_corners.study",
                   side_effect=[{}]+[dict(equilibrium_force_N=[1., 2.])]*8):
            data = sweep([4, 2, 1], 0, 0)
        self.assertNotIn("flat_below_every_corner", data)
        self.assertEqual(len({r["signs"] for r in data["rows"]}), 9)

    def test_flat_and_tilted(self):
        flat = audit(0, 3, signs=(1, 0, 0))
        self.assertAlmostEqual(flat["sampled_N"], 5.e-8*1.e-4/(1/5.e12+.36*.02/70.e9))
        self.assertLess(audit(0, 3, signs=(1, -1, 1))["fixed_share"][1], 1.)
        with self.assertRaises(ValueError):
            audit(0, signs=(1, 2, 0))
