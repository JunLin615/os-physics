from fractions import Fraction as F
import unittest

from benchmarks.probe_depth_choice import crossing, study
from benchmarks.probe_lag_transfer import transfer


class DetectorChoice(unittest.TestCase):
    def test_necessary_crossing(self):
        for a in (1., 2.):
            for b in (4., 6.):
                lo, hi = crossing([1., 2.], [4., 6.], 3.)["possible_weight"]
                self.assertLessEqual(F(lo), (3-F(a))/(F(b)-F(a)))
                self.assertLessEqual((3-F(a))/(F(b)-F(a)), F(hi))
        self.assertTrue(crossing([1., 2.], [4., 6.], 0.)["above_everywhere"])
        self.assertTrue(crossing([1., 2.], [4., 6.], 7.)["below_everywhere"])
        self.assertIn("unresolved", crossing([1., 4.], [3., 5.], 3.))

    def test_common_lags_for_depth_endpoints(self):
        cover = dict(leaves=[dict(lag_scales=[[1., 1.]]*2, state="unresolved")])
        target = sum(transfer(cover, 16, .75, 256, 64)["nominal_K"])/2
        result = study(cover, target, 16, 256, 64)
        self.assertTrue(result["all_straddle"])
        a, b = result["crossing_hull"]
        self.assertLess(a, .75)
        self.assertGreater(b, .75)
        self.assertEqual(result["leaves"][0]["state"], "unresolved")
