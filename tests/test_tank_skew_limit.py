import unittest

from benchmarks.tank_skew_limit import bracket


class SkewLimit(unittest.TestCase):
    def run_pair(self, b, **options):
        return bracket(dict(a=[1., 0.], b=b), dict(a=1., b=1.), gap_s=0.,
                       bias_W=0., radius_W=.25, resets=dict(a=[], b=[]), **options)

    def test_opposite(self):
        # Zero gap enforces a constant shift on each meter. A left pulse
        # needs at least +.75 s and a right pulse at most -.75 s.
        row = self.run_pair([0., 1.])
        self.assertLessEqual(row["lower_s"], 1.5)
        self.assertGreaterEqual(row["feasible_s"], 1.5)
        self.assertLessEqual(row["feasible_s"]-row["lower_s"], 1e-6)
        self.assertGreater(row["searches"], 0)

    def test_equal(self):
        row = self.run_pair([1., 0.])
        self.assertEqual(row["feasible_s"], 0.)
        self.assertEqual(row["searches"], 0)

    def test_excluded(self):
        self.assertEqual(self.run_pair([1., 1.]), dict(excluded_by=["b"]))
        with self.assertRaises(ValueError):
            self.run_pair([1., 1.], resolution_s=0.)
