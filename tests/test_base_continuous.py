import unittest

import numpy as np

from benchmarks.base_continuous import interval, study


class ContinuousClock(unittest.TestCase):
    def test_shifted_knots(self):
        # A continuous corner not at a nominal trigger or an endpoint.
        run = interval([0., 1., 3.], lambda x: abs(x-1.), [.73, 2.], [1., -.2],
                       .5, 5, 1e-12)
        self.assertAlmostEqual(run["minimum"]["offset_s"], .27)
        self.assertAlmostEqual(run["minimum"]["witness_rad"], -.254)
        self.assertAlmostEqual(run["maximum"]["witness_rad"], .67)

    def test_interior_bound(self):
        # Weighted sum of two quadratics peaks at 0.17, where neither
        # constituent peaks. Both use the same timing error.
        def sample(t):
            return -(t-1.67)**2
        for depth in (0, 4, 12):
            row = interval([0, 3], sample, [1., 2.], [.5, .5], .5, depth, 1e-12)
            lo, hi = row["maximum"]["range_rad"]
            self.assertLessEqual(lo, -.25)
            self.assertGreaterEqual(hi, -.25)
        self.assertLess(hi-lo, 1e-8)
        self.assertLess(max(row["three_offsets_rad"]), -.27)
        for guard in [-1, np.inf]:
            with self.assertRaises(ValueError):
                interval([0, 3], sample, [1], [1], .5, 1, guard)

    def test_support(self):
        row = study(2)
        three = row["three_offsets_rad"]
        self.assertAlmostEqual(three[1], np.dot(row["reference"]["reference_rad"], row["weights"]))
        self.assertGreater(row["maximum"]["range_rad"][0], max(three)+.2e-6)
