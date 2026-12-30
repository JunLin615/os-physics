from decimal import Decimal
from fractions import Fraction as F
import unittest

from benchmarks.panel_shared_spill import shared_margin


class SharedRootGap(unittest.TestCase):
    def test_upper_witness_and_lost_training_fit(self):
        def study(n, late=0, holdout=None):
            rows = [([0], 0), ([0], late)]*12
            return shared_margin([([0], 0)], rows, [1, 2], [[1, 2]]*2, [[1, 1]]*2,
                                 1, [(0, 1, .5), (1, 2, 1)], F(1, 20), n, holdout)
        # The optimal early allocation is 2/3, independently of the
        # number of tangents. The analytic radius is irrational.
        exact = 1-(Decimal(2)/3).sqrt()
        first, refined = study(1), study(16)
        for result in (first, refined):
            lo, hi = map(Decimal, result["root_model_K"])
            self.assertLess(lo, exact)
            self.assertGreater(hi, exact)
        self.assertLess(refined["root_gap_upper_K"], first["root_gap_upper_K"]/1000)
        # A 3/4 late requirement can pass the sole tangent at f=1.
        # The actual fraction sqrt(1/2) fails, invalidating this witness.
        lost = study(1, F(1, 2), [1])
        self.assertIn("root_upper_unresolved", lost)
        self.assertNotIn("root_model_K", lost)
