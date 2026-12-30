import unittest

import numpy as np

from benchmarks.base_probe_cut import interval, study
from benchmarks.base_probe_ritz import study as modal


class SplitCluster(unittest.TestCase):
    def test_rotation_and_rank(self):
        q = np.array([[3, -4], [4, 3]])/5
        np.testing.assert_allclose(interval(q[0], q[1], 1), [-.5, .5])
        np.testing.assert_allclose(interval([1, 0, 0], [-2, 0, 0], 2), [-2., 0.])

    def test_complete_modes_and_unresolved(self):
        row = study(2, 8)
        self.assertEqual((row["before"], row["through"]), (7, 9))
        a, b, c = modal(2, counts=(7, 8, 9))["trials"]
        self.assertIn("unresolved", b)
        self.assertIn("unresolved", row)
        for key, ref in (("before", a), ("through", c)):
            np.testing.assert_allclose(row[key+"_minus_full_m"][:2], ref["reduced_minus_full_m"],
                                       rtol=0., atol=1e-16)
        with self.assertRaises(ValueError):
            study(2, 9)

    def test_no_prior_modes(self):
        row = study(1, 1)
        self.assertEqual(row["before"], 0)
        low, high = row["orientation_minus_full_m"][1]
        self.assertLess(low, 0.)
        self.assertGreater(high, 0.)
