import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_coupled import audit, refine


class CoupledRefinement(unittest.TestCase):
    def test_independent_springs(self):
        eye = csr_matrix(np.eye(2))
        data = refine(eye*2, np.array([4., 1.]), eye, np.array([6., 5.]), 1., 3)
        last = data["history"][-1]
        self.assertEqual(last["active"], [0])
        self.assertEqual(last["compression_N"], 1.5)
        self.assertLess(last["residual_inf_N"], 1.e-30)

    def test_coupon(self):
        for offset, count in ((-10000, 24), (10000, 0)):
            row = audit(offset, 3)
            last = row["history"][-1]
            self.assertEqual(len(last["active"]), count)
            self.assertEqual(row["native"]["active"], last["active"])
            self.assertLess(last["residual_inf_N"], 1.e-30)

    def test_critical(self):
        row = audit(23)
        self.assertTrue("unresolved" in row["native"] or "active" in row["native"])
        self.assertEqual(len(row["history"]), 5)
        self.assertLess(row["history"][-1]["residual_inf_N"], 1.e-25)
