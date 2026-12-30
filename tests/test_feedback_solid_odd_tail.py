import unittest

import numpy as np

from benchmarks.feedback_solid_odd_tail import compare, gain, kernel, remainder


class OddTail(unittest.TestCase):
    def test_nested_matrices(self):
        for width in (.16, .8):
            coarse = kernel(3, 24, width, odd_x=True)
            fine = kernel(3, 96, width, odd_x=True)
            upper = coarse+remainder(3, 24, width)
            self.assertGreater(np.linalg.eigvalsh(fine-coarse)[0], 0.)
            self.assertGreater(np.linalg.eigvalsh(upper-fine-remainder(3, 96, width))[0], 0.)
            for slope in (-np.ones(9), np.linspace(-2., 1., 9)):
                a, b, c = [gain(np.linalg.cholesky(x), slope) for x in (coarse, fine, upper)]
                self.assertTrue(0 <= a <= b <= c)

    def test_sampled_gains(self):
        for m in [2, 4]:
            rows = compare(m, 64)["rows"]
            self.assertEqual(len(rows), 92)
            for row in rows:
                self.assertLessEqual(row["gain_lower"], row["gain_upper"])
            if m == 2:
                self.assertGreater(max(row["gain_lower"] for row in rows), 1.2)
            else:
                self.assertLess(max(row["gain_upper"] for row in rows), .9)

    def test_small_cutoff(self):
        with self.assertRaises(ValueError):
            remainder(4, 3)
