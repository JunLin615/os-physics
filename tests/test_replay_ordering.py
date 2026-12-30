import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_ordering import inspect


class Ordering(unittest.TestCase):
    def test_known_inverse(self):
        a = csr_matrix(np.eye(2))
        b = csr_matrix([[1., .5], [.5, 1.]])
        result = inspect(a, b, np.array([1., 0.]))
        self.assertAlmostEqual(result["coefficient_shift_m"], 2/3)
        for row in result["orderings"].values():
            self.assertEqual(row["runs"]["first_union"]["stored"], 4)
            self.assertEqual(row["runs"]["first"]["stored"], 2)
            self.assertEqual(row["first_padding_m"], 0)
            self.assertAlmostEqual(row["common_pattern_m"], 2/3)
            self.assertLess(row["runs"]["second"]["error_m"], 1e-15)

    def test_no_rescaling(self):
        a = csr_matrix(np.eye(2))
        with self.assertRaisesRegex(ValueError, "diagonals"):
            inspect(a, a*2, np.ones(2))
