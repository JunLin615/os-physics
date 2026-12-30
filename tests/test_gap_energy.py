from fractions import Fraction as Q
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_energy import bounds, coercivity


class Energy(unittest.TestCase):
    def test_skew_and_negative(self):
        # The skew part does no work. Symmetric eigenvalues 1 and 3.
        lam = coercivity(csr_matrix([[2., 4.], [-2., 2.]]))
        self.assertLessEqual(lam, 1)
        self.assertGreater(lam, .99)
        matrix = csr_matrix([[1., 2.], [2., 1.]])
        self.assertIn("unresolved", bounds(matrix, [0, 1], [0, 0], [0, 0], Q(1)))

    def test_sharp_single_spring(self):
        # Unit bar and spring. With applied load 2, zero gap and trial
        # displacement 0, the exact displacement and compression are 1.
        data = bounds(csr_matrix(np.eye(1)), [0], [Q(-2)], [Q(-2)], Q(1))
        self.assertGreaterEqual(data["compression_error_N"], 1)
        self.assertAlmostEqual(data["compression_error_N"], 1)

    def test_false_gram_rejected(self):
        from unittest.mock import patch
        with patch("numpy.linalg.cholesky", return_value=np.eye(2)):
            self.assertIsNone(coercivity(csr_matrix([[1., 0.], [0., -1.]])))
