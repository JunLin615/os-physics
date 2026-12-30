import unittest

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix

from benchmarks.fixture_events import crossings


class BathEvents(unittest.TestCase):
    def test_two_crossings_hidden_between_equal_signs(self):
        matrix = csr_matrix([[2., -1.], [-1., 2.]])
        args = matrix, np.full(2, -.2), np.ones(2), [], np.array([-.2, 1.8]), [0], 3.
        coarse = crossings(*args, 1)
        self.assertEqual(len(coarse["unresolved"]), 1)
        self.assertFalse(coarse["isolated"])
        fine = crossings(*args, 120)
        self.assertFalse(fine["unresolved"])
        self.assertEqual(len(fine["isolated"]), 2)

        def value(t):
            return np.exp(-t)-np.exp(-3*t)-.2

        for item, root in zip(fine["isolated"], [brentq(value, 0., .5), brentq(value, .5, 3.)]):
            self.assertLess(item["start_s"], root)
            self.assertGreater(item["end_s"], root)

    def test_flat_zero_not_cleared(self):
        row = crossings(csr_matrix([[1.]]), np.zeros(1), np.ones(1), [],
                        np.zeros(1), [0], 1., 4)
        self.assertEqual(len(row["unresolved"]), 4)
        self.assertFalse(row["isolated"])
