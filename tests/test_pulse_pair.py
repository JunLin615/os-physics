from itertools import product
import unittest

import numpy as np
from scipy.linalg import expm

from os_physics.pulse_pair import asymmetric_pair
from os_physics.pulse_reference import pair_reference


class UnequalBaths(unittest.TestCase):
    args = (1, [.25, .75], [[1, 0], [0, 2]], [[0, .5], [.5, 1]], [4, 4])

    def test_matrix_exponential(self):
        for p, q in [(1, 3), (2, 0), (0, 1)]:
            for h in [0., .5, 2.]:
                for shared in [False, True]:
                    result = asymmetric_pair([1, 2], [p, 2*q], h, *self.args, shared=shared)
                    lo, hi = result["end_difference_K"]
                    a, b = result["correction_K"]
                    self.assertTrue(a > 0 if q > p else b < 0)
                    for i, j in product([0, 1], repeat=2):
                        if shared and i != j:
                            continue
                        x = np.array([0., 0., 1.])
                        for step in range(8):
                            active = (step%4 in (1, 2)) == bool(i if step < 4 else j)
                            system = np.array([[-p-h, h, 4*(active and step < 4)],
                                               [h/2, -q-h/2, 4*(active and step >= 4)],
                                               [0., 0., 0.]])
                            x = expm(system/8) @ x
                        self.assertTrue(lo < x[0]-x[1] < hi)

    def test_equal_rates(self):
        for shared in (False, True):
            ref = pair_reference(2, 1, 3, *self.args, shared=shared)
            row = asymmetric_pair([2, 2], [1, 1], 3, *self.args, shared=shared)
            self.assertEqual(row["end_difference_K"], ref["end_difference_K"]["outward"])
            self.assertEqual(row["correction_K"], (0, 0))

    def test_invalid(self):
        for energy in ([[1, -1], [0, 2]], []):
            with self.assertRaises(ValueError):
                asymmetric_pair([1, 2], [1, 1], 1, 1, self.args[1], energy, *self.args[3:])
        with self.assertRaises(ValueError):
            asymmetric_pair([1, 2], [1, 1], 1, *self.args[:-1], [4, 5], shared=True)
