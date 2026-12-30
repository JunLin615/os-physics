from fractions import Fraction as Q
from itertools import product
import unittest

from benchmarks.base_probe_airy import reduction
from benchmarks.base_probe_stress_fit import correction


class StressFit(unittest.TestCase):
    def test_exact_projection_dominates_proposal(self):
        stress = [[{} for _ in range(3)] for _ in range(3)]
        for i, j, x, y, z, t in product(range(3), repeat=6):
            stress[i][j][x, y, z, t] = Q((i+j+1)*(1+x-y+z+t), 3+x+y+z+i*j)
        exact = reduction(2, 3, coupled=True)(stress)
        estimate = correction(2, 3)(stress)
        self.assertIsInstance(estimate, Q)
        self.assertGreater(estimate, 0)
        self.assertLessEqual(estimate, exact)
        self.assertLess(exact-estimate, exact/10**19)

    def test_ignored_modes_and_invalid_counts(self):
        stress = [[{} for _ in range(3)] for _ in range(3)]
        stress[0][0][1, 2, 0, 1] = Q(2)
        self.assertEqual(correction(1, 1)(stress), 0)
        self.assertGreater(correction(1, 2)(stress), 0)
        for bad in (-1, 0, 1.5, True):
            with self.assertRaises(ValueError):
                correction(bad, 2)
