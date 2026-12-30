from fractions import Fraction as Q
from itertools import product
import unittest

from benchmarks.base_probe_airy import _project, airy, mixed, reduction


class StressParity(unittest.TestCase):
    def test_exact_equal_to_unpartitioned(self):
        vectors = [build(i, j, index) for build in (airy, mixed)
                   for i, j in ((0, 1), (0, 2), (1, 2))
                   for index in product(range(2), repeat=3)]
        stress = [[{} for _ in range(3)] for _ in range(3)]
        for d, field in enumerate(vectors):
            for (i, j, k), v in field.items():
                key = k+(d % 3,)
                stress[i][j][key] = stress[i][j].get(key, 0)+v*Q(1, d+1)
        stress[1][1][0, 0, 0, 1] = Q(5, 17)
        expected = _project(vectors, 4, True)(stress)
        self.assertGreater(expected, 0)
        self.assertEqual(reduction(2, 4, coupled=True)(stress), expected)
