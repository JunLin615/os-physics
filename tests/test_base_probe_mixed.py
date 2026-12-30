from collections import defaultdict
from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_airy import dual, gradient, mixed, reduction


class MixedStress(unittest.TestCase):
    def test_equilibrium_and_free_faces(self):
        for i, j in ((0, 1), (0, 2), (1, 2)):
            field = mixed(i, j, (2, 1, 3))
            self.assertTrue(field)
            divergence = defaultdict(int)
            traction = defaultdict(int)
            for (a, b, k), value in field.items():
                self.assertEqual(field[b, a, k], value)
                for key, term in gradient({k: value}, b):
                    divergence[a, key] += term
                for side in ((1,) if b == 0 else (-1, 1)):
                    traction[a, b, side, k[:b]+k[b+1:]] += side**k[b]*value
            self.assertFalse(any(divergence.values()))
            self.assertFalse(any(traction.values()))

    def test_strict_enrichment_and_exact_projection(self):
        stress = [[{} for _ in range(3)] for _ in range(3)]
        field = mixed(1, 2, (1, 0, 1))
        for (i, j, key), value in field.items():
            stress[i][j][key+(3,)] = value
        energy = sum(field.get(k, 0)*v for k, v in dual(field).items())/7
        self.assertIsInstance(energy, Q)
        self.assertLess(reduction(2, 4)(stress), energy)
        self.assertEqual(reduction(2, 4, coupled=True)(stress), energy)
