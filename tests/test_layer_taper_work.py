import math
import unittest

from benchmarks.layer_taper_work import brick, quadrature, tetra


class TaperWork(unittest.TestCase):
    def test_exact_monomials(self):
        points, weights = quadrature()
        for i in range(9):
            for j in range(9-i):
                k = 8-i-j
                mean = weights @ (points[:, 0]**i*points[:, 1]**j*points[:, 2]**k)
                exact = math.factorial(i)*math.factorial(j)*math.factorial(k)/math.factorial(10)
                self.assertAlmostEqual(mean, exact, delta=2e-16)

    def test_projection_and_constant(self):
        rows = tetra(6, 2, True)
        for name, row in rows.items():
            self.assertAlmostEqual(row["projected_area_ratio"], 1, places=12)
            self.assertAlmostEqual(row["area_ratio"], {"d11": 0., "d12": .75, "d22": .9375}[name[:3]])
            self.assertTrue(0 < row["relative_squared_error"] < 1)
        self.assertLess(rows["d11-00"]["projected_Pa"], 0)
        self.assertGreater(rows["d11-00"]["direct_Pa"], 0)

    def test_zero_clamp_stress(self):
        for row in brick(6, 4, False).values():
            self.assertTrue(row["exact_trace"])
            self.assertLess(abs(row["weak_Pa"]), 1e-4)
            self.assertLess(abs(row["direct_Pa"]), 1e-4)
