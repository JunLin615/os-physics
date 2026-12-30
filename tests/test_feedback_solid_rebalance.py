import unittest

import numpy as np
from scipy.optimize import root

from benchmarks.feedback_solid_rebalance import absorb, film, kernel, study


class Rebalance(unittest.TestCase):
    def test_normal_film(self):
        T = np.linspace(301., 359., 100)
        q, slope = film(T)

        def source(t):
            return absorb(np.ones(len(T)), np.zeros(len(T)), t)

        np.testing.assert_allclose(q, source(T), atol=1e-13)
        np.testing.assert_allclose(slope, (source(T+.0001)-source(T-.0001))/.0002,
                                   rtol=1e-6, atol=1e-9)

    def test_fixed_power_refinement(self):
        for row in study(2, 1024, [2., 10., 17.5])["rows"]:
            T = np.array(row["temperature_K"])
            G = kernel(2, 2048, paired=True)

            def residual(t):
                return t-300.-row["incident_W"]*G @ film(t)[0]

            ref = root(residual, T, tol=1e-12)
            self.assertLess(abs(ref.fun).max(), 1e-8)
            self.assertGreater(np.linalg.norm(ref.x-T), 1e-7)
            self.assertLess(np.linalg.norm(ref.x-T), row["radius_K"])
            self.assertLess(abs(ref.x.mean()-T.mean()), row["mean_radius_K"])

    def test_failed_search_preserved(self):
        row, = study(4, 256, [17.5])["rows"]
        self.assertIn("unresolved", row)
        self.assertNotIn("radius_K", row)
