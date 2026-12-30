import unittest

import numpy as np

from benchmarks.feedback_solid import L
from benchmarks.feedback_solid_dual_clip import paired, study, symmetric_prism


class ReflectionPair(unittest.TestCase):
    def test_asymmetric_field(self):
        case = symmetric_prism(6, 4)
        x = np.array(case["structure"]["nodes_m"])
        T = 310.+4*(x[:, 0]-x[:, 1])/L
        u = np.zeros_like(x)
        u[:, 0] = 1e-5*x[:, 0]
        info, points, w, _, samples = paired(case)(case, u, T, 2., order=3)
        p = np.array(points)
        self.assertGreater(np.ptp(samples), .5)
        np.testing.assert_allclose(samples, 310.+4*(p[:, 0]-p[:, 1])/L, rtol=0, atol=1e-12)
        self.assertAlmostEqual(w.sum(), info["intercepted_W"])
        self.assertAlmostEqual(w.sum()+info["missed_W"], 2.)
        self.assertEqual(len(p), info["rays"])

    def test_paired_rebalance(self):
        row, = study(rises=(17.,))["rows"]
        self.assertLess(abs(row["residual_W"]), 1e-10)
        self.assertLess(row["temperature_difference_K"], 1e-8)
        self.assertAlmostEqual(row["peak_K"], 317.623209, places=5)
