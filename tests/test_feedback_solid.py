import unittest

import numpy as np

from benchmarks.feedback_solid import L, illuminate, prism, study


class HeatedPrism(unittest.TestCase):
    def test_clipping(self):
        case = prism(3, 2)
        x = np.array(case["structure"]["nodes_m"])
        cells = x[np.asarray(case["structure"]["tetrahedra"])]
        volumes = np.linalg.det(cells[:, 1:]-cells[:, :1])/6
        self.assertGreater(volumes.min(), 0.)
        self.assertAlmostEqual(volumes.sum()/L**3, .5)
        # A rigid translation moves the projected diagonal by half
        # the square side. One corner triangle of area 1/8 is missed.
        u = np.zeros_like(x)
        u[:, 0] = .08*L
        info, points, w, a, temp = illuminate(case, u, 300+x[:, 0]/L, 1.)
        self.assertAlmostEqual(info["missed_W"], .125)
        self.assertAlmostEqual(sum(w), .875)
        np.testing.assert_allclose(temp, 300+np.asarray(points)[:, 0]/L)
        np.testing.assert_allclose(a, 0.)
        with self.assertRaisesRegex(RuntimeError, "injectivity"):
            illuminate(case, -2*x, np.full(len(x), 300.), 1.)

    def test_coupling(self):
        fixed, moving = [study(2, 1, moving=b) for b in (False, True)]
        self.assertAlmostEqual(fixed["trace"][-1]["intercepted_W"], .1)
        self.assertGreater(moving["trace"][-1]["intercepted_W"], .1)
        self.assertGreater(moving["peak_K"], fixed["peak_K"])
        for r in (fixed, moving):
            self.assertLess(r["min_z_m"], 0.)
            self.assertLess(r["matrix_error_W"], 1e-12)
            self.assertLess(abs(r["trace"][-1]["balance_W"]), 1e-11)
            self.assertGreater(r["trace"][-1]["absorbed_W"], r["trace"][0]["absorbed_W"])

    def test_missed_and_unresolved(self):
        miss = study(2, 1, center=(1., 1.))
        self.assertEqual(miss["trace"][0]["missed_W"], .2)
        self.assertEqual(miss["unresolved"], "beam missed")
        self.assertEqual(study(1, 1, iterations=1)["unresolved"], "iteration budget")
