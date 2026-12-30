import unittest

import numpy as np

from benchmarks.feedback_curved import bundle, study, L


class Curved(unittest.TestCase):
    def test_flat_power_and_first_moments(self):
        rays, row = bundle(2, np.zeros((6, 3)), 45., 30.)
        self.assertAlmostEqual(row["s_W"], .375)
        self.assertAlmostEqual(row["missed_W"], .5)
        for i in range(2):
            self.assertAlmostEqual(sum(r["power_W"]*r["point_m"][i] for r in rays),
                                   .5*L*(.42+.16/3), places=15)

    def test_bowed_cut(self):
        # d_x = -4 a x y. Along the diagonal x = 1-y.
        u = np.zeros((6, 3))
        u[4, 0] = -.002*L
        from scipy.integrate import quad
        from scipy.optimize import brentq
        def width(y):
            return (1-y)*(1-.008*y)-.42
        area = quad(width, .42, brentq(width, .42, .58))[0]/.16**2
        for n in (2, 3):
            rays, row = bundle(n, u, 45., 45.)
            self.assertAlmostEqual(row["intercepted_W"], area, places=12)
            self.assertLess(row["max_error_m"], 1.e-15)
            self.assertTrue(all(r["power_W"] > 0 for r in rays))

    def test_outside_and_budget(self):
        u = np.tile([-.2*L, 0., 0.], (6, 1))
        rays, row = bundle(2, u, 45., 0.)
        self.assertEqual(rays, [])
        self.assertEqual(row["missed_W"], 1.)
        self.assertIn("unresolved", study(2, 45., 0., None, steps=0))
        u[4, 0] = L
        with self.assertRaises(RuntimeError):
            bundle(2, u, 45., 0.)
