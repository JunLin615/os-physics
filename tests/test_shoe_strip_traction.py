import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_traction import Traction
from os_physics.contact_front import integrate


class TractionTests(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0., 0.], [1., 0.], [0., 1.]])
        self.faces = np.array([[0, 1, 2]])

    def test_cut_pressure_and_analytic_sliding(self):
        # p=1-2x on x+y<=1. Positive resultant integral is 5/24.
        p = np.array([1., -1., 1.])
        t = np.tile([2., 0.], (3, 1))
        fixed = Traction(self.x, self.faces, [p], 0, .2, 1.)
        f, s = fixed.evaluate(p, t)
        self.assertAlmostEqual(f.sum(), 5/24)
        self.assertAlmostEqual(s["closed_m2"], 3/8)
        self.assertAlmostEqual(s["force_N"][0], 1/24)
        np.testing.assert_allclose(np.array(s["nodal_N"])[:, 0], .2*f)

    def test_return_on_rotation_and_reentry(self):
        p = np.ones(3)
        fixed = Traction(self.x, self.faces, [p], 0, .2, 1.)
        history = []
        for a, v in ((1., [0., .2]), (1., [.3, .25]), (-1., [3., 2.]), (1., [3., 1.8])):
            t = np.tile(v, (3, 1))
            fixed.evaluate(p, 10*t)
            f, s = fixed.evaluate(a*p, t, commit=True)
            reference = integrate(self.x, self.faces, a*p, t, .2, 1., history=history,
                                  entry=True, ramp=True)
            np.testing.assert_allclose(s["nodal_N"], reference["nodal_N"], atol=1e-14)
            history.append((a*p, t))
        self.assertAlmostEqual(s["force_N"][1], -.05)

    def test_fixed_normal(self):
        row, = stroke([0.], fixed=True, ramp=True, entry=True)
        alt, = stroke([0.], fixed=True, ramp=True, entry=True,
                      force_fronts=[row["signed_Pa"]], sample_normal=True)
        np.testing.assert_allclose(alt["force_N"], row["force_N"], atol=1e-12)
        self.assertLess(alt["normal_nodal_L1_N"], 1e-12)
        with self.assertRaises(ValueError):
            stroke([0.], sample_normal=True)
