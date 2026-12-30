import unittest

import numpy as np

from benchmarks.shoe_face_iteration import report
from benchmarks.shoe_ode import moments


class Iteration(unittest.TestCase):
    def test_shape_derivative(self):
        w = np.array([2., -1., .2])
        delta = np.array([-.7, .5, .9])
        for d in (np.array([1., -2., -3.]), np.array([-1., 2., 3.]), np.ones(3)):
            # Moving edge has zero pressure.
            diff = (moments(d+1e-5*delta)[1]-moments(d-1e-5*delta)[1])@w/2e-5
            np.testing.assert_allclose(diff, moments(d, w)[1]@delta, atol=1e-10)

    def test_implicit_iteration(self):
        cold, partial, full = report()
        for row in (cold, partial, full):
            self.assertLess(row["fixed_error_K"], 1e-9)
            self.assertLess(row["jacobian_max_error"], 1e-7)
        self.assertGreater(partial["dominant"][0], 1.9)
        self.assertGreater(partial["half_relaxed_radius"], 1.)
        self.assertLess(full["spectral_radius"], .5)
        self.assertLess(cold["spectral_radius"], .01)

    def test_unresolved(self):
        rows = list(report(1.5))
        for row in rows[1:]:
            self.assertIn("unresolved", row)
            self.assertNotIn("dominant", row)
