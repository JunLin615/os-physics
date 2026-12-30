import unittest

import numpy as np

from benchmarks.feedback_solid_bdf import advance


class BDF(unittest.TestCase):
    def test_linear_ramp_and_storage(self):
        samples = []
        final, audit = advance(np.zeros(1), np.zeros((1, 1)), np.eye(1),
                               lambda _: np.array([2.]), 1., 10, scales=(0., 1.),
                               observe=lambda i, t: samples.append((i, t[0])))
        self.assertAlmostEqual(final[0], 1.)
        self.assertAlmostEqual(audit["input_J"], 1.)
        for i, t in samples:
            self.assertAlmostEqual(t, (i/10)**2)
        self.assertLess(audit["max_nodal_defect_J"], 1e-13)
        self.assertLess(audit["max_step_defect_J"], 1e-13)

    def test_coupled_capacity_feedback_convergence(self):
        C = np.array([[2., 1.], [1., 3.]])
        initial = np.array([1., .5])
        errors = []
        for steps in (16, 32, 64):
            x, audit = advance(initial, 2*C, C, lambda u: C @ u, 1., steps)
            errors.append(abs(x-np.exp(-1.)*initial).max())
            self.assertLess(audit["max_nodal_defect_J"], 1e-13)
        self.assertLess(errors[2], errors[0]/12)
        with self.assertRaises(ValueError):
            advance(initial, C, C, lambda u: u, 1., 0)

    def test_negative_extrapolations_are_reported(self):
        _, audit = advance(np.ones(1), np.eye(1), np.eye(1),
                           lambda u: np.exp(20*(u-1.))*0.1, 1., 2)
        self.assertLess(audit["negative_extrapolation_W"], 0.)
