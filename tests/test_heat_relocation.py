import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.shoe_strip_motion import contrast
from os_physics.contact_heat import relocation_profile


class Relocation(unittest.TestCase):
    def test_budget_by_transport_lp(self):
        q = np.array([[2., 1., 3.], [5., 2., 1.]])
        z = np.array([[[1., 2., 5.], [-2., 3., 1.]], [[5., 1., 1.], [2., 1., 2.]]])
        # Independent variables for every origin, substep and destination.
        cost = np.tile(1-np.eye(3)[:, None, :], (2, 2, 1)).ravel()
        equality = np.repeat(np.eye(6), 6, axis=1)
        objective = np.repeat(z[:, None, :, :], 3, axis=1).ravel()
        for maximize in (True, False):
            p = relocation_profile(q, z, maximize=maximize)
            sign = -1 if maximize else 1
            for f in (0., .05, .33, .7, 1.):
                ref = linprog(sign*objective, A_ub=cost[None], b_ub=[q.sum()*f],
                              A_eq=equality, b_eq=q.ravel())
                self.assertTrue(ref.success)
                self.assertAlmostEqual(np.interp(f, p["fraction"], p["exposure_K"]), sign*ref.fun)

    def test_crossing(self):
        def row(a, b):
            return dict(lower=relocation_profile([[a, 0.]], [[[b, 0.]]], maximize=False),
                        upper=relocation_profile([[a, 0.]], [[[b, 2.]]], maximize=True))

        self.assertAlmostEqual(contrast(row(1., 1.), row(2., 1.))["first_overlap_fraction"], 1/3)
        self.assertEqual(contrast(row(0., 0.), row(0., 0.))["first_overlap_fraction"], 0.)
        with self.assertRaises(ValueError):
            relocation_profile([[-1.]], [[[2.]]], maximize=True)
