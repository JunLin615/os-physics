import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics.contact_heat import relocation_profile


class Distance(unittest.TestCase):
    def test_nonuniform_transport(self):
        x = np.array([[0., 0.], [1., 0.], [2., 0.], [1., 1.]])
        z = np.array([[[0., 1., 7., 4.], [-2., 2., 4., 0.]],
                      [[9., 1., 0., 7.], [8., -5., -7., 3.]]])
        q = np.array([[1., 0., 2., 2.], [2., 3., 1., 7.]])
        cost = np.tile(np.linalg.norm(x[:, None]-x, axis=2), (2, 1)).ravel()
        for maximize in (True, False):
            sign = -1 if maximize else 1
            p = relocation_profile(q, z, maximize=maximize, positions_m=x)
            objective = np.repeat((sign*z).min(axis=1), 4, axis=0)
            for radius in (0., .01, .5, 1., 1.5, 2.):
                ref = linprog(objective.ravel(), A_ub=cost[None], b_ub=[radius*q.sum()],
                              A_eq=np.repeat(np.eye(8), 4, axis=1), b_eq=q.ravel())
                self.assertTrue(ref.success)
                y = np.interp(radius, p["mean_distance_m"], p["exposure_K"])
                self.assertAlmostEqual(y, sign*ref.fun)

    def test_plateau(self):
        opts = dict(maximize=True, positions_m=[[0., 0.], [1., 0.]])
        for q in ([[0., 0.]], [[0., 1.]]):
            r = relocation_profile(q, [[[1., 2.]]], **opts)
            self.assertEqual(r["mean_distance_m"], [0.])
        with self.assertRaises(ValueError):
            relocation_profile([[1., 2.]], [[[0., 0.]]], maximize=True, positions_m=[[0., 0.]]*2)

    def test_reverse_order(self):
        from benchmarks.shoe_strip_motion import contrast

        def single(a):
            return dict(lower=dict(mean_distance_m=[0.], exposure_K=[a], total_J=1.),
                        upper=dict(mean_distance_m=[0.], exposure_K=[a], total_J=1.))

        self.assertIsNone(contrast(single(2.), single(1.))["first_overlap_mean_distance_m"])
