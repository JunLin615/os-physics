import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.fin_initial import initial_system
from benchmarks.fin_joint_errors import bound


class JointErrors(unittest.TestCase):
    def test_direct_primal(self):
        # Independent sample-space LP: two moments and one first reading
        # formed from the same three corrected samples in each channel.
        w = np.array([[.4, .3, .3], [.7, .2, .1]])
        y = np.array([[-.2, -.3], [3., .6], [7., 3.]])
        data = np.c_[[.02, .05], w@y, [0., 0.], [1., 1.]]
        starts = y[:1]
        result = bound(data, starts, [w], 15., (0., 0.), iterations=128)
        matrix, rhs, _, _ = initial_system(data, starts, 15., 1., (0., 0.))
        # Use finite differences in measured samples to build the primal.
        coeff = []
        for perturb in np.eye(6).reshape(6, 3, 2):
            adjusted = data.copy()
            adjusted[:, 1:3] += w@perturb
            changed, target, _, _ = initial_system(adjusted, starts+perturb[:1], 15., 1., (0., 0.))
            coeff.append((changed-matrix)[:, 0]+rhs-target)
        matrix[:, 3] = 0.
        inequalities = np.c_[matrix, np.array(coeff).T]
        absolute = np.c_[np.zeros((12, 5)), np.vstack((np.eye(6), -np.eye(6)))]
        absolute[:, 3] = [-1.05, -1.]*6
        primal = linprog(np.eye(11)[3], np.vstack((inequalities, absolute)), np.r_[rhs, np.zeros(12)],
                         bounds=[(.95, 1.05), (None, None), (-.5, .5), (0., None)]+[(None, None)]*7)
        self.assertTrue(primal.success)
        self.assertGreater(primal.fun, 0.)
        self.assertAlmostEqual(result["sample_floor_K"], primal.fun, places=7)

    def test_missing_clock(self):
        with self.assertRaises(ValueError):
            bound(np.array([[.02, 0., 0., 0., 1.]]), [[0., 0.]], [], 15., (-1., 1.))
