import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from benchmarks.probe_shared import cell, reference, study
from os_physics.probe_coverage import shared_bias


class SharedBias(unittest.TestCase):
    def test_point_predictions_and_common_offsets(self):
        y = np.array([[[0., 0.], [1., 2.], [4., 6.]]])
        bounds = np.zeros((3, 2))
        result = shared_bias(y, bounds, .5)
        self.assertEqual(result["dof"], 2)
        self.assertAlmostEqual(result["bias_K"][0], 1.)
        self.assertAlmostEqual(result["score"][0], 4.)
        shifted = y+np.array([.25, -.1, .12])[:, None]+[0., .14]
        again = shared_bias(shifted, bounds, .5)
        self.assertAlmostEqual(again["score"][0], 4.)
        self.assertAlmostEqual(again["bias_K"][0], 1.14)

    def test_distance_against_independent_minimization(self):
        rng = np.random.default_rng(83)
        for times in (2, 3, 4, 7, 11):
            bounds = np.sort(rng.normal(size=(times, 2)), axis=1)
            y = rng.normal(size=(32, times, 2))
            result = shared_bias(y, bounds, .3)
            for row, score in zip(y, result["score"]):
                def objective(b):
                    d = row[:, 1]-row[:, 0]-b
                    return np.sum((d-np.clip(d, *bounds.T))**2)/.18
                self.assertAlmostEqual(score, minimize_scalar(objective).fun, places=9)
        flat = shared_bias([[[0., 0.]]*2], [[-1., 2.]]*2, .3)
        self.assertEqual(flat["score"][0], 0.)

    def test_law_contains_independent_ode(self):
        box = cell([.397, .399], .2, [.26, .31], 5)
        truth = np.diff(reference(.3)[:, 1:], axis=1).ravel()
        self.assertTrue(np.all((box[1:, 0] <= truth) & (truth <= box[1:, 1])))

    def test_time_envelope_masks_changed_zero(self):
        first = study(n=2, runs=64)["retained"][0]
        self.assertLess(first["shared"][1], first["envelope"][1])
        self.assertGreater(first["shared"][0], first["shared"][1])

    def test_invalid(self):
        for bad in ([[0., 0.]], [[1., 0.]]*2, [[0., np.inf]]*2):
            with self.assertRaises(ValueError):
                shared_bias([[[0., 0.]]*2], bad, .02)
