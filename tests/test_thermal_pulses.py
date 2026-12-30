import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm

import os_physics
from os_physics.thermal_pulses import advance


class Pulses(unittest.TestCase):
    def test_detached(self):
        case = json.loads((Path(__file__).parents[1]/"examples/thermal_pulses.json").read_text())
        a, b = os_physics.solve(case)["history"]
        x = (np.exp(-.75)-np.exp(-.25))/2
        np.testing.assert_allclose(a["end_rise_K"], [1+x, 1-x], atol=1e-14, rtol=0)
        np.testing.assert_allclose(b["integral_K_s"], a["end_rise_K"], atol=1e-14, rtol=0)

    def test_consistent_mass(self):
        C = np.array([[2., .5], [.5, 3.]])
        K = np.array([[3., -2.], [-2., 2.]])
        start = np.array([.3, -.6])
        times = [1., .3, 0., .3]
        Q = np.array([[0, 2], [-1, 0], [1, 1], [0, .5]])
        y, integral, defect = advance(C, K, start, 1., times, Q)
        B = np.zeros((4, 4))
        B[:2, :2] = -np.linalg.solve(C, K)
        B[2:, :2] = np.eye(2)
        state = np.r_[start, 0., 0.]
        last = 0.
        for i in np.argsort(times):
            state = expm((times[i]-last)*B) @ state
            state[:2] += np.linalg.solve(C, Q[i])
            last = times[i]
        np.testing.assert_allclose(np.r_[y, integral], state, atol=2e-14, rtol=0)
        np.testing.assert_allclose(defect, 0., atol=2e-14)

    def test_validation(self):
        for c, k, t in ((0, 1, .1), (1, -1, .1), (1, 1, -.1), (1, 1, np.inf)):
            with self.assertRaises(ValueError):
                advance([[c]], [[k]], [0], 1, [t], [[2]])
        with self.assertRaises(ValueError):
            advance(np.eye(2), [[1, 1], [0, 1]], [0, 0], 1, [], [])
