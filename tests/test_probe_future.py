import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from os_physics.probe_coverage import bias_prediction


class Future(unittest.TestCase):
    def test_exact_normal_projection(self):
        data = [[[300., 300.1], [301., 301.1], [303., 303.1]]]
        p = bias_prediction(data, [[0., 0.]]*3, [-.4, -.4], .02)
        width = .02*np.sqrt(2*p["cutoff"]*(1+1/3))
        self.assertAlmostEqual(p["lower_K"][0], -.3-width)
        self.assertAlmostEqual(p["upper_K"][0], -.3+width)
        self.assertTrue(p["retained"][0])

    def test_independent_joint_minimum(self):
        y = np.array([[0., .12], [0., .17], [0., .18]])
        box = np.array([[0., .02], [-.01, .03], [0., .04], [-.2, .1]])
        p = bias_prediction(y[None], box[:-1], box[-1], .02)
        for side in ("lower_K", "upper_K"):
            z = p[side][0]

            def score(b):
                r = np.r_[y[:, 1], z]-b
                return np.sum((r-np.clip(r, *box.T))**2)/.0008

            self.assertAlmostEqual(minimize_scalar(score).fun, p["cutoff"], places=8)

    def test_infeasible(self):
        data = [[[0., 1.], [0., -1.]]]
        self.assertFalse(bias_prediction(data, [[0., 0.]]*2, [0., 1.], .02)["retained"][0])
        with self.assertRaises(ValueError):
            bias_prediction(data, [[0., 0.]]*2, [1., 0.], .02)
