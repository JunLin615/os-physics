import itertools
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.fin_ratio import P, channel, compare, prediction, weights


class RatioTests(unittest.TestCase):
    def test_integrals(self):
        t = np.array([0., .00001, .2, 2., 50.])
        y = np.array([1., .3, 4., 5., 2.])
        for method in ("left", "linear", "right"):
            w = weights(t, method)
            self.assertTrue((w >= 0).all())
            np.testing.assert_allclose(w.sum(axis=1), -np.expm1(-P*t[-1])/P, rtol=1e-13)
        ref = [quad(lambda x: np.exp(-p*x)*np.interp(x, t, y), 0., t[-1], points=t)[0] for p in P]
        np.testing.assert_allclose(weights(t, "linear")@y, ref, rtol=1e-13)

    def test_corners(self):
        w = weights([0., .2, 40., 100.], "linear")
        y = np.array([1., 2., 3., 4.])
        ratios = []
        for signs in itertools.product((-1, 1), repeat=7):
            a, b = w@(y+.2*np.array(signs[:4])+.4*signs[4])+.1*np.array(signs[5:])
            ratios.append(b/a)
        out = channel(w, y, np.array([.1, .1]), .2, .4)
        np.testing.assert_allclose(out["ratio"], [min(ratios), max(ratios)], rtol=1e-13)

    def test_gain_and_domain(self):
        self.assertAlmostEqual(prediction(3.74382), .601698, places=6)
        self.assertAlmostEqual(prediction(15.), .828118, places=6)
        self.assertEqual(prediction(np.inf), 1.)
        y = np.array([[0., 0.], [1., 5.], [3., 15.]])
        np.testing.assert_allclose(compare([0, 1, 2], y, tail_bound=0.)["double_ratio"], 1.)
        self.assertIsNone(compare([0, 1, 2], y)["double_ratio"])
        with self.assertRaises(ValueError):
            weights([0, 1, 1], "linear")
