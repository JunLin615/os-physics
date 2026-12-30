import math
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.shoe_strip_window import _response, _kernel, compare


class Window(unittest.TestCase):
    def test_primitive(self):
        q = np.array([0., 100*math.pi, 1e5])
        t = np.array([0., 1e-12, 1e-3])
        h, primitive = _kernel(q, t)
        np.testing.assert_array_equal(primitive[:, 0], 0.)
        for j in (1, 2):
            for i in range(len(q)):
                expected = quad(lambda x: _kernel(q, np.array([t[j]*x*x]))[0][i, 0]*2*x,
                                0., 1., epsabs=1e-25)[0]
                self.assertAlmostEqual(primitive[i, j]/(expected*t[j]), 1., delta=1e-11)

    def test_uniform_mode(self):
        r = _response(np.full((1, 4), .25e-8), .001, .001)
        expected = .1*2*1e-4/math.sqrt(math.pi)/10
        self.assertAlmostEqual(r["end_K"], expected)
        self.assertAlmostEqual(r["exposure_K"], expected*2/3)

    def test_sampling(self):
        r = compare(4, 0, 64)
        self.assertTrue(r["pair_exceeded"])
        self.assertLess(r["projection_defect_J"], 1e-20)
        self.assertGreater(r["binned"]["end_K"], r["uniform"]["end_K"])
        self.assertLess(r["binned"]["exposure_K"], r["uniform"]["exposure_K"])
