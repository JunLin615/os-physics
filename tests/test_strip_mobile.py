import unittest

import numpy as np
from scipy.special import erfcx

from benchmarks.shoe_strip_mobile import _advance, _bath, compare
from benchmarks.shoe_strip_window import compare as insulated


class Mobile(unittest.TestCase):
    def test_orthogonal(self):
        yz = .01*np.array([[0, 0], [1, 0], [0, 1], [1, 1]])
        faces = np.array([[0, 1, 2], [2, 1, 3]])
        q = np.indices((3, 4)).reshape(2, -1).T*np.pi/.01
        B = _bath(q, yz, faces, np.ones(4), 24, 2.)
        np.testing.assert_allclose(B, 2*np.eye(len(q)), atol=1e-13)
        p = np.array([-1., 1., -1., 1.])
        partial = _bath(q, yz, faces, p, 24, 2.)
        self.assertAlmostEqual(partial[0, 0], .5)

    def test_robin(self):
        h = 5000.
        exact = (1-erfcx(h*1e-4/10))/h
        errors = []
        for n in (4, 64):
            r = _advance(np.zeros((1, 2)), np.ones((n, 1)), [np.array([[h]])]*n, .001)
            errors.append(abs(r["end_K"]/exact-1))
            self.assertAlmostEqual(r["bath_J"]/(.001*.01**2), h*r["exposure_K"])
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[1], 1e-4)

    def test_adiabatic(self):
        a = compare(2, 0, 8, 2, slope=0.)
        b = insulated(2, 0, 8)
        for k in ("binned", "uniform"):
            self.assertEqual(a[k]["bath_J"], 0.)
            for field in ("end_K", "exposure_K"):
                self.assertAlmostEqual(a[k][field], b[k][field], delta=1e-18)
