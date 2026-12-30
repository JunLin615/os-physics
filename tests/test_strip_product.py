import math
import unittest

import numpy as np

from benchmarks.shoe_strip_mobile import _advance
from benchmarks.shoe_strip_product import _product, compare


class Product(unittest.TestCase):
    def test_brief_closure(self):
        # Unit source and h(t) = 1000 max(1-100t, 0) over normalized time.
        h = 1000.
        means, (r,) = _product(np.zeros((1, 2)), np.ones((1, 1, 1)),
                               np.array([[1.], [-99.]]),
                               lambda p: np.array([[h*max(0., p[0])]]), .001, 3)
        self.assertAlmostEqual(means[0], h*.005*.01**2)
        step = 2*1e-4/(10*math.sqrt(math.pi))
        net = 1/(1+h*step*4/15*.01**1.5)
        self.assertAlmostEqual(r["end_K"]/step, net, delta=1e-14)
        self.assertGreater(r["bath_J"], 0.)

    def test_constant_matrix(self):
        q = np.array([[0., 0.], [1000., 0.]])
        B = np.array([[3000., -1500.], [-1500., 5000.]])
        power = np.array([[1., .5], [3., -.5], [2., 0.]])
        reference = _advance(q, power, [B]*3, .001)
        _, (r,) = _product(q, power[:, :, None], np.ones((4, 1)), lambda p: B, .001, 12)
        for k, value in reference.items():
            self.assertAlmostEqual(r[k]/value, 1., delta=1e-11)

    def test_binned(self):
        r = compare(bins=2, level=0, ny=4, nz=2, order=8)
        self.assertTrue(r["pair_exceeded"])
        self.assertLess(r["binned"]["bath_J"], r["uniform"]["bath_J"])
        with self.assertRaises(ValueError):
            compare(time_order=0)
