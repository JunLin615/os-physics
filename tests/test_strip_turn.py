import math
import unittest

import numpy as np

from benchmarks.shoe_strip_turn import compare
from os_physics.contact_front import integrate


class StripTurn(unittest.TestCase):
    def test_oblique_segment(self):
        x = [[0., 0.], [1., 0.], [0., 1.]]
        p = [1.]*3
        args = (x, [[0, 1, 2]], p, [[1., 1.]]*3, 1., 1.)
        history = [(p, [[1., 0.]]*3)]
        full, force = [integrate(*args, history=history, ramp=True, entry=True, work=work)
                       for work in (True, False)]
        expected = np.array([1/math.cosh(1.), math.tanh(1.)])/2
        self.assertNotIn("loss_J", force)
        for r in (force, full):
            np.testing.assert_allclose(r["force_N"], expected, atol=1e-15, rtol=0.)
        self.assertAlmostEqual(full["loss_J"], .5*math.log(math.cosh(1.)))
        with self.assertRaises(ValueError):
            integrate(*args, history=history, ramp=True)

    def test_rebalance(self):
        r = compare(4, 0, 1)
        self.assertLess(r["peak_residual_N"], 1e-10)
        self.assertTrue(r["pair_exceeded"])
        self.assertGreater(abs(r["change_N"][2]), 1e-6)
        self.assertGreater(r["withdrawal_J"], r["return_J"])
