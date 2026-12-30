import math
import unittest

import numpy as np

from os_physics.contact_path_error import _variation, bound
from os_physics.contact_trace import trace
from benchmarks.shoe_partner_curve import stretch


class ChordError(unittest.TestCase):
    def test_analytic_work(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        plate = np.column_stack([np.zeros(3), yz])
        x = np.array([plate, plate*[1., 2., 1.]])
        prior = math.inf
        for n in (1, 2, 4, 8):
            r = bound(yz, [[0, 1, 2]], x, [[1., .3, .2], [2., .3, .2]], 1., 10., .2, steps=n)
            self.assertGreaterEqual(r["work_J_m2"], stretch(n)["difference_J_m2"])
            self.assertLess(r["work_J_m2"], prior)
            prior = r["work_J_m2"]
        zero = bound(yz, [[0, 1, 2]], [plate, plate], [[1., .3, .2], [2., .4, .2]], 1., 10., .2)
        self.assertLess(zero["work_J_m2"], 1e-14)

    def test_curved_cap_and_trial(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        plate = np.column_stack([np.array([0., -1., 0.]), yz])
        x = np.array([plate, plate*[1., 2., 1.]])
        args = yz, [[0, 1, 2]], x, [[1., .3, .2], [2., .3, .2]]
        # C=.2*(u+.3/u), plastic speed=.306/u²-.02, u=1+t.
        exact = .2*(.3*math.log(2.)+.306*.3*3/8-.03)
        for n in (1, 4, 16):
            chord = trace(*args, [.35, .2], 1., 10., .2, reentry="reset", steps=n)
            r = bound(*args, 1., 10., .2, steps=n)
            base = bound(*args, 1., 10., .2, steps=n, normalized=False)
            self.assertLessEqual(r["work_J_m2"], base["work_J_m2"])
            self.assertLess(abs(chord["loss_J_m2"][0]-exact), r["work_J_m2"])

    def test_rational_variation(self):
        n = [.12, -.4, .21, .8]
        d = [.28, -1., 1.]
        t = np.linspace(.2, .7, 10001)
        y, error, variation = _variation(n, d, t[0], t[-1])
        delta = np.polynomial.polynomial.polyval(t, n)/np.polynomial.polynomial.polyval(t, d)
        delta -= np.linspace(*y, len(t))
        self.assertLess(abs(delta).max(), error)
        self.assertLess(abs(np.diff(delta)).sum(), variation)
