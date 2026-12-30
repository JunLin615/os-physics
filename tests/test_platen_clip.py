import unittest

import numpy as np

from benchmarks.platen_clip import moments
from benchmarks.platen_feedback import _plate, run


class Clip(unittest.TestCase):
    def test_second_moment(self):
        x, faces, _, _ = _plate(2)
        a, b = np.array([[.001, .0037], [.009, .0037]])
        m = moments(x, faces, a, b, .002, 1.)
        pos = np.r_[0., x[:, 0]]
        # Independent uniform centre and offset variances.
        self.assertAlmostEqual(pos @ m.sum(axis=(0, 1)) @ pos,
                               .005**2+(.008**2+.002**2)/12, delta=1e-17)
        reverse = moments(x, faces, b, a, .002, 1.)
        np.testing.assert_allclose(reverse[::-1, ::-1], m, atol=1e-14)
        with self.assertRaises(ArithmeticError):
            moments(x, faces, a, b, .003, 1.)

    def test_cycle(self):
        r = run(2, 2, 0., width_m=.002, clipped=True, return_stroke=True)
        self.assertAlmostEqual(r["history"][-1]["work_J"], .032)
        self.assertLess(abs(r["history"][-1]["defect_J"]), 1e-14)
