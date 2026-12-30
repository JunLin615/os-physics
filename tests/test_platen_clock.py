import unittest

import numpy as np

from benchmarks.platen_clock import _operator, adaptive
from benchmarks.platen_feedback import _plate


class Clock(unittest.TestCase):
    def test_static_gram(self):
        x, faces, _, _ = _plate(4)
        op = _operator(x, faces)
        M = op(.075)
        np.testing.assert_allclose(M, op(.125), atol=1e-14)
        np.testing.assert_allclose(M @ np.ones(len(M)), 0., atol=1e-14)
        field = np.r_[0., x[:, 0]]
        self.assertAlmostEqual(field @ M @ field, .007**2+.002**2/12, delta=1e-17)

    def test_balance(self):
        data = adaptive(2, 1e-5)
        self.assertLess(abs(data["defect_J"]), 1e-15)
        self.assertGreater(data["return_K"], data["outward_K"])
