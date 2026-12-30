import unittest

import numpy as np

from benchmarks.platen_feedback import _plate, run
from benchmarks.platen_window import sensor, compare


class Window(unittest.TestCase):
    def test_affine(self):
        for n in (1, 4, 12):
            x, f, _, _ = _plate(n)
            w = sensor(x, f)
            self.assertAlmostEqual(w.sum(), 1.)
            np.testing.assert_allclose(w @ x, [.009, .0037], atol=1e-15)

    def test_exposure(self):
        r = compare(2, 4, return_stroke=True)
        self.assertGreater(r["return_K"], r["outward_K"])
        self.assertLess(r["defect_J"], 1e-14)
        with self.assertRaises(ValueError):
            run(2, 4, sensor=lambda x, f: np.zeros(len(x)))
        with self.assertRaises(ValueError):
            compare(3, 3)
