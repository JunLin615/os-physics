import math
import unittest

import numpy as np

from benchmarks.shoe_strip_preheat import compare
from benchmarks.shoe_strip_product import _product


class Preheat(unittest.TestCase):
    def test_late_window(self):
        # A unit flux in the first ms leaves a decaying half-space tail.
        _, (r,) = _product(np.zeros((1, 2)), np.array([1., 0., 0.]).reshape(3, 1, 1),
                           np.ones((4, 1)), lambda p: np.zeros((1, 1)), .001, 3,
                           duration_s=.003, start=2)
        scale = 2*1e-4/(10*math.sqrt(math.pi))
        end = math.sqrt(3)-math.sqrt(2)
        mean = (3**1.5-2*2**1.5+1)*2/3
        self.assertAlmostEqual(r["end_K"]/scale, end, delta=1e-13)
        self.assertAlmostEqual(r["exposure_K"]/scale, mean, delta=1e-13)

    def test_superposition(self):
        rows = compare(2)["stages"]
        for key in rows["all"]:
            total = sum(rows[label][key] for label in ("preparation", "outward", "return"))
            self.assertAlmostEqual(total/rows["all"][key], 1., delta=1e-12)
        self.assertGreater(rows["preparation"]["exposure_K"], rows["return"]["exposure_K"])
