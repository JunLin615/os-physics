import unittest

from benchmarks.fin_hidden import quadrature
from benchmarks.fin_hidden_bounds import study


class AgeEnclosures(unittest.TestCase):
    def test_extremely_small_rises(self):
        low = study(64)
        high = study(512)
        self.assertTrue(high["separated"])
        for i, a, b in zip((1, 3), low["unit"], high["unit"], strict=True):
            ref = quadrature(i, .0078)
            for key in ("end_K", "mean_K"):
                self.assertTrue(a[key][0] <= b[key][0] < ref[key] < b[key][1] <= a[key][1])
        self.assertGreater(high["unit"][1]["end_K"][0], 1e-20)

    def test_insufficient_resolution(self):
        result = study(4)
        self.assertTrue("unresolved" in result or not result["separated"])
        with self.assertRaises(ValueError):
            study(2)
