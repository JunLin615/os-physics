import unittest

from benchmarks.bath_bias import case
from os_physics.identify import solve


class BiasTests(unittest.TestCase):
    def test_early_holdout(self):
        result = solve(**case())
        self.assertAlmostEqual(result["estimates"][0], 23758.221, places=2)
        self.assertLess(result["chi_square"], 1e-10)
        self.assertLess(result["holdout"][0]["error"], -.47)
        self.assertLess(result["holdout"][1]["error"], -1.6e-9)
        self.assertGreater(result["holdout_chi_square"], 4000)
