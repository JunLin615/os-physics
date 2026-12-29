import unittest

import numpy as np

from benchmarks.pressure_design import case
from os_physics.identify import solve


class PressureDesign(unittest.TestCase):
    def test_cancellation(self):
        generic = solve(**case())
        self.assertEqual(generic["designs"]["air"]["rank"], 4)
        r = solve(**case("cancel"))
        self.assertEqual(r["rank"], 3)
        self.assertEqual(r["designs"]["air"]["rank"], 3)
        self.assertEqual(r["designs"]["immersed"]["rank"], 4)
        self.assertEqual(r["designs"]["length"]["rank"], 4)
        self.assertAlmostEqual(r["holdout"][0]["error"]*1e9, 0.)
        self.assertAlmostEqual(r["holdout"][1]["error"]*1e9, 150/7)

    def test_independent_modulus(self):
        r = solve(**case("thickness"))
        self.assertEqual(r["rank"], 4)
        np.testing.assert_allclose(r["estimates"], [-8e-6, 2e-5, 1.5/70e9, 70e9])
        self.assertAlmostEqual(r["std"][-1]/70e9, 4e-9/(.004*6e6/70e9))
        self.assertLess(r["holdout_chi_square"], 1e-12)
