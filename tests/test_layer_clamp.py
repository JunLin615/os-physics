import unittest

import numpy as np

from benchmarks.layer_brick import study
from benchmarks.layer_clamp import brick, tetra


class Clamp(unittest.TestCase):
    def test_weak_force_and_mirror(self):
        for row in (brick(2, 2, True), tetra(2, "yz", True)):
            np.testing.assert_allclose(row["weak_N"], 0., atol=1e-9)
            for key in ("radial_weak_N", "recovered_N", "radial_recovered_N"):
                np.testing.assert_allclose(row[key][1:], 0., atol=1e-9)
            self.assertLess(np.ptp(list(row["corner_xx_Pa"].values())), 1e-6)

    def test_corner_interpolation(self):
        direct = study(4, 2, True)["sections"]["clamp+"]["mean_stress_Pa"][0]
        self.assertAlmostEqual(brick(4, 2, True)["corner_xx_Pa"]["00"], direct, delta=1e-6)

    def test_zero_clamp(self):
        for row in (brick(2, 2, False), tetra(2, "xyz", False)):
            np.testing.assert_allclose(list(row["corner_xx_Pa"].values()), 0., atol=1e-6)
            for key in ("weak_N", "radial_weak_N", "recovered_N", "radial_recovered_N"):
                np.testing.assert_allclose(row[key], 0., atol=1e-9)
