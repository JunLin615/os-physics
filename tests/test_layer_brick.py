import unittest

import numpy as np

from benchmarks.layer_brick import rule, study


class Brick(unittest.TestCase):
    def test_partial_face(self):
        grid = np.linspace(0., 1., 4)
        nodes = np.linspace(0., 1., 7)
        integral = sum(w*v for _, w, v in rule(grid, .13, .81, [.3, .47]))
        np.testing.assert_allclose(integral @ nodes**2,
                                   [(.81**3-.13**3)/3, .81**2-.13**2], atol=1e-15)

    def test_cold_material_jump(self):
        for key, values in study(4, 2, False)["sections"].items():
            expected = 0. if key == "clamp+" else 3.5e6
            np.testing.assert_allclose(values["mean_stress_Pa"], [expected]+[0]*5, atol=1e-6)

    def test_symmetry_and_weak_load(self):
        for a, t in ((2, 1), (6, 2)):
            data = study(a, t, True)
            self.assertLess(data["free_residual_N"], 1e-9)
            np.testing.assert_allclose(data["weak_N"], [[350, 0, 0], [-350, 0, 0]], atol=1e-9)
            for key, values in data["sections"].items():
                xx, yy, zz, xy, yz, zx = values["mean_stress_Pa"]
                self.assertAlmostEqual(yy, zz, delta=1e-6)
                self.assertAlmostEqual(xy, zx, delta=1e-6)
                if key.startswith(("center", "full")):
                    np.testing.assert_allclose([xy, yz, zx], 0, atol=1e-6)
            self.assertLess(data["sections"]["clamp+"]["mean_stress_Pa"][0], 0)
