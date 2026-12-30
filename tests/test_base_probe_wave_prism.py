import unittest

import numpy as np

from benchmarks.base_probe_wave_prism import element, study


class WavePrism(unittest.TestCase):
    def test_prism_rigid_modes_and_shear(self):
        yz = np.array([[0., 0.], [.05, .05], [0., .05]])
        k, m = element(.02, yz)
        volume = .02*.05**2/2
        self.assertEqual(np.linalg.matrix_rank(k), 12)
        self.assertGreater(np.linalg.eigvalsh(m)[0], 0.)
        translate = np.tile([1., 0., 0.], 6)
        self.assertAlmostEqual(translate @ m @ translate, 1200*volume)
        shear = np.zeros((6, 3))
        shear[3:, 1] = .02
        self.assertAlmostEqual(shear.ravel() @ k @ shear.ravel(), 960000*volume)
        shear[:, 0] -= np.tile(yz[:, 0], 2)
        np.testing.assert_allclose(k @ shear.ravel(), 0., atol=1e-11)

    def test_error_survives_restriction(self):
        row = study(6, 2, "yz")
        self.assertTrue(max(map(abs, row["full_minus_line_m"])) < 1e-15)
        self.assertAlmostEqual(row["full_minus_echo_m"][-1]*1e9, 29.748, delta=.001)
        self.assertIn("splits a repeated mode", row["unresolved_48"])
        default = study(6, 2)
        self.assertGreater(default["reduced_minus_echo_m"][-1], 10e-9)
