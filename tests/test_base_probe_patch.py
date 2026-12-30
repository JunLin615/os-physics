import unittest

import numpy as np

from benchmarks.base_factor import Elastic
from benchmarks.base_matrix import tensor
from benchmarks.base_probe_tensor import study


class AnisotropicProbe(unittest.TestCase):
    def test_independent_tensor_actions(self):
        for transverse in ((1, 2), (2, 1)):
            model = Elastic(1, transverse=transverse)
            mass, k, load, read, _ = tensor(1, transverse=transverse)
            u = np.sin(np.arange(len(mass)))
            np.testing.assert_allclose(mass @ u, model.mass(u), atol=1e-14)
            np.testing.assert_allclose(k @ u, model.mass(model @ u), atol=1e-8)
            np.testing.assert_allclose(load, mass @ model.base, atol=1e-14)
            self.assertAlmostEqual(float(read.sum()), 5.)

    def test_clipped_patch(self):
        row = study(1, transverse=(2, 1), patch_m=(.08, .02))
        self.assertEqual(row["cells"], [2, 2, 1])
        self.assertAlmostEqual(row["patch"]["coverage"], .75)
        np.testing.assert_allclose(np.subtract(row["patch"]["predicted_m"], row["predicted_m"]),
                                   row["patch"]["minus_point_m"])
