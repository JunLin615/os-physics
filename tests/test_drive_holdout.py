from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.drive_holdout import LAG, interpolate, study


class FrequencyHoldout(unittest.TestCase):
    def test_known_delay(self):
        grid = [200., 5000.]
        def delayed(hz):
            return np.array([1j*hz, 1-2j*hz])*np.exp(-2j*np.pi*LAG*hz)
        z = [delayed(f) for f in grid]
        np.testing.assert_allclose(interpolate(grid, z, 2300.)[0], delayed(2300.))
        for hz in [100., *grid, 5100.]:
            with self.assertRaises(ValueError):
                interpolate(grid, z, hz)

    @unittest.skipUnless(find_spec("skfem"), "optional scikit-fem")
    def test_hidden_error(self):
        peak, cycle = study(1, 1, [1000., 1600., 3000., 5000.], [1528., 4000.])
        self.assertGreater(peak["interpolation_rad"][0], 6e-4)
        self.assertLess(peak["spatial_rad"][0], -6e-4)
        np.testing.assert_allclose(np.add(peak["interpolation_rad"], peak["spatial_rad"]),
                                   peak["total_rad"], atol=1e-16)
        self.assertLess(max(map(abs, cycle["total_rad"][:2])), 1e-16)
        self.assertGreater(abs(cycle["interpolation_rad"][2]), 1e-5)
