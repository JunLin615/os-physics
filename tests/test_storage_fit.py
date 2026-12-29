import unittest

import numpy as np

from benchmarks.storage_fit import study
from os_physics.identify import solve


class StorageFit(unittest.TestCase):
    def test_split_and_held_implicit_step(self):
        one = solve(**study(False))
        self.assertEqual(one["rank"], 4)
        self.assertIsNone(one["std"])
        self.assertGreater(one["holdout"][-1]["unresolved_mixed_sensitivity"], .01)
        both = solve(**study())
        self.assertEqual(both["rank"], 6)
        np.testing.assert_allclose(both["estimates"], [2e6, 3e6, 1e4, -2e4, 6, -.04])
        # The cooling observation equals -1.5 times twice the first ramp
        # minus the second specimen's ramp. Variance includes its own sensor.
        energy, flux, tip = both["holdout"]
        self.assertEqual(energy["unit"], "J")
        self.assertAlmostEqual(energy["prediction_std"], .02*np.sqrt(1+2.25*5))
        self.assertAlmostEqual(flux["predicted"], -.58)
        self.assertAlmostEqual(tip["error"], 0., places=7)
        np.testing.assert_allclose(both["std"][2:4], 100*np.sqrt([2.5, 6.5]))
        self.assertAlmostEqual(both["std"][-1], .002/np.sqrt(2))

    def test_scales_and_invalid_binding(self):
        for scales in ({}, dict(da=1., db=0., dk=1.), dict(da=1., db=1., dk=1., a=1.)):
            with self.assertRaisesRegex(ValueError, "slope_scales"):
                solve(**dict(study(), slope_scales=scales))
        data = study()
        data["experiments"][-1]["model"]["conductivity_law"]["slope_W_mK2"] = [np.eye(3).tolist()]
        with self.assertRaisesRegex(ValueError, "scalar material"):
            solve(**data)
