import unittest

import numpy as np

from benchmarks.pad_drift import CHECK, POINT, design, layouts, readings, sensitivity, tetra


class PadDrift(unittest.TestCase):
    def test_assembly(self):
        for run in layouts()["angled"]+[CHECK]:
            np.testing.assert_allclose(readings(POINT, run), tetra(POINT, run), atol=1e-8, rtol=0)

    def test_temperature_gauge(self):
        p = POINT.copy()
        p[8] *= 1.4
        p[[3, 4, 6]] /= 1.4
        for run in layouts()["angled"]+[CHECK]:
            np.testing.assert_allclose(readings(POINT, run), readings(p, run), atol=1e-9)
        self.assertEqual(design(layouts()["angled"], reference=True)["rank"], 8)

    def test_reference(self):
        warm, loaded, angled = layouts().values()
        self.assertEqual(design(warm)["rank"], 7)
        self.assertNotIn("prediction_std", design(warm, thermometer=True))
        free = design(loaded, thermometer=True)
        self.assertGreater(free["prediction_std"][0], 1e4)
        linked = design(loaded, reference=True, thermometer=True)
        self.assertAlmostEqual(linked["prediction_std"][0], 8.60643, places=4)
        rotated = design(angled, reference=True, thermometer=True)
        self.assertAlmostEqual(rotated["prediction_std"][0], 2.29615, places=4)

    def test_scaled_derivative(self):
        col = sensitivity(lambda p: readings(p, CHECK), POINT)[:, 0]
        shift = POINT.copy()
        shift[0] += .1
        np.testing.assert_allclose(col, readings(shift, CHECK)-readings(POINT, CHECK))

    def test_invalid(self):
        for runs in ([], [(0, 1, 2)], [(1000, 0, .4)]):
            with self.assertRaises(ValueError):
                design(runs)
