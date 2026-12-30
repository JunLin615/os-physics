import unittest

import numpy as np

from benchmarks.panel_layer_strip import layer, model, study, step, STRIP, TIMES


class StripDepth(unittest.TestCase):
    def test_surface_and_reciprocity(self):
        for t in TIMES:
            value, radius = step(t, STRIP)
            point = layer(t, 0, 0)
            self.assertLess(abs(value-point["rise_K"]), radius+point["radius_K"])
            self.assertEqual(layer(t, 0, .0625), layer(t, .0625, 0))
        with self.assertRaises(ValueError):
            layer(.11, 0, 0)

    def test_loading(self):
        with self.assertRaises(ValueError):
            model(2, 4, cells=3)
        grid = model(32, 20, cells=2)["grid"]
        flux = np.reshape(grid["generation_W_m3"], (20, 32)).sum(axis=1)*grid["spacing_m"][0]
        np.testing.assert_allclose(flux, np.arange(-9500., 10000., 1000.))

    def test_same_physical_layer(self):
        for a, b in zip(study()["samples"], study(32, cells=2)["samples"]):
            self.assertEqual(a["both"], b["both"])
            self.assertAlmostEqual(a["staircase_K"], b["staircase_K"])
            self.assertGreater(a["surface_K"], a["detector_only"]["rise_K"])
            self.assertGreater(a["detector_only"]["rise_K"], a["both"]["rise_K"])
            self.assertGreater(a["grid_K"], b["grid_K"])
            self.assertGreater(a["grid_K"], a["staircase_K"]+a["staircase_radius_K"])
