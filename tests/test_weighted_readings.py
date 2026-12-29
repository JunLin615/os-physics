import unittest

import numpy as np

from benchmarks.section_bias import study
from os_physics.identify import solve


class WeightedReadings(unittest.TestCase):
    def test_flux_bias_and_single_noise_scale(self):
        results = [solve(**study(4, mode)) for mode in ("minus", "plus", "mean")]
        minus, plus, mean = [r["estimates"][0] for r in results]
        np.testing.assert_allclose([minus, plus, mean], [4.2108235, 3.8304571, 4.0138799])
        # Average the two gradients before inference, using one power sensor.
        a, b, c = [r["std"][0] for r in results]
        self.assertAlmostEqual(1/c, .5/a+.5/b, places=6)
        self.assertLess(abs(results[2]["holdout"][0]["prediction_z"]), 1)
        self.assertTrue(all(abs(r["holdout"][0]["prediction_z"]) > 7 for r in results[:2]))

    def test_differential_temperature(self):
        data = study(2, "mean")
        run = data["experiments"][1]
        run["observations"] = [dict(weights={"temperature_K/0": 1., "temperature_K/11": -1.},
                                    value=-10., sigma=.02)]
        row = solve(**data)["holdout"][0]
        self.assertEqual(row["unit"], "K")
        self.assertAlmostEqual(row["error"], 0.)

    def test_invalid(self):
        data = study(2, "mean")
        row = data["experiments"][0]["observations"][0]
        for weights in ({}, {"temperature_K/0": 1., "heat_sections/plus/net_W": -1.},
                        {"temperature_K/0": True}, {"temperature_K/0": 0.},
                        {"temperature_K/0": 1.}):
            row.update(weights=weights)
            with self.assertRaises(ValueError):
                solve(**data)
