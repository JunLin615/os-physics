import unittest

import numpy as np

from benchmarks.rail_forecast import case
from os_physics.identify import solve


class Rail(unittest.TestCase):
    def test_force_moment_and_chord(self):
        r = solve(**case(2, 2))
        expected = np.array([-1e-4, -700., -14/3, -700., -14/3])
        self.assertEqual([row["unit"] for row in r["forecasts"]], ["rad", "N", "N m", "N", "N m"])
        np.testing.assert_allclose([row["predicted"] for row in r["forecasts"]], expected)
        relative_var = (.0002/.08)**2+2*(.1/2)**2
        np.testing.assert_allclose(r["forecast_covariance"], relative_var*np.outer(expected, expected),
                                   rtol=1e-6)

    def test_linear_mesh_and_invalid_chord(self):
        data = case(2, 1)
        chord, force = solve(**data)["forecasts"][:2]
        self.assertGreater(chord["predicted"]+1e-4, 8*chord["parameter_std"])
        self.assertLess(abs(force["predicted"]+700.), .5)
        data["forecasts"][0]["readings"][0]["path"] = "structure/chord_y_rad/0/0"
        with self.assertRaisesRegex(ValueError, "increasing x"):
            solve(**data)
