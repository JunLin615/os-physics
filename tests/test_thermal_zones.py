import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.thermal_slopes import solve


class SharedDrift(unittest.TestCase):
    def test_disjoint_hot_zones(self):
        case = json.loads((Path(__file__).parents[1]/"studies/thermal_zones.json").read_text())
        row = solve(**case)
        # The hotter record is exactly 319 K plus the common Hermite
        # correction on each segment. Opposite middle slopes would give
        # two parabolas, each with a hot duration sqrt(1/2).
        self.assertAlmostEqual(row["independent"]["outer_duration_s"][1], np.sqrt(2), places=5)
        lo, hi = row["maximum"]["duration_s"]
        self.assertLessEqual(lo, np.sqrt(.5))
        self.assertGreaterEqual(hi, np.sqrt(.5))
        self.assertLess(hi-lo, 5e-6)
        rates = row["maximum"]["witness"]["rates_K_s"]
        self.assertEqual(rates["left"], rates["right"])
        self.assertEqual(row["minimum"]["duration_s"], [0., 0.])

    def test_named_slopes_and_overlap(self):
        # On [0,1], A is hot after .25, B before .75.
        result = solve([0, 1], {"A": [319, 323], "B": [323, 319]},
                       {"B": [-4, -4], "A": [4, 4]}, 320, .5, error_K=.1)
        for key in ("minimum", "maximum"):
            self.assertEqual(result[key]["duration_s"], [1., 1.])
            rates = result[key]["witness"]["rates_K_s"]
            np.testing.assert_allclose(np.subtract(rates["A"], rates["B"]), 8)

    def test_cold_interior_in_second_record(self):
        with self.assertRaisesRegex(ValueError, "nonpositive Kelvin"):
            solve([0, 1], {"a": [300]*2, "b": [1]*2},
                  {"a": [0]*2, "b": [0]*2}, 320, 8)
