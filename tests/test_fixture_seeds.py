import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_seeds import pair
from benchmarks.fixture_transfer import BATH, SIZE


class SeedPair(unittest.TestCase):
    def test_uniform_robin_and_contact(self):
        result = pair(1, 1, True, thermal_plane=1, thermal_layers=1)
        uniform = result["uniform"]["history"]
        gradient = result["gradient"]["history"]
        # Uniform expansion leaves the shoe clear. Initial cooling is solely
        # the known background Robin film. One update recovers the slab law.
        x, y, z = SIZE
        self.assertAlmostEqual(uniform[0]["tilt_nrad"], 0., places=7)
        self.assertEqual(uniform[0]["extra_W"], 0.)
        self.assertAlmostEqual(uniform[0]["total_W"], x*y*2500*(300.1-BATH))
        self.assertAlmostEqual(uniform[0]["mismatch_K"], (300.1-BATH)*z/(z+100/2500))
        self.assertGreater(gradient[0]["extra_W"], .02)
        self.assertAlmostEqual(gradient[0]["total_W"]-gradient[0]["extra_W"],
                               x*y*2500*(299.9-BATH))
        for history in (uniform, gradient):
            self.assertLess(history[-1]["mismatch_K"], 1e-9)
            self.assertLess(abs(history[-1]["balance_W"]), 1e-9)
        a, b = (np.array(result[k]["thermal_delta_K"]) for k in ("uniform", "gradient"))
        diff = result["gradient_minus_uniform"]
        self.assertEqual(diff["max_abs_delta_K"], np.linalg.norm(a-b, np.inf))
        self.assertLess(diff["max_abs_delta_K"], 2e-9)
        self.assertEqual(diff["tilt_nrad"], gradient[-1]["tilt_nrad"]-uniform[-1]["tilt_nrad"])

    def test_exhaustion(self):
        data = pair(1, 1, False, thermal_plane=1, thermal_layers=1, max_steps=1)
        self.assertNotIn("gradient_minus_uniform", data)
        for key in ("uniform", "gradient"):
            self.assertIn("unresolved", data[key])
            self.assertEqual(len(data[key]["history"]), 1)

    def test_failed_first_start(self):
        with patch("benchmarks.fixture_seeds.feedback",
                   side_effect=[RuntimeError("failed"), dict(history=[{}])]):
            data = pair(1, 1, False, thermal_plane=1, thermal_layers=1)
        self.assertEqual(data["uniform"]["unresolved"], "failed")
        self.assertEqual(data["gradient"]["history"], [{}])
        self.assertNotIn("gradient_minus_uniform", data)

    def test_invalid_study(self):
        for kwargs in [dict(max_steps=False), dict(tolerance_K=np.inf), dict(thermal_plane=0)]:
            with self.assertRaises(ValueError):
                pair(1, 1, False, **kwargs)
