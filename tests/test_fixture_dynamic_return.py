import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_feedback import study
from benchmarks.fixture_inertia import check
from benchmarks.fixture_live import transient


class DynamicCooling(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = study("P1", trilinear=True, include_temperature=True,
                           reverse_z=True, heater_W=1.e-5)

    def test_exponential_matches_direct_endpoints(self):
        old = check(self.source, "consistent", 6e-6, 2, [1], direct=True)
        new = transient(self.source, 2, 6e-6, mass="consistent", density=2700.,
                        frozen=True, exponential=True)
        row = old["refinements"][0]["dynamic"]
        self.assertAlmostEqual(row["mean_nrad"], new["mean_nrad"], 8)
        self.assertAlmostEqual(row["final_nrad"], new["history"][-1]["tilt_nrad"], 8)

    def test_return_and_retries(self):
        fixed = transient(self.source, 2, mass="consistent", density=2700., frozen=True)
        live = transient(self.source, 2, mass="consistent", density=2700.)
        self.assertGreater(abs(live["mean_nrad"]-fixed["mean_nrad"]), 1.e-6)
        for row in live["history"][1:]:
            self.assertGreater(row["iterations"], 1)
            self.assertEqual(row["reaction_N"], row["cooling_force_N"])
            self.assertLess(row["residual_W"], 1.e-10)
            self.assertLess(row["dynamic"]["residual_N"], 1.e-10)
        # At enormous inertia the pressure cannot follow the cooling step.
        cold = transient(self.source, 2, 6e-6, mass="consistent", density=1.e15)
        self.assertAlmostEqual(cold["history"][0]["tilt_nrad"], cold["mean_nrad"], 7)
        damped = transient(self.source, 1, 6e-6, density=2700., alpha_per_s=1.e5)
        self.assertGreater(damped["history"][-1]["dynamic"]["damping_W"], 0.)

    def test_keep_prefix_on_failure(self):
        with patch("benchmarks.fixture_live.advance", side_effect=ArithmeticError("stop")):
            result = transient(self.source, 2, density=2700.)
        self.assertEqual(result["unresolved"], "stop")
        self.assertEqual(len(result["history"]), 1)
        self.assertEqual(result["failed_step"], 1)
        self.assertNotIn("mean_nrad", result)
        for options in [dict(beta_s=1.), dict(density=np.nan), dict(density=2700., beta_s=-1.)]:
            with self.assertRaises(ValueError):
                transient(self.source, 2, **options)
