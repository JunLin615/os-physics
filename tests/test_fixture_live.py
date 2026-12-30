import unittest

import numpy as np

from benchmarks.fixture_bathstep import switch
from benchmarks.fixture_feedback import study
from benchmarks.fixture_live import sample_events, transient
from benchmarks.fixture_transfer import BATH


class LivePressure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = study("P1", trilinear=True, include_temperature=True,
                           heater_W=1.e-5, reverse_z=True)

    def test_frozen_matches_original_direct_solution(self):
        old = switch(self.source, 1, 299.98, .004, 2)
        run = transient(self.source, 2, frozen=True)
        first, middle, last = run["history"]
        self.assertAlmostEqual(last["outgoing_W"]-last["incoming_W"], old["direct_final_W"], 13)
        self.assertEqual(first["cooling_force_N"], last["cooling_force_N"])
        self.assertNotEqual(first["reaction_N"], last["reaction_N"])
        self.assertAlmostEqual(run["mean_nrad"], .25*(first["tilt_nrad"]+last["tilt_nrad"])
                               +.5*middle["tilt_nrad"])

    def test_equilibrium_with_both_masses(self):
        for mass in ("lumped", "consistent"):
            run = transient(self.source, 1, bath_K=BATH, mass=mass)
            first, last = run["history"]
            self.assertAlmostEqual(first["tilt_nrad"], self.source["history"][-1]["tilt_nrad"])
            np.testing.assert_allclose(first["excess_K"], last["excess_K"], atol=1.e-9, rtol=0.)
            self.assertLess(last["residual_W"], 1.e-10)
            self.assertEqual(last["incoming_W"], 0.)
            self.assertGreater(last["dissipation_WK"], 0.)

    def test_updates_and_exhaustion(self):
        run = transient(self.source, 1, mass="consistent")
        first, last = run["history"]
        self.assertNotEqual(first["cooling_force_N"], last["cooling_force_N"])
        self.assertEqual(last["reaction_N"], last["cooling_force_N"])
        self.assertLess(last["residual_W"], 1.e-10)
        self.assertEqual(len(first["excess_K"]), 45)
        failed = transient(self.source, 1, max_iterations=1)
        self.assertEqual(failed["failed_step"], 1)
        self.assertNotIn("mean_nrad", failed)
        self.assertEqual(len(failed["history"]), 1)

    def test_endpoints(self):
        rows = [dict(time_s=0., excess_K=[1., -1., 0.]), dict(time_s=1., excess_K=[1., 2., -1.])]
        self.assertEqual([e["station"] for e in sample_events(rows)], [1, 2])
