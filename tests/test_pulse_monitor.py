import unittest

import numpy as np

from os_physics import examples


class PulseMonitor(unittest.TestCase):
    def test_two_clocks(self):
        steps = examples.solve("workflow/pulse_monitor")["steps"]
        assembly = steps["mount"]["fields"]
        dynamic = assembly["vibration"]
        self.assertEqual(dynamic["equilibrium_time_s"], 3.)
        self.assertEqual(dynamic["transient"][7]["tie_tension_N"], [0.])
        for name, surface in dynamic["observations"].items():
            preload = assembly["observations"][name]["history"][dynamic["stage"]]
            for state, sample in zip(surface["history"], dynamic["transient"], strict=True):
                self.assertEqual(state["time_s"], sample["time_s"])
                self.assertEqual(state["temperature_K"], preload["temperature_K"])
                np.testing.assert_allclose(state["displacement_m"],
                    preload["displacement_m"]+np.array(sample["relative_m"])[surface["nodes"]])
        detector = steps["detector"]["fields"]
        same, shifted = detector["exposures"]
        self.assertAlmostEqual(same["far"]["missed_J"]*1e9, 20.)
        self.assertAlmostEqual(same["far"]["charge_C"]*1e9, 30.)
        self.assertGreater(shifted["reading_rad"][0], same["reading_rad"][0])
        # Uniform spacing and constant photocurrent allow direct trapezoid weights.
        angles = np.array([row["reading_rad"] for row in detector["samples"]])
        expected = np.average(np.tan(angles), axis=0, weights=[1]+[2]*9+[1])
        np.testing.assert_allclose(same["reading_rad"], np.arctan(expected), atol=1e-15)

    def test_decision(self):
        rows = examples.solve("workflow/pulse_design")["steps"]["compare"]["fields"]["rows"]
        base, soft, tight = [r["values"] for r in rows]
        self.assertGreater(soft["margin_rad"], 0.)
        self.assertLess(base["margin_rad"], 0.)
        self.assertGreater(soft["sampled_stress_Pa"], base["sampled_stress_Pa"])
        self.assertGreater(tight["max_tension_N"], base["max_tension_N"])
        self.assertEqual(tight["min_tension_N"], 0.)
