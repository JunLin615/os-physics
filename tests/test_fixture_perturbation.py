import unittest

import numpy as np

from benchmarks.fixture_perturbation import compare, study, transient


class ThermalFeedback(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = study("P1", trilinear=True, depth=0, include_temperature=True)
        cls.energy = np.zeros_like(cls.source["thermal_delta_K"])
        cls.energy[21] = 1.e-7

    def test_signed_feedback_closes(self):
        for sign in (-1, 1):
            case = compare(self.source, sign*self.energy, 2, 6.e-6,
                           density=2700., heat_space_order=4)
            first, second = case["history"]
            self.assertGreater(sign*first["reaction_change_N"], 0.)
            self.assertGreater(max(map(abs, second["pressure_feedback_K"])), 1.e-14)
            for row in case["history"]:
                self.assertLess(row["closure_K"], 1.e-15)
                np.testing.assert_allclose(row["station_change_K"],
                                           np.add(row["fixed_path_K"], row["pressure_feedback_K"]),
                                           rtol=0., atol=1.e-15)

    def test_failed_path_and_fixed_nodes(self):
        case = compare(self.source, self.energy, 1, 6.e-6, max_iterations=1,
                       density=2700., heat_space_order=4)
        self.assertEqual(case["perturbed"]["failed_step"], 1)
        self.assertNotIn("history", case)
        with self.assertRaisesRegex(ValueError, "free-node"):
            transient(self.source, 1, first_pulse_J=np.ones_like(self.energy))
