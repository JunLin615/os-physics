import unittest

import numpy as np

from os_physics import examples, solve


class GenerationLogs(unittest.TestCase):
    def test_distinct_clocks_and_specific_heat(self):
        case = examples.load("thermal-logs")
        out = solve(case)
        reports = out["generation_history"]
        np.testing.assert_allclose(reports["pulse"]["cell_J"], [4, 0])
        np.testing.assert_allclose(reports["ramp"]["cell_J"], [3, 5])
        np.testing.assert_allclose(reports["ramp"]["interval_J"], [.5, 3.5, 4])
        for row, energy in zip(out["intervals"], [2.5, 5.5, 4]):
            self.assertAlmostEqual(row["input_J"], energy)
            self.assertAlmostEqual(row["stored_J"], energy)
        # Enthalpy integral across the 305 K knot for the first cell.
        a, b = out["temperature_K"]
        self.assertGreater(a, 305)
        self.assertLess(b, 305)
        self.assertAlmostEqual(.002*(650*5+(a-305)*(800-5*(a-305))
                                      +(b-300)*(500+30*(b-300))), 12)

    def test_log_trim_and_superposition(self):
        case = examples.load("thermal-logs")
        del case["solid_storage"]
        del case["generation_history"]["pulse"]
        case["generation_history"]["ramp"].update(
            times_s=[-2, 6], generation_W_m3=[[-2000000, 0], [6000000, 0]])
        case.update(capacity_J_K=[1, 1], integrator="exponential",
                    extra_power_W=[[0, 1]]*3)
        case["grid"]["generation_W_m3"] = [1000000, 0]
        out = solve(case)
        np.testing.assert_allclose(out["generation_history"]["ramp"]["interval_J"], [.5, 4, 8])
        np.testing.assert_allclose(out["power_W"], [5, 1])
        self.assertAlmostEqual(sum(out["temperature_K"]), 622.5)

    def test_invalid_log(self):
        for patch in (dict(frame="local"), dict(times_s=[0, 1, 4]),
                      dict(times_s=[0, 0, 5]), dict(law="hold"), dict(source=""),
                      dict(generation_W_m3=[[1, 2]]*4)):
            case = examples.load("thermal-logs")
            case["generation_history"]["ramp"].update(patch)
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                solve(case)
