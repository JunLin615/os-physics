from unittest import TestCase
import numpy as np

from benchmarks.local_pulse import pulse
from benchmarks.stop_feedback import pulse as cooled
from os_physics import solve


class LocalPulse(TestCase):
    def test_reversal(self):
        result = solve(pulse())["fields"]
        for row,expected in zip(result["intervals"],[25/12,5/12]):
            reading = row["stop_feedback"]
            self.assertAlmostEqual(reading["heat_J"],expected)
            self.assertAlmostEqual(sum(reading["sample_heat_J"]),expected)
            self.assertAlmostEqual(reading["compression_N"],625.)
            samples = result["stop_samples"]
            p = np.array(reading["pressure_Pa"])
            coords = np.array(samples["points_m"])
            self.assertAlmostEqual(p@samples["area_weights_m2"],625.)
            np.testing.assert_allclose(p,5e12*np.maximum(0.,coords[:,1]*.001-5e-6))
            self.assertAlmostEqual(reading["mean_temperature_K"],305.)
            self.assertLess(abs(row["imbalance_J"]),1e-10)

    def test_free_temperature(self):
        model = cooled()
        expected = solve(model)["fields"]
        spec = model["thermal"]["stop_feedback"]
        del spec["bracket_N"]
        spec["slope_W_m2K_Pa"] = spec.pop("slope_W_m2K_N")*1e-4
        actual = solve(model)["fields"]
        np.testing.assert_allclose(expected["history_K"],actual["history_K"],atol=1e-7,rtol=0)
        for a,b in zip(actual["intervals"],expected["intervals"]):
            self.assertAlmostEqual(a["stop_feedback"]["heat_J"],b["stop_feedback"]["heat_J"],places=6)
            self.assertLess(abs(a["imbalance_J"]),1e-10)
        spec["max_iterations"] = 1
        with self.assertRaisesRegex(RuntimeError,"interval 0"):
            solve(model)
