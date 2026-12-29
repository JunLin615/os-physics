import unittest

from benchmarks.bath_spots import case
from os_physics import solve


class BathSpots(unittest.TestCase):
    def test_side_patch_temperatures_and_registration(self):
        for run in case(2, 1)["experiments"]:
            result = solve(run["model"])
            for row in run["observations"]:
                if row["path"].startswith("thermometers/"):
                    sensor = result["thermometers"][row["path"].split("/")[1]]
                    self.assertAlmostEqual(sensor["temperature_K"], row["value"], places=9)
                    self.assertAlmostEqual(sensor["area_m2"], 3e-8, places=15)
        with self.assertRaises(ValueError):
            case(shift_um=101)

    def test_misplaced_spots_can_hide_a_conductivity_bias(self):
        # Shifted spots and nominal spots in a *different* material give
        # identical temperature readings, even with the known heater.
        for run in case(2, 1, shift_um=10)["experiments"]:
            model = run["model"]
            model["conductivity_W_mK"] = [6*1.04]
            model["thermal_baths"][1]["h_W_m2K"] *= 1.04/.98
            sensors = solve(model)["thermometers"]
            for row in run["observations"]:
                if row["path"].startswith("thermometers/"):
                    name = row["path"].split("/")[1]
                    error = sensors[name]["temperature_K"] - row["value"]
                    expected = .01*40/7 if name == "check" else 0.
                    self.assertAlmostEqual(error, expected, places=9)
