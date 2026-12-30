import json
from pathlib import Path
import unittest

from benchmarks.bow_ramp import ramp, study


class FiniteSwap(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case["degree"] = 2

    def test_equal_springs(self):
        self.case["tangent_N_m3"] = [2e12]*2
        for row in ramp(self.case, .25):
            for key in ("mean_change_rad", "dissipation_J", "stored_change_J", "work_J"):
                self.assertEqual(row[key], 0.)

    def test_instant(self):
        data = study(2, 0.)
        for key in ("frozen", "coupled"):
            self.assertLess(data[key+"_max_difference_rad"], 1e-10)
            for row in data[key]:
                self.assertLess(abs(row["balance_J"]), 1e-13)
                self.assertEqual(row["work_J"], data[key][0]["work_J"])

    def test_window_across_ramp_end(self):
        data = study(2, .5)
        for key in ("frozen", "coupled"):
            first, second, third = data[key]
            self.assertNotEqual(first["work_J"], second["work_J"])
            self.assertEqual(second["work_J"], third["work_J"])
            self.assertLess(data[key+"_max_difference_rad"], 1e-10)
            for row in data[key]:
                self.assertGreater(row["dissipation_J"], 0.)
                self.assertLess(abs(row["balance_J"]), 1e-13)
        self.assertEqual(data["frozen"][2]["end_delta_K"], [0., 0.])
        self.assertNotEqual(data["coupled"][2]["end_delta_K"], [0., 0.])

    def test_invalid_duration(self):
        for duration in (-.1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                ramp(self.case, duration)
