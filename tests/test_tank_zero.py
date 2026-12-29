import unittest

from benchmarks.tank_zero import request, solve


class MeterZero(unittest.TestCase):
    def test_open_scale(self):
        data, _ = request()
        r = solve(**data)
        self.assertEqual(r["rank"], 10)
        self.assertEqual(r["effective_observations"], 66)
        self.assertEqual(r["status"], "unresolved")
        self.assertNotIn("zero_std_W", r)
        self.assertNotIn("holdout", r)

    def test_two_off_readings(self):
        data, truth = request(off=True)
        # Heater-on readings alone admit a scale change that absorbs any
        # nearby zero. Two off readings therefore set the zero independently.
        data["efficiency_fit"]["readings"].append([0, 4, .21, .04])
        r = solve(**data)
        self.assertAlmostEqual(r["profiled_zero_W"], .17, places=7)
        self.assertAlmostEqual(r["zero_std_W"], .04/5**.5, places=7)
        self.assertAlmostEqual(r["power_chi_square"], 1.25, places=7)

    def test_recover_heat(self):
        data, truth = request(off=True, bias=-.12)
        r = solve(**data)
        self.assertAlmostEqual(r["profiled_zero_W"], -.12, places=7)
        self.assertAlmostEqual(r["holdout"]["heat"]["total_exported_J"], truth, places=7)
        data["efficiency_fit"]["readings"] = []
        with self.assertRaises(ValueError):
            solve(**data)
