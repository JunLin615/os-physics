import unittest

from benchmarks.feedback_solid_motion_pair import study


class MovingPair(unittest.TestCase):
    def test_lower_turn(self):
        result = study(rise=14., offset=.00001)
        self.assertLess(result["moving"]["incident_W"], result["incident_W"])
        self.assertLess(result["incident_W"], result["fixed_W"])
        self.assertTrue(.013 < result["difference_K"] < .015)
        a, b = result["pair"]
        for row in (a, b):
            self.assertLess(row["residual_W"], 1e-10)
            self.assertLess(row["tangent"]["residual_W"], 1e-10)
            rates = [r["real_per_s"] for r in row["tangent"]["rates"]]
            self.assertAlmostEqual(*rates, delta=.001)
        cold, hot = sorted((a, b), key=lambda row: row["peak_K"])
        self.assertGreater(cold["tangent"]["rates"][0]["real_per_s"], 4.)
        self.assertLess(hot["tangent"]["rates"][0]["real_per_s"], -4.)
