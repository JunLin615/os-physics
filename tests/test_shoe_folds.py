import unittest

from benchmarks.shoe_folds import balance, study


class GradientFold(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = study()

    def test_tangent(self):
        evaluate = balance()
        h = 1e-4
        for t in (12., 14., 16.):
            difference = (evaluate(t+h)["dt_s"]-evaluate(t-h)["dt_s"])/(2*h)
            self.assertAlmostEqual(evaluate(t)["derivative_s_K"], difference, delta=1e-8)
        with self.assertRaises(ArithmeticError):
            evaluate(4.)

    def test_split(self):
        fold = self.record["fold"]
        self.assertAlmostEqual(fold["dt_s"], 1.520535833, places=8)
        self.assertLess(abs(fold["derivative_s_K"]), 1e-10)
        below, tangent, above, farther = self.record["steps"]
        self.assertEqual(len(below["brackets"]), 2)
        self.assertTrue(all("unresolved" in b for b in below["brackets"]))
        self.assertIn("unresolved", tangent)
        low, high = [b["root"] for b in above["brackets"]]
        self.assertLess(low["derivative_s_K"], 0.)
        self.assertGreater(high["derivative_s_K"], 0.)
        self.assertAlmostEqual(high["end_K"]-low["end_K"], .02475647, places=7)
        self.assertEqual(above["trials"][0]["compression_N"], 0.)
        self.assertAlmostEqual(farther["trials"][1]["temperature_K"][1],
                               farther["brackets"][1]["root"]["end_K"], delta=1e-6)

    def test_production_substitution(self):
        for row in self.record["steps"][2:]:
            for bracket in row["brackets"]:
                check, root = bracket["substitution"], bracket["root"]
                self.assertTrue(0 < root["area_m2"] < 1e-4)
                self.assertAlmostEqual(check["area_m2"], root["area_m2"], delta=1e-12)
                self.assertAlmostEqual(check["compression_N"], root["compression_N"], delta=1e-5)
                self.assertLess(abs(check["residual_J"]), 1e-7)
                self.assertLess(abs(bracket["residual_J"]), 1e-10)
