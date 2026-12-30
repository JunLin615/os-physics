import unittest

from benchmarks.replay_bath_balance import balance, case, heating, solve


class BathBalance(unittest.TestCase):
    def test_cold(self):
        data = case()
        row = solve(**data)
        audit = balance(data, row)
        self.assertEqual(audit["roots_N"], [81.69219942122479])
        self.assertLess(abs(audit["closure_N"]), 1.e-50)
        self.assertLess(abs(audit["heat_error_W"]), 1.e-12)
        self.assertLess(abs(audit["compression_error_N"]), 1.e-8)
        perturbed = balance(data, dict(row, mean_temperature_K=row["mean_temperature_K"]+.01))
        self.assertGreater(perturbed["contributions_N"]["thermal"], .1)
        self.assertLess(abs(perturbed["closure_N"]), 1.e-50)

    def test_hot_brackets(self):
        for bracket, reference in (([0, 1], 0.), ([1, 100], 4.9172), ([100, 1000], 671.498)):
            data = heating(bracket)
            row = solve(**data)
            result = balance(data, row)
            self.assertEqual(len(result["roots_N"]), 3)
            self.assertAlmostEqual(float(result["reference_N"]), reference, places=3)
            self.assertLess(abs(result["closure_N"]), 1.e-49)
            self.assertLess(abs(result["compression_error_N"]), 1.e-7)
            self.assertEqual(result["secant_gain"] > 1, bracket == [1, 100])
        with self.assertRaisesRegex(ValueError, "isolate"):
            balance(heating([0, 1000]), row)
        with self.assertRaisesRegex(ValueError, "contact"):
            balance(data, dict(row, compression_N=0.))

    def test_changed_model(self):
        data = case()
        data["model"]["order"] = 1
        with self.assertRaisesRegex(ValueError, "nominal"):
            balance(data, {})
