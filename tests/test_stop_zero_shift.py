import unittest

from benchmarks.stop_datum import case
from os_physics import solve


class CommonReset(unittest.TestCase):
    def test_shifted_support(self):
        train = solve(case(shifted=True, relative=True))
        for limit in (20., 30., 34., 36., 40.):
            data = solve(case(shifted=True, relative=True, zero_shift_nm=limit))
            self.assertEqual(train["boxes"], data["boxes"])
            if limit < 35.:
                self.assertEqual(data["possible_zero_shift_m"], [])
            else:
                (lo, hi), = data["inside_zero_shift_m"]
                self.assertAlmostEqual(lo, 35.e-9, places=16)
                self.assertEqual(hi, limit*1.e-9)

    def test_incompatible_held_readings(self):
        model = case(shifted=True, relative=True, zero_shift_nm=50.)
        item = model["holdouts"]["0.18"]["observed_m"]
        item["extension"] = [x-40.e-9 for x in item["extension"]]
        self.assertEqual(solve(model)["possible_zero_shift_m"], [])
        for name, job in model["holdouts"].items():
            self.assertTrue(solve(dict(model, holdouts={name: job}))["inside_zero_shift_m"])

    def test_fixed_shift(self):
        model = case(shifted=True, relative=True)
        # A non-dyadic-looking fixed shift within the compatible interval.
        model["holdout_zero_shift_m"] = [39.1e-9]*2
        result = solve(model)
        self.assertEqual(result["inside_zero_shift_m"], [model["holdout_zero_shift_m"]])
        self.assertEqual(result["holdouts"][0]["status"], "inside")
        model.pop("holdouts")
        with self.assertRaises(ValueError):
            solve(model)
