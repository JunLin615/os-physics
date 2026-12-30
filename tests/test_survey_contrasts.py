import unittest

import numpy as np

from benchmarks.window_survey import request
from os_physics.window_survey import solve


class SignedReference(unittest.TestCase):
    def setUp(self):
        self.data = request()
        self.ids = self.data["shared_m"]["reference"]
        self.data["shared_m"]["x"] = dict(zip(self.ids, [-.1, .1, -.1, .1]))

    def test_gradient_is_absorbed(self):
        result = solve(**self.data)
        self.assertAlmostEqual(result["chi_square"], 4.)
        np.testing.assert_allclose(result["residual_sigma_m"], 5e-10, rtol=1e-12, atol=0)
        self.assertAlmostEqual(result["datum"]["covariance"][1][1], (.1/.003)**2)
        raw = solve(**dict(self.data, remove="none"))
        self.assertEqual(raw["raw_chi_square"], raw["chi_square"])
        self.assertEqual(raw["chi_square"], result["raw_chi_square"])
        self.assertAlmostEqual(raw["chi_square"], 50**2/9.25 + 4*(12**2 + 1))
        piston = solve(**dict(self.data, remove="piston"))
        self.assertAlmostEqual(piston["chi_square"], 4*(12**2 + 1))

    def test_distinct_signed_saddle_survives(self):
        self.data["shared_m"]["saddle"] = dict(zip(self.ids, [-2e-9, -2e-9, 2e-9, 2e-9]))
        result = solve(**self.data)
        self.assertAlmostEqual(result["chi_square"], 4/17)
        np.testing.assert_allclose(result["residual_sigma_m"], np.sqrt(4.25)*1e-9,
                                   rtol=1e-12, atol=0)

    def test_missing_rank(self):
        self.data["csv_text"] = self.data["csv_text"].replace("0.008", "0.002")
        with self.assertRaisesRegex(ValueError, "unresolved datum"):
            solve(**self.data)
