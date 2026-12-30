import unittest

import numpy as np

from benchmarks.window_survey import request
from os_physics.window_survey import solve


class CommonReference(unittest.TestCase):
    def test_large_common_offset(self):
        data = request()
        ids = data["shared_m"]["reference"]
        data["shared_m"] = dict(first=dict.fromkeys(ids, .1), second=dict.fromkeys(ids, -.2))
        for mode in ("piston", "plane"):
            baseline = solve(**dict(data, remove=mode, shared_m={}))
            result = solve(**dict(data, remove=mode))
            self.assertEqual(result["residual_m"], baseline["residual_m"])
            self.assertEqual(result["residual_sigma_m"], baseline["residual_sigma_m"])
            self.assertEqual(result["chi_square"], baseline["chi_square"])
            self.assertAlmostEqual(result["datum"]["covariance"][0][0], .05)
        np.testing.assert_allclose(result["residual_sigma_m"], 5e-10, atol=0, rtol=1e-12)
        self.assertAlmostEqual(result["chi_square"], 4.)
        raw = solve(**dict(data, remove="none"))
        self.assertEqual(raw["chi_square"], result["raw_chi_square"])
        self.assertAlmostEqual(raw["chi_square"], 724.)
        np.testing.assert_allclose(raw["residual_sigma_m"], np.sqrt(.05))

    def test_nonuniform_noise_and_unequal_errors(self):
        data = request()
        data["csv_text"] = data["csv_text"].replace("1e-9", "2e-9", 1)
        data["shared_m"]["tilt"] = dict(zip(data["shared_m"]["reference"],
                                              [1e-9, -2e-9, 3e-9, -4e-9]))
        result = solve(**data)
        cov = np.diag(np.array([2, 1, 1, 1])**2)*1e-18
        for mode in data["shared_m"].values():
            vector = [mode[key] for key in result["ids"]]
            cov += np.outer(vector, vector)
        raw = np.array(result["raw_m"])
        self.assertAlmostEqual(result["raw_chi_square"], raw @ np.linalg.solve(cov, raw))
        residual = np.array(result["residual_m"])
        self.assertAlmostEqual(result["chi_square"], residual @ np.linalg.solve(cov, residual))
        design = np.column_stack((np.ones(4), np.array(result["xy_m"])-.005))
        expected = np.linalg.inv(design.T @ np.linalg.solve(cov, design))
        np.testing.assert_allclose(result["datum"]["covariance"], expected, rtol=1e-11)
