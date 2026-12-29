import unittest
from unittest.mock import patch

from scipy.optimize import least_squares

import numpy as np

from benchmarks.coupon_gain import case
from os_physics import solve
from os_physics.identify import solve as identify


def product():
    """Independent linear GLS on gain*area and gain*area/L(mount)."""
    runs = case("none")["experiments"][:3]
    t, e, length = np.loadtxt(runs[0]["model"]["csv_text"].splitlines()[1:], delimiter=",").T
    temp = np.array([83.,97.,109.])
    E = np.polyval(np.polyfit(t,e,1), temp)
    L = np.polyval(np.polyfit(t,length,2), temp)
    rows = [run["observations"][0] for run in runs]
    S = np.array([list(r["shared"].values()) for r in rows])
    R = S@S.T + np.diag([r["sigma"]**2 for r in rows])
    # F = E*p - E*L*q. Center L for numerical conditioning.
    X = np.column_stack((E*1e-4, E*(1-L)))
    Q = np.linalg.solve(R,X).T
    cov = np.linalg.inv(Q@X)
    params = cov @ Q @ [r["value"] for r in rows]
    w = np.array([1e-4,1.])
    return w@params, w@cov@w


class Gain(unittest.TestCase):
    def test_free(self):
        result = identify(**case("none"))
        self.assertEqual(result["rank"], 2)
        self.assertIsNone(result["std"])
        null = np.array([0.,1.,-1.])
        np.testing.assert_allclose(result["unresolved_log_projector"], np.outer(null,null)/2, atol=1e-7)
        p, _ = product()
        for row in result["profiles"]["gain"]:
            self.assertAlmostEqual(row["delta_chi_square"], 0., places=6)
            self.assertAlmostEqual(row["estimates"][1]*row["value"], p, places=11)

    def test_profile_retries_only_free_coordinates(self):
        data = case("none")
        data["profiles"] = {"gain": [1.02]}
        seeds = []

        def optimizer(fun, seed, **kwargs):
            if len(seed) == 2:
                seeds.append(seed.copy())
                if len(seeds) == 1:
                    raise ValueError("trial left table")
            return least_squares(fun, seed, **kwargs)

        with patch("os_physics.identify.least_squares", optimizer):
            row = identify(**data)["profiles"]["gain"][0]
        self.assertEqual(row["warm_start_error"], "trial left table")
        self.assertTrue(row["retry_from_initial"])
        np.testing.assert_array_equal(seeds[1], [0., 0.])
        self.assertAlmostEqual(row["estimates"][2], 1.02)
        self.assertAlmostEqual(row["delta_chi_square"], 0., places=6)

    def test_gain_or_area(self):
        p, var = product()
        for anchor, j, value, sigma in (("gain",2,1.02,.002), ("area",1,1e-4,2e-7)):
            result = identify(**case(anchor))
            self.assertEqual(result["rank"], 3)
            self.assertAlmostEqual(result["estimates"][j], value)
            k = 3-j
            self.assertAlmostEqual(result["estimates"][k], p/value)
            expected = (var + (p*sigma/value)**2)/value**2
            self.assertAlmostEqual(result["std"][k]**2/expected, 1., places=5)
            if anchor == "gain":
                for row in result["profiles"]["gain"]:
                    self.assertAlmostEqual(row["delta_chi_square"], ((row["value"]-value)/sigma)**2)

    def test_indication(self):
        model = case()["experiments"][0]["model"]
        result = solve(model)["restraint"]
        self.assertAlmostEqual(result["indicated_N"][0], 1.02*result["reaction_N"][0])
        self.assertAlmostEqual(result["indicated_covariance_N2"][0][0],
                               1.02**2*result["covariance_N2"][0][0])
        for gain in (True, -1, 0, float("inf")):
            model["restraint"]["force_gain"] = gain
            with self.assertRaises(ValueError):
                solve(model)
