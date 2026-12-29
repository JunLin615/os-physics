from copy import deepcopy
import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics.identify import solve


def fixture(kind):
    path = Path(__file__).parents[1]/f"studies/support_{kind}.json"
    return json.loads(path.read_text(encoding="utf-8"))


class SupportTests(TestCase):
    def test_bath_contrast_and_uncertainty(self):
        case = fixture("heat")
        original = deepcopy(case)
        r = solve(**case)
        self.assertEqual(case, original)
        self.assertEqual(r["units"], ["W/K", "W/K"])
        np.testing.assert_allclose(r["estimates"], [2, 1])
        # Differentiate steady heat balance at the analytical solution.
        jac = np.array([[-1, -1], [-5/3, 1/3]])
        cov = .05**2 * np.linalg.inv(jac.T @ jac)
        np.testing.assert_allclose(r["covariance"], cov)
        grad = np.array([-1/3, -4/3])
        row = r["holdout"][0]
        self.assertAlmostEqual(row["parameter_std"]**2, grad @ cov @ grad)
        self.assertAlmostEqual(row["prediction_std"]**2, grad @ cov @ grad + .05**2)
        self.assertAlmostEqual(row["predicted"], 304)

    def test_two_stiffnesses(self):
        case = fixture("damping")
        r = solve(**case)
        self.assertTrue(r["locally_identifiable"])
        self.assertEqual(r["units"], ["1/s", "s"])
        np.testing.assert_allclose(r["estimates"], [1, .001])
        # Independent harmonic response including consistent base participation.
        u = -1.5 / (2000 - 45**2 + 1j*45*3)
        rows = r["holdout"]
        np.testing.assert_allclose([x["predicted"] for x in rows], [u.real, u.imag])
        case["experiments"][-1]["observations"][0]["value"] += .001
        changed = solve(**case)
        for key in ("covariance", "estimates", "singular_values", "chi_square"):
            self.assertEqual(r[key], changed[key])
        self.assertAlmostEqual(changed["holdout"][0]["prediction_z"],
                               -.001/rows[0]["prediction_std"])

    def test_rank_loss_without_contrast(self):
        for kind in ("heat", "damping"):
            case = fixture(kind)
            case["experiments"][1]["holdout"] = True
            with self.subTest(kind=kind):
                r = solve(**case)
                self.assertEqual(r["rank"], 1)
                self.assertFalse(r["locally_identifiable"])
                self.assertIsNone(r["covariance"])
                self.assertNotIn("prediction_z", r["holdout"][0])

    def test_no_excitation(self):
        case = fixture("damping")
        for run in case["experiments"][:2]:
            run["model"]["base_m_s2"] = [0, 0]
        self.assertEqual(solve(**case)["rank"], 0)

    def test_reject_bad_observations_and_roles(self):
        for edit in ({"sigma": 0}, {"value": True}, {"path": "temperature_K/0"},
                     {"path": "relative_real_m_rad/0/1/7"}, {"holdout": True}):
            case = fixture("damping")
            case["experiments"][0]["observations"][0].update(edit)
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                solve(**case)
        case = fixture("damping")
        case["experiments"][1]["bindings"]["mass_damping_per_s"] = "b"
        with self.assertRaises(ValueError):
            solve(**case)

    def test_correlated_replicates(self):
        case = fixture("noise")
        r = solve(**case)
        # For equal variance replicates, the exact mean has variance
        # sigma² (1+rho)/2. The two training means can both be matched.
        means = [np.mean([row["value"] for row in run["observations"]])
                 for run in case["experiments"][:2]]
        g = np.linalg.solve([[t-300, t-b] for t, b in zip(means, [300, 306])], [9, 9])
        np.testing.assert_allclose(r["estimates"], g)
        independent = deepcopy(case)
        for run in independent["experiments"]:
            del run["correlation"]
        naive = solve(**independent)
        np.testing.assert_allclose(r["covariance"], 1.8*np.array(naive["covariance"]), rtol=1e-6)
        self.assertAlmostEqual(r["chi_square"], naive["chi_square"]/.2)
        # Cross-check the low-rank prediction score by dense covariance.
        noise = .05**2*np.array([[1, .8], [.8, 1]])
        cov = noise + r["holdout"][0]["parameter_std"]**2*np.ones((2, 2))
        errors = np.array([row["error"] for row in r["holdout"]])
        self.assertAlmostEqual(r["holdout_chi_square"], errors @ np.linalg.solve(cov, errors))
        case["experiments"][-1]["correlation"] = [[1, -.2], [-.2, 1]]
        changed = solve(**case)
        self.assertEqual(r["covariance"], changed["covariance"])
        self.assertNotEqual(r["holdout_chi_square"], changed["holdout_chi_square"])

    def test_malformed_correlation(self):
        for matrix in (None, [[1]], [[1, 1], [1, 1]], [[1, 0], [.2, 1]],
                       [[1, -.1], [-.1, 2]], [[1, True], [True, 1]]):
            case = fixture("noise")
            case["experiments"][0]["correlation"] = matrix
            with self.subTest(matrix=matrix), self.assertRaisesRegex(ValueError, "correlation"):
                solve(**case)

    def test_shared_offset_and_hidden_thermal_path(self):
        from benchmarks.holdout import generate
        r = solve(**generate())
        clean = solve(**generate(False))
        self.assertEqual(r["estimates"], clean["estimates"])
        self.assertLess(clean["holdout_chi_square"], 1e-14)
        self.assertLess(r["chi_square"], 1e-14)
        np.testing.assert_allclose(r["estimates"], [2, 1])
        # Independent generalized least squares and full residual covariance.
        J = np.array([[-1, -1], [-5/3, 1/3], [-1/3, -1/3]])
        H = np.array([[-2/3, -2/3], [-1/3, -4/3], [-2/3, -2/3]])
        C = .025**2*np.eye(6) + .1**2
        info = J.T @ np.linalg.inv(C[:3, :3])
        cov = np.linalg.inv(info @ J)
        np.testing.assert_allclose(r["covariance"], cov, rtol=1e-6)
        A = np.column_stack((H @ cov @ info, -np.eye(3)))
        R = A @ C @ A.T
        e = np.array([0., .5, .5])
        np.testing.assert_allclose([x["error"] for x in r["holdout"]], e, atol=1e-10)
        np.testing.assert_allclose([x["prediction_std"] for x in r["holdout"]],
                                   np.sqrt(np.diag(R)), rtol=1e-6)
        np.testing.assert_allclose(r["holdout_chi_square"], e @ np.linalg.solve(R, e),
                                   rtol=1e-6)

    def test_invalid_shared_errors(self):
        for value in (None, {"": 1}, {"sensor": True}, {"sensor": float("inf")}):
            case = fixture("heat")
            case["experiments"][0]["observations"][0]["shared"] = value
            with self.assertRaisesRegex(ValueError, "shared"):
                solve(**case)
