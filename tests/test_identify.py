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
