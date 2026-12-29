import unittest
import numpy as np

from benchmarks.meter_fit import case
from os_physics.calorimetry import solve


class MassBalance(unittest.TestCase):
    def test_fit(self):
        data = case()
        result = solve(**data)
        audit = result["mass_balance"]
        self.assertAlmostEqual(audit["peak_time_s"],1)
        self.assertAlmostEqual(audit["peak_signed_drift_kg"],-5e-5)
        fit = audit["fit"]
        self.assertEqual(fit["status"],"fitted")
        np.testing.assert_allclose(fit["gains"],[1/1.05,1/.95])
        np.testing.assert_allclose(fit["adjusted_coolant_J"],result["predicted_J"])
        self.assertAlmostEqual(fit["holdout_rmse_kg"],0.)
        # Independent normal equations from analytic integral of each supply ramp.
        cold = 1+np.arange(.25,2,.5)
        design = .0005*np.column_stack([cold*1.05,(4-cold)*.95])
        gain_cov = 1e-10*np.linalg.inv(design[:3].T@design[:3])
        total = design.sum(axis=0)*[10500,-11500]
        np.testing.assert_allclose(fit["gain_covariance"],gain_cov)
        self.assertAlmostEqual(fit["gain_uncertainty"]["total_std_J"]**2,total@gain_cov@total)

    def test_rank(self):
        data = case()
        data["feeds"]["warm supply"]["rate"] = data["feeds"]["cold supply"]["rate"]
        fit = solve(**data)["mass_balance"]["fit"]
        self.assertEqual(fit["status"],"rank_deficient")
        self.assertNotIn("gains",fit)

    def test_interior_peak(self):
        data = case()
        data["times_s"] = [0,2]
        data["mass_balance"].pop("fit")
        # No log or report knot at t=1. Net drift vanishes but peak is 50 mg.
        result = solve(**data)["mass_balance"]
        self.assertAlmostEqual(result["in_minus_out_kg"][0],0)
        self.assertAlmostEqual(result["peak_time_s"],1)
        self.assertAlmostEqual(result["peak_signed_drift_kg"],-5e-5)

    def test_discharge_change(self):
        data = case()
        meter = data["mass_balance"]["outlet_rate"]
        meter["csv_text"] = "s,v\n0,4\n1.5,4\n2,5"
        fit = solve(**data)["mass_balance"]["fit"]
        self.assertAlmostEqual(fit["holdout_rmse_kg"],.00025)
        meter["csv_text"] = "s,v\n0,1\n2,9"
        fit = solve(**data)["mass_balance"]["fit"]
        self.assertEqual(fit["status"],"nonpositive_gain")
        meter["max_gap_s"] = 1
        with self.assertRaisesRegex(ValueError,"outlet_rate.*gap"):
            solve(**data)
