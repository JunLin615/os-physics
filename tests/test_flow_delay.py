import unittest

import numpy as np

from benchmarks.flow_delay import case
from os_physics.calorimetry import solve


class DelayFit(unittest.TestCase):
    def test_joint(self):
        result = solve(**case())
        fit = result["mass_balance"]["fit"]
        self.assertEqual(fit["status"],"fitted")
        np.testing.assert_allclose(fit["gains"],[1/1.12,1/.91])
        np.testing.assert_allclose(fit["offsets_s"],[.04,-.06])
        self.assertLess(fit["holdout_rmse_kg"],1e-14)
        # Each feed supplies 23 g. Integrate cp directly.
        x = 10.455
        total = .023*(2*(1000*x+5*x*x)-22000)
        self.assertAlmostEqual(sum(fit["adjusted_coolant_J"]),total)
        self.assertGreater(fit["parameter_uncertainty"]["total_std_J"],total)
        self.assertAlmostEqual(result["fluid_study"]["adjusted_coolant"]["total_mean_J"],total)

    def test_jacobians(self):
        data = case()
        data["mass_balance"]["fit"].update(sample_sigma_kg_s=.00002)
        fit = solve(**data)["mass_balance"]["fit"]
        # Constant probe temperatures, so each energy gradient column
        # equals the corresponding mass column times its enthalpy jump.
        h = 1000*10.455+5*10.455**2
        j = np.asarray(fit["mass_jacobian"])
        expected = j*[h,h-22000,h,h-22000]
        np.testing.assert_allclose(fit["energy_jacobian"],expected,atol=1e-10)
        reference = np.asarray(fit["outlet_covariance_kg2"])
        left = j[:8].T@np.linalg.inv(reference[:8,:8])
        mapping = np.linalg.solve(left@j[:8],left)
        validation = np.column_stack([j[8:]@mapping,-np.eye(2)])
        np.testing.assert_allclose(fit["holdout_covariance_kg2"],validation@reference@validation.T)
        sensitivity = expected@mapping
        np.testing.assert_allclose(fit["parameter_uncertainty"]["covariance_J2"],
                                   sensitivity@reference[:8,:8]@sensitivity.T,atol=1e-10)

    def test_ramp_gradient(self):
        data = case()
        data["outlet"]["csv_text"] = "s,v\n0,308\n2.3,310\n10,314"
        fit = solve(**data)["mass_balance"]["fit"]
        data.pop("mass_balance")
        data.pop("fluid_study")
        for k,feed in enumerate(data["feeds"].values()):
            feed["rate"]["kg_s_per_unit"] *= fit["gains"][k]
            feed["rate"]["clock_offset_s"] = fit["offsets_s"][k]
        np.testing.assert_allclose(solve(**data)["coolant_J"],fit["adjusted_coolant_J"])
        for k,feed in enumerate(data["feeds"].values()):
            def shifted(eps):
                feed["rate"]["clock_offset_s"] = fit["offsets_s"][k]+eps
                return np.asarray(solve(**data)["coolant_J"])
            derivative = (shifted(1e-6)-shifted(-1e-6))/2e-6
            shifted(0.)
            np.testing.assert_allclose(derivative,np.array(fit["energy_jacobian"])[:,2+k],atol=5e-5)

    def test_holdout(self):
        data = case()
        meter = data["mass_balance"]["outlet_rate"]
        meter["csv_text"] += "11,2\n"
        meter["csv_text"] = meter["csv_text"].replace("\n10,2\n","\n10,2.4\n")
        fit = solve(**data)["mass_balance"]["fit"]
        np.testing.assert_allclose(fit["offsets_s"],[.04,-.06])
        self.assertAlmostEqual(fit["holdout_rmse_kg"],.0002/np.sqrt(2))

    def test_unresolved(self):
        data = case()
        bounds = data["mass_balance"]["fit"]["offset_bounds_s"]
        bounds["cold supply"] = [-.2,.01]
        self.assertEqual(solve(**data)["mass_balance"]["fit"]["status"],"bound_hit")
        bounds["cold supply"] = [-2,2]
        with self.assertRaisesRegex(ValueError,"coverage"):
            solve(**data)
        data = case()
        for feed in data["feeds"].values():
            feed["rate"]["csv_text"] = "s,v\n-1,1\n11,3"
        result = solve(**data)
        self.assertEqual(result["mass_balance"]["fit"]["status"],"rank_deficient")
        self.assertNotIn("adjusted_direction",result["fluid_study"])
