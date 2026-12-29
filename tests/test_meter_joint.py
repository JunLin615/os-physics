from itertools import product
import unittest
import numpy as np

from benchmarks.meter_joint import case
from os_physics.calorimetry import solve


class JointMeters(unittest.TestCase):
    def test_enumerated(self):
        result = solve(**case())
        fit = result["mass_balance"]["fit"]
        study = result["fluid_study"]
        # Half second trapezoids, each endpoint contributes ±10 mg.
        cov = 1e-10*(2*np.eye(4)+np.eye(4,k=1)+np.eye(4,k=-1))
        np.testing.assert_allclose(fit["outlet_covariance_kg2"],cov,atol=1e-24)
        cold = 1+np.arange(.25,2,.5)
        m = .0005*np.column_stack([cold*1.05,(4-cold)*.95])
        energy = m*[10500,-11500]
        predicted = energy@[1/1.05,1/.95]
        # Independent GLS normal equations. Enumerate all 32 sample noise
        # realizations and both fluid tables, including the shared endpoint.
        left = m[:3].T@np.linalg.inv(cov[:3,:3])
        mapping = np.linalg.solve(left@m[:3],left)
        adjusted,errors,held = [],[],[]
        for signs in product((-1.,1.),repeat=5):
            y = .002+.00001*(np.array(signs[1:])+signs[:-1])
            gain = mapping@y[:3]
            held.append(m[3]@gain-y[3])
            for scale in (.98,1.02):
                adjusted.append(scale*(energy@gain))
                errors.append(scale*predicted-adjusted[-1])
        self.assertAlmostEqual(fit["holdout_covariance_kg2"][0][0]*1e10,np.var(held)*1e10)
        for key,values in [("adjusted_coolant",adjusted),("predicted_minus_adjusted",errors)]:
            expected = np.cov(values,rowvar=False,bias=True)
            np.testing.assert_allclose(study[key]["covariance_J2"],expected,atol=1e-12)
            self.assertAlmostEqual(study[key]["total_std_J"],np.std(np.sum(values,axis=1)))

    def test_resolution(self):
        data = case()
        meter = data["mass_balance"]
        meter["outlet_rate"]["csv_text"] = "s,v\n0,4\n2,4"
        result = solve(**data)
        self.assertEqual(result["mass_balance"]["fit"]["status"],"singular_mass_covariance")
        self.assertNotIn("adjusted_coolant",result["fluid_study"])
        meter["fit"]["sigma_kg"] = .00001
        self.assertEqual(solve(**data)["mass_balance"]["fit"]["status"],"fitted")
        meter["fit"]["sample_sigma_kg_s"] = -1
        with self.assertRaisesRegex(ValueError,"sigma"):
            solve(**data)

    def test_no_model(self):
        data = case()
        data.pop("model")
        data.pop("aggregate_model")
        result = solve(**data)["fluid_study"]
        self.assertNotIn("predicted_minus_adjusted",result)
        self.assertAlmostEqual(result["adjusted_coolant"]["total_mean_J"],-4)
