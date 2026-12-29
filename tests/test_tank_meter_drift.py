import unittest

import numpy as np

from benchmarks.tank_meter_drift import experiment
from os_physics.tank_scale import solve


class MeterDrift(unittest.TestCase):
    def test_missing_off_samples(self):
        for off in (0,1):
            data,_ = experiment(off)
            result = solve(**data)
            self.assertEqual(result["rank"],15+off)
            self.assertEqual(result["status"],"unresolved")
            self.assertNotIn("holdout",result)
            self.assertNotIn("baseline_covariance",result)

    def test_recovery_and_time_origin(self):
        data,truth = experiment()
        base = solve(**data)
        self.assertEqual(base["effective_observations"],base["observations"]-4)
        self.assertAlmostEqual(base["holdout"]["heat"]["total_exported_J"],truth[-1,3],8)
        keys = ["zero_W","drift_W_s","wall_zero_W","wall_drift_W_s"]
        self.assertEqual(base["baseline_order"],keys)
        expected = np.array([.16,.002,-.06,-.001])
        np.testing.assert_allclose([base["profiled_"+k] for k in keys],expected,atol=1e-9)
        fit = data["efficiency_fit"]
        shift = np.eye(4)
        for i,k in enumerate(["meter_time_s","wall_meter_time_s"]):
            fit[k] = np.array(fit[k])-25.
            shift[2*i,2*i+1] = 25.
        result = solve(**data)
        np.testing.assert_allclose([result["profiled_"+k] for k in keys],shift@expected,atol=1e-9)
        np.testing.assert_allclose(result["baseline_covariance"],
                                   shift@base["baseline_covariance"]@shift.T,atol=1e-12)

    def test_direct_precision_equations(self):
        data,_ = experiment(extra_knot=False)
        result = solve(**data)
        runs = data["training"]+[data["holdout"]]
        fit = data["efficiency_fit"]
        design, residual, sigma = [], [], []
        for prefix in ("","wall_"):
            for (i,j,y,std),t in zip(fit[prefix+"readings"],fit[prefix+"meter_time_s"]):
                net = runs[i]["heater_W"][j]*result["efficiency"][i][j]
                pred = net*result["wall_share"][i][j] if prefix else net
                design.append([0.,0.,1.,t] if prefix else [1.,t,0.,0.])
                residual.append(pred-y)
                sigma.append(std)
        a = np.array(design)
        precision = np.linalg.inv(np.outer(sigma,sigma)*fit["power_correlation"])
        offsets = np.linalg.solve(a.T@precision@a,-a.T@precision@residual)
        np.testing.assert_allclose([result["profiled_"+k] for k in result["baseline_order"]],offsets)
        error = residual+a@offsets
        self.assertAlmostEqual(result["joint_power_chi_square"],error@precision@error)
        self.assertGreater(error@precision@error,1.)

    def test_invalid(self):
        data,_ = experiment()
        fit = data["efficiency_fit"]
        for k,v in [("fit_wall_zero",False),("fit_wall_zero",1),
                    ("wall_meter_time_s",[1]*5),("meter_time_s",[1,2]),
                    ("meter_time_s",[0,1,2,3,4,np.nan])]:
            with self.subTest(k=k,v=v), self.assertRaisesRegex(ValueError,k):
                solve(**dict(data,efficiency_fit={**fit,k:v}))
