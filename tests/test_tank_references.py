import unittest

import numpy as np

from benchmarks.tank_references import case
from os_physics.tank_scale import solve


class MeterReferences(unittest.TestCase):
    def test_missing_reference(self):
        data,_ = case(1)
        result = solve(**data)
        self.assertEqual(result["rank"],18)
        self.assertEqual(result["status"],"unresolved")
        self.assertNotIn("holdout",result)

    def test_gain_and_uncertainty_by_interpolation(self):
        data,truth = case()
        result = solve(**data)
        self.assertEqual(result["rank"],19)
        self.assertEqual(result["effective_observations"],result["observations"]-6)
        self.assertAlmostEqual(result["parameters"]["meter_gain"],1.04,8)
        self.assertAlmostEqual(result["profiled_drift_change_0_W_s"],-.003,9)
        self.assertAlmostEqual(result["profiled_wall_drift_change_0_W_s"],.004,9)
        self.assertAlmostEqual(result["holdout"]["heat"]["total_exported_J"],truth[-1,3],8)

        # Exactly determined wall calibration. Interpolate baseline between
        # known zeros at 25 and 55.5 s. The common additive error cancels.
        fit = data["efficiency_fit"]
        (_,zero,_),(power,y,_) = fit["wall_references_W"]
        u = (30-25)/(55.5-25)
        gain = (y-(1-u)*zero-u*fit["wall_readings"][-1][2])/power
        var = .7*.02**2*(1+(1-u)**2+u**2)/power**2
        self.assertAlmostEqual(result["parameters"]["wall_meter_gain"],gain,9)
        self.assertAlmostEqual(result["log_covariance"][-1][-1]*gain**2,var,11)

    def test_invalid(self):
        data,_ = case()
        fit = data["efficiency_fit"]
        for key,value in [("drift_breaks_s",[25.,25.]),("wall_drift_breaks_s",[56.]),
                          ("references_W",[[1.,1.,0.]]),("wall_references_W",[[-1.,2.,1.]])]:
            with self.subTest(key=key),self.assertRaisesRegex(ValueError,key):
                solve(**dict(data,efficiency_fit={**fit,key:value}))
