import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.calorimetry import solve


class Probe(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())
        times = np.array([0,.1,.5,1.,2.,3.])
        self.step = dict(source="synthetic",times_s=times.tolist(),
                         readings_K=(310.2-10*np.exp(-times/.5)).tolist(),
                         initial_K=300,final_K=310,sigma_K=.05,response_bounds_s=[.01,3],holdout=[5])
        self.case.update(probe_calibration=dict(outlet=self.step))

    def test_step(self):
        self.step["readings_K"][-1] += .4
        output = solve(**self.case)
        cal = output["calibration"]
        fit = cal["fits"]["outlet"]
        self.assertAlmostEqual(fit["bias_K"],.2)
        self.assertAlmostEqual(fit["response_s"],.5)
        self.assertAlmostEqual(fit["holdout_rmse_K"],.4)
        self.assertAlmostEqual(output["total_J"],28/3+4-.2*4)
        j = np.array([-4,8])
        self.assertAlmostEqual(cal["total_std_J"]**2,j@fit["covariance"]@j)

    def test_identifiability(self):
        self.step["initial_K"] = 310
        with self.assertRaisesRegex(ValueError,"unresolved"):
            solve(**self.case)

    def test_incompatible(self):
        self.case["outlet"]["response_s"] = 1.
        with self.assertRaisesRegex(ValueError,"choose"):
            solve(**self.case)

    def test_joint_signs(self):
        from itertools import product
        # Evaluate energy directly at 32 sign combinations of outlet bias,
        # lag, a common gain and two probe endpoint perturbations below.
        self.case["uncertainty"] = dict(source="synthetic",rate_relative_gain=.03,outlet_sample_K=.1)
        self.case["outlet"]["csv_text"] = "tick,K\n1,293.15\n3,297.15"
        result = solve(**self.case)
        fit = result["calibration"]["fits"]["outlet"]
        root = np.linalg.cholesky(fit["covariance"])
        draws = []
        for u,v,g,a,b in product((-1,1),repeat=5):
            bias,tau = np.array([fit["bias_K"],fit["response_s"]])+root@[u,v]
            # Perturbed outlet rise is offset + slope*t.
            slope = 2+.05*(b-a)
            offset = .1*a-bias+tau*slope
            t = np.array([0.,1.,2.])
            primitive = (1+.03*g)*(offset*t+(offset+slope)*t**2/2+slope*t**3/3)
            draws.append(np.diff(primitive))
        joint = result["joint_uncertainty"]
        np.testing.assert_allclose(joint["covariance_J2"],np.cov(draws,rowvar=False,bias=True),
                                   atol=1e-13,rtol=1e-11)
        self.assertGreater(joint["interaction_covariance_J2"][0][0],0)

    def test_independent_fits(self):
        self.case["probe_calibration"]["inlet"] = self.step
        self.case["uncertainty"] = dict(source="synthetic",rate_relative_gain=.1)
        result = solve(**self.case)
        joint = result["joint_uncertainty"]
        expected = np.array(result["calibration"]["covariance_J2"])*.01
        np.testing.assert_allclose(joint["interaction_covariance_J2"],expected)
