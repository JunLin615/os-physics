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
