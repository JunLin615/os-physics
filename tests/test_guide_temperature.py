import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_bow import _temperature_budget


class ThermalResidual(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case["degree"] = 3

    def test_mean_constraint(self):
        # Maximize 3m + 4 sqrt(25-m²), plus an independent radius.
        for limit,value in ((5.,25.),(3.,25.),(1.,3+4*np.sqrt(24)),(0.,20.)):
            out = _temperature_budget(-3.,4.,.3,2.,5.,limit)
            self.assertAlmostEqual(out["error_rad"],2*(value+1.5))

    def test_known_affine_field(self):
        self.case.update(tangent_N_m3=[0.,2.e12],delta_K=[0.,0.])
        # The comparison field runs linearly from -1 K to +1 K.
        rms = float(1/np.sqrt(3))
        for patch in (None,[.0003,.0002,.0004]):
            spec = dict(residual_rms_K=rms,residual_mean_K=0.)
            data = solve(dict(self.case,patches_m=patch,uncertainty=spec))["uncertainty"]
            d = data["temperature_residual"]["error_rad"]
            np.testing.assert_allclose(data["bow_rad"],[-d,d])
            out = solve(dict(self.case,patches_m=patch,delta_K=[-1.,1.]))
            self.assertLess(abs(out["trial_rad"]),d)

    def test_support_and_scaling(self):
        spec = dict(residual_rms_K=.1,spatial=True,tangent_N_m3=[[0.,2.e15],[2.e12]*2])
        a = solve(dict(self.case,uncertainty=spec))["uncertainty"]
        b = solve(dict(self.case,uncertainty=dict(spec,residual_rms_K=.2)))["uncertainty"]
        d = a["temperature_residual"]["error_rad"]
        np.testing.assert_allclose(np.subtract(b["bow_rad"],a["bow_rad"]),[-d,d])

    def test_invalid(self):
        for u in (dict(residual_rms_K=-1.),dict(residual_mean_K=0.)):
            with self.assertRaises(ValueError):
                solve(dict(self.case,uncertainty=u))
