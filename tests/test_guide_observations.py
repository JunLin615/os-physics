import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_observation import observations


class Observations(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())
        self.case.update(continuum=True, degree=3, pixels=8, panels=8)

    def test_uniform_solution(self):
        unit = np.ones((8,8))
        weights = dict(unit=unit, negative=-unit, split=[[-1]*4+[1]*4]*8, partial=np.eye(8),
                       zero=unit*0)
        result = solve(dict(self.case, guide_z_m=[0.,.01], load_N=0., skew_m=0.,
                            readouts={k: np.asarray(v).tolist() for k,v in weights.items()}))["continuum"]
        observed = result["observations"]
        lo,hi = observed["impulse_N_s"]
        self.assertGreaterEqual(lo, result["impulse_N_s"][0])
        self.assertLessEqual(hi, result["impulse_N_s"][1])
        pressure = 1.5e-9/(1/5e12+.36*.02/70e9+.64/5e14)
        exact = 4/3*.25*pressure*1e-4
        limits = observed["weighted_impulse_N_s"]
        for name, gain in weights.items():
            a,b = limits[name]
            self.assertLessEqual(a, exact*np.mean(gain))
            self.assertGreaterEqual(b, exact*np.mean(gain))
        np.testing.assert_allclose(limits["unit"], [lo,hi])
        np.testing.assert_allclose(limits["negative"], [-hi,-lo])

    def test_feasible_fields(self):
        # Construct pressure, trial center and slack independently.
        rng = np.random.default_rng(241)
        for i in range(10):
            p = np.maximum(0.,rng.normal(size=(3,3)))
            center = rng.random((3,3))
            slack = rng.random((3,3))
            gain = rng.normal(size=(3,3))
            square = np.mean((p-center)**2+slack*p)
            values = observations({"pickup":gain}, 1., 1., np.stack([center]*2),
                                  np.stack([slack]*2), np.array([square]), [center.mean(),0.,0.])
            a,b = values["weighted_impulse_N_s"]["pickup"]
            self.assertLess(a, np.mean(gain*p))
            self.assertGreater(b, np.mean(gain*p))

    def test_upper_half(self):
        result = solve(dict(self.case,degree=4,pixels=32,panels=32,
                            guide_z_m=[.005,.01],readouts={"split":[[-1]*16+[1]*16]*32}))
        row = result["continuum"]
        self.assertLess(row["centered_moment_N_m_s"][1][0],0.)
        self.assertGreater(row["observations"]["centered_moment_N_m_s"][1][0],0.)
        self.assertGreater(row["observations"]["weighted_impulse_N_s"]["split"][0],0.)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, continuum=False, readouts={}))
        for values in ({"bad":[[1.]]}, {"bad":np.full((8,8),np.nan).tolist()}, []):
            with self.assertRaises(ValueError):
                solve(dict(self.case,readouts=values))
