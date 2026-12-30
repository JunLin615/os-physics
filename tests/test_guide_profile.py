import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_slab import spectrum


class Profile(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_profile.json").read_text())
        self.case.update(degree=3, pixels=8, panels=1)

    def test_linear_initial_state(self):
        for modes in (1, 6, 20):
            result = spectrum(.01,[0.,.01],[3.,-1.],modes)
            n = np.arange(1,modes+1)
            expected = 16*(n%2)/(np.pi*n)**2
            self.assertAlmostEqual(result["mean_K"], 1.)
            np.testing.assert_allclose(result["cosine_K"], expected, atol=1e-15)
            # Parseval on the mean-subtracted linear function.
            self.assertLess(4/3-expected@expected/2, result["initial_tail_rms_K"]**2)

    def test_time_integrated_tail(self):
        data = solve(self.case)["thermal"]
        profile = self.case["initial_profile"]
        # Independent exact moments on the cooling ramp and plateau.
        n = np.arange(1,1001)
        k = np.pi*n
        coefficients = .02*(1.-np.cos(.9*k))/k**2
        m = profile["modes"]
        np.testing.assert_allclose(data["profile"]["cosine_K"], coefficients[:m], atol=1e-17)
        self.assertAlmostEqual(data["mean_motion_m"]*1e9, 1.212)
        rate = 2*.1*k[m:]**2
        t = np.array(self.case["times_s"])
        square = (np.exp(-np.outer(t[:-1],rate))-np.exp(-np.outer(t[1:],rate))) @ (
            coefficients[m:]**2/(2*rate))/np.diff(t)
        self.assertTrue(np.all(2e-5*np.sqrt(square) <= data["tail_rms"]))

    def test_constant(self):
        control = dict(self.case, initial_profile=dict(z_m=[0,.01],delta_K=[.005,.005],modes=4))
        out = solve(control)
        baseline = solve(dict(self.case, initial_profile=None, cosine_K=[0.], free_m=[1.5e-9]*10))
        np.testing.assert_allclose(out["impulse_N_s"], baseline["impulse_N_s"])
        np.testing.assert_equal(out["thermal"]["tail_rms"], [0.]*9)

    def test_bad_profile(self):
        for field in (dict(modes=0),dict(z_m=[0,.01,.01]),dict(z_m=[0,.009,.02])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, initial_profile=dict(self.case["initial_profile"], **field)))
        with self.assertRaises(ValueError):
            solve(dict(self.case, cosine_K=[1.]))
