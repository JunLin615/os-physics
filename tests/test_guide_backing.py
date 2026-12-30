import itertools
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_strip import _backing


class BackingRange(unittest.TestCase):
    def test_spatial_extrema(self):
        # Two pixels whose worst stiffness endpoints are opposite.
        s = np.array([2.,.1])
        r = np.array([.2,-3.])
        a = dict(range_N_m3=[1.,4.])
        args = (s@s,r@r,s@r,2.,2.)
        constant = _backing(*args,a)
        variable = _backing(*args,dict(a,spatial=True))
        worst = max(np.sum((g*s+r)**2/g) for g in itertools.product((1.,4.),repeat=2))
        self.assertLess(constant,worst)
        self.assertGreaterEqual(variable,worst)
        self.assertLessEqual(variable,4*s@s+2*s@r+r@r)

    def test_local_motion(self):
        rng = np.random.default_rng(57)
        for _ in range(8):
            s,r,d = rng.normal(size=(3,11))
            spec = dict(range_N_m3=[.8,2.], spatial=True, motion_rms_m=np.sqrt(d@d/11))
            upper = _backing(s@s,r@r,s@r,11.,1.,spec)
            for g in rng.uniform(.8,2.,size=(5,11)):
                self.assertLess(np.sum((g*(s-d)+r)**2/g), upper)

    def test_uniform_reference_and_split(self):
        data = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())
        data.update(continuum=True,guide_z_m=[0,.01],load_N=0.,skew_m=0.,degree=3,
                    pixels=8,panels=12,guide_N_m3=1e13,readouts={"top":[[0]*4+[1]*4]*8})
        error = dict(range_N_m3=[.7e13,1.3e13],motion_rms_m=1e-11)
        out = solve(dict(data,backing_error=error))
        nominal = solve(data)
        self.assertEqual(out["impulse_N_s"], nominal["impulse_N_s"])
        a,b = out["continuum"]["observations"]["weighted_impulse_N_s"]["top"]
        for g,delta in itertools.product(error["range_N_m3"],(-1e-11,1e-11)):
            peak = 1.5e-9+.8*delta
            p = peak/(1/5e12+.36*.02/70e9+.64/g)
            impulse = 4/3*np.sqrt(peak/2.4e-8)*p*5e-5
            self.assertLess(a,impulse)
            self.assertGreater(b,impulse)

    def test_invalid(self):
        data = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())
        for spec in ({},{"motion_rms_m":-1},{"range_N_m3":[0,1e15]},{"spatial":1},
                     {"range_N_m3":[1e13,2e13]}):
            with self.assertRaises(ValueError):
                solve(dict(data,continuum=True,backing_error=spec))
