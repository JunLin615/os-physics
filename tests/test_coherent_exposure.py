import json
from pathlib import Path
import unittest
import numpy as np
from scipy.integrate import quad

from os_physics.exposure_sampling import coherent


class Coherent(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"studies/coherent_exposure.json").read_text())

    def test_alias(self):
        r = coherent(**self.data)
        self.assertAlmostEqual(r["continuous"]["variance_m2"]*1e18, 1.)
        self.assertAlmostEqual(r["sampled"]["variance_m2"]*1e18, 0.)
        self.assertAlmostEqual(r["sampled"]["cross_m2"]*1e18, -2/3)
        self.data["cosine_m"][1] *= -1
        self.assertAlmostEqual(coherent(**self.data)["sampled"]["variance_m2"]*1e18, 4/3)

    def test_partial_and_offset(self):
        t = np.array([1., 1.02, 1.065, 1.09])
        a,b = 1.003,1.078
        f = np.array([7., 19.])
        self.data.update(frequencies_Hz=f, cosine_m=[2,3], sine_m=[-1,4], times_s=t, window_s=[a,b])
        r = coherent(**self.data)
        def real(x):
            p = 2*np.pi*f*(x-1)
            return np.cos(p) @ [2,3]+np.sin(p) @ [-1,4]
        def sampled(x):
            return np.interp(x,t,list(map(real,t)))
        for key,fn in [("continuous",real), ("sampled",sampled)]:
            mean = quad(fn,a,b,points=t[1:-1])[0]/(b-a)
            var = quad(lambda x:(fn(x)-mean)**2,a,b,points=t[1:-1])[0]/(b-a)
            self.assertAlmostEqual(r[key]["mean_m"], mean)
            self.assertAlmostEqual(r[key]["variance_m2"], var)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            coherent(**dict(self.data, sine_m=[1]))
