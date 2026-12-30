import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_observation import _split


class SplitSensor(unittest.TestCase):
    def test_partial_pixel_integrals(self):
        # P = y² + z on [0,1]², nonaligned detector edge, both gain orders.
        x = (np.polynomial.legendre.leggauss(4)[0]+1)/2
        field = x[:,None]**2+x
        ends = np.linspace(0,1,6)
        pixels = (np.diff(ends**3)*5/3)[:,None]+np.diff(ends**2)*5/2
        for axis in ("y","z"):
            for a,b in ((-1.,1.), (3.,-2.)):
                spec = dict(axis=axis, split_m=[.17,.62],low_gain=[a,a],high_gain=[b,b])
                expected = []
                for s in spec["split_m"]:
                    left = s**3/3+s/2 if axis=="y" else s/3+s*s/2
                    expected.append((a*left+b*(5/6-left),s))
                for (ref,s),(gain,corr,tail,_,_) in zip(sorted(expected),_split(spec,1.,5,(field,pixels))):
                    self.assertAlmostEqual(np.mean(pixels*gain)+corr,ref)
                    self.assertAlmostEqual(np.mean(gain**2)+tail,s*a*a+(1-s)*b*b)

    def test_uniform_and_aligned(self):
        data = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())
        split = dict(axis="z",split_m=[.005,.005],low_gain=[-1,-1],high_gain=[1,1])
        uncertain = dict(split,split_m=[.0031,.0039],low_gain=[-1.1,-.9],high_gain=[.8,1.2])
        channels = dict(aligned=split, matrix=[[-1]*4+[1]*4]*8, uncertain=uncertain)
        out = solve(dict(data,degree=3,pixels=8,panels=8,continuum=True,readouts=channels,
                         guide_z_m=[0,.01],load_N=0.,skew_m=0.))
        row = out["continuum"]["observations"]["weighted_impulse_N_s"]
        np.testing.assert_allclose(row["aligned"],row["matrix"])
        pressure = 1.5e-9/(1/5e12+.36*.02/70e9+.64/5e14)
        exact = 4/3*.25*pressure*1e-4
        lo,hi = row["uncertain"]
        self.assertLess(lo, exact*(-1.1*.39+.8*.61))
        self.assertGreater(hi, exact*(-.9*.31+1.2*.69))

    def test_bad_spec(self):
        base = dict(axis="z",split_m=[.4,.6],low_gain=[-1,-1],high_gain=[1,1])
        for attrs in (dict(axis="x"),dict(low_gain=[0]),dict(split_m=[.3,2.]),dict(high_gain=[1,0])):
            with self.assertRaises(ValueError):
                list(_split(dict(base,**attrs),1.,2,None))
