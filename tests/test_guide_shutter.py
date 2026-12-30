import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_observation import _kernel


class TimedReadout(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_split.json").read_text())
        self.case.update(degree=3,pixels=8,panels=16,guide_z_m=[0,.01],
                         guide_edge_error_m=None,load_N=0.,skew_m=0.)
        self.split = dict(axis="y",split_m=[.0041,.0041],low_gain=[-1,-1],high_gain=[1,1])

    def test_fold_and_square(self):
        # g(t) = 1+t on [-1,1]. Its even part is constant.
        first,mixed,square = _kernel([[-1,0],[1,2]],2.,5)
        np.testing.assert_allclose(first,1.)
        np.testing.assert_allclose(square,1.)
        np.testing.assert_allclose(mixed,.5-1/(6*(2*np.arange(5)+1)))
        # A positive-half triangle has half amplitude after folding.
        first,_,square = _kernel([[.13,0],[.31,2],[.87,0]],2.,5)
        self.assertAlmostEqual(first.mean(),.74/2)
        self.assertAlmostEqual(square.mean(),.74/3)

    def test_analytic_asynchronous(self):
        full = [[-.5,1],[.5,1]]
        left = [[-.12,1],[.09,1]]
        right = [[.26,1],[.47,1]]
        channels = dict(base=self.split,
                        same=dict(self.split,low_shutter=full,high_shutter=full),
                        delayed=dict(self.split,low_shutter=left,high_shutter=right))
        out = solve(dict(self.case,readouts=channels))
        values = out["continuum"]["observations"]["weighted_impulse_N_s"]
        np.testing.assert_allclose(values["base"],values["same"],rtol=1e-12)
        # Uniform pressure is P0(1-16t²) for |t|<.25 and zero later.
        p0 = 1.5e-9/(1/5e12+.36*.02/70e9+.64/5e14)
        exact = -.41*1e-4*p0*(.21-16*(.09**3+.12**3)/3)
        lo,hi = values["delayed"]
        self.assertLess(lo,exact)
        self.assertGreater(hi,exact)
        self.assertLess(hi,0.)
        self.assertGreater(values["base"][0],0.)

    def test_invalid(self):
        for rows in ([[0,1]],[[0,1],[0,1]],[[0,1],[1,1]],[[0,-1],[.2,0]]):
            with self.assertRaises(ValueError):
                _kernel(rows,1.,4)
        for attrs in (dict(low_shutter=[[0,1],[.2,0]]),
                      dict(low_shutter=[[0,1],[.2,0]],high_shutter=[[0,1],[.2,0]],low_gain=[1,2])):
            with self.assertRaises(ValueError):
                solve(dict(self.case,readouts={"test":dict(self.split,**attrs)}))
