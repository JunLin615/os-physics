from copy import deepcopy
import unittest

import numpy as np

from benchmarks.fin_jitter_integral import _integral, replay
from benchmarks.fin_jitter_witness import direct
from benchmarks.fin_quantum import case


class Integral(unittest.TestCase):
    def setUp(self):
        self.t = np.arange(31)/5
        self.y = np.sin(2*self.t)
        self.data = case((self.t,self.y,self.y),29,30)
        self.trace = dict(candidates=[
            dict(near_lag_s=n,far_lag_s=f,shift_s=[0.]*31,rounding_K=[0.]*31)
            for n,f in ((.8,1.2),(1.2,.8))])

    def test_direct(self):
        for n,f in [(.8,1.2),(1.2,.8)]:
            t = self.t+.004*self.y
            ref,_ = direct(self.data,n,f,t,self.y)
            for degree in (4,9):
                rule = np.polynomial.legendre.leggauss(degree)
                a,u = _integral(t,self.y,n,f,self.data,rule)
                b,v = _integral(t[:-1],self.y[:-1],n,f,self.data,rule)
                self.assertLess(abs(a-b-ref),u+v+1e-13)
                if degree==9:
                    self.assertLess(u+v,1e-7)

    def test_ignore_claim(self):
        row = dict(self.trace,bracketed=True,reversal_margin_K=1000.)
        out = replay(self.data,row,.001,8)
        self.assertFalse(out["bracketed"])
        self.assertAlmostEqual(out["initial_K"],-out["reversed_K"],places=6)

    def test_tampered(self):
        for field,value in [("near_lag_s",1.1),("shift_s",[.01]*31),
                            ("rounding_K",[.005]*31),("shift_s",[0.]*30)]:
            row = deepcopy(self.trace)
            row["candidates"][0][field] = value
            with self.assertRaises(ValueError):
                replay(self.data,row,.001,8)
