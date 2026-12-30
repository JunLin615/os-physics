from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics import solve
from os_physics.fin_sensor import _support


class Sensor(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_sensor.json").read_text())

    def test_joint(self):
        a,b,d = solve(self.case)["contrasts"]
        lo,hi = d["lower"]["value_K"],d["upper"]["value_K"]
        self.assertGreater(lo,b["lower"]["value_K"]-a["upper"]["value_K"]+.005)
        self.assertLess(hi,b["upper"]["value_K"]-a["lower"]["value_K"]-.005)
        self.assertLess(hi,-.3)
        self.assertEqual(d["lower"]["mass"],["29/60","1/10","5/12"])

    def test_split(self):
        case = dict(self.case,far_bins=[[.005,.006,.25,.25],[.006,.009,.75,.75]],
                    clock_Hz=100,near_error_K=.01,width_pairs=8)
        values = solve(case)["contrasts"]
        for key in ("contrasts","centroid_m","far_bins"):
            del case[key]
        uniform = solve(dict(case,kind="fin_pair",position_m=.007,far_width_m=.004))
        for row,c in zip(values,self.case["contrasts"]):
            actual = np.dot(uniform["far_K"],c)
            self.assertLessEqual(row["lower"]["value_K"],actual)
            self.assertGreaterEqual(row["upper"]["value_K"],actual)

    def test_support(self):
        rng = np.random.default_rng(593)
        for n in (2,3,6,10):
            xs = np.arange(n)
            bins = [(F(i),F(1,2*n),F(2,n)) for i in range(n)]
            for _ in range(20):
                c = list(map(int,rng.integers(-3,4,n)))
                mid = F(n-1,2)
                window = int(rng.integers(0,3))*F(1,8)
                value,mass = _support(bins,[mid-window,mid+window],list(map(F,c)))
                self.assertEqual(sum(mass),1)
                self.assertLessEqual(abs(sum(i*w for i,w in enumerate(mass))-mid),window)
                self.assertTrue(all(a<=w<=b for w,(_,a,b) in zip(mass,bins)))
                ref = linprog(-np.array(c),[xs,-xs],[float(mid+window),float(window-mid)],
                              [np.ones(n)],[1],bounds=(1/(2*n),2/n))
                self.assertTrue(ref.success)
                self.assertAlmostEqual(float(value),-ref.fun)

    def test_invalid(self):
        for change in [dict(far_bins=[]),dict(far_bins=[[0,.001,1,1]]),
                       dict(far_bins=[[.001,.002,.2,.9]]),dict(contrasts=[[1]]),
                       dict(centroid_m=[.009,.01]),dict(centroid_m=[1,0])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,**change))
