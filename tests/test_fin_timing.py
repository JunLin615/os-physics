import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Timing(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_timing.json").read_text())

    def test_derivative(self):
        t = np.array([0,.3,1.,2.5,4.])
        w = np.array([0,.2,.4,0,-1.])
        pair = dict(kind="fin_pair",times_s=t.tolist(),near_K=[300,303,300,304,302],
                    ambient_K=300,length_m=.02,position_m=.007,near_width_m=.002,
                    far_width_m=.001,loss_per_s=.1,diffusivity_m2_s=4e-6,
                    near_lag_s=1.2,far_lag_s=.8,tip_pairs=1,width_pairs=2)
        row = solve(dict(pair,timing_derivatives=True,knot_weights=[w.tolist()],clock_Hz=10))
        grad = row["time_sensitivities_K_s"][0]
        self.assertAlmostEqual(sum(grad),0.)
        for j,d in enumerate(np.eye(len(t))):
            times = (d-d[0])*1e-5
            def f(x):
                return w@solve(dict(pair,times_s=x.tolist()))["rise_K"]
            self.assertAlmostEqual((f(t+times)-f(t-times))/2e-5,grad[j],places=8)

    def test_shared(self):
        clock = dict(jitter_s=0,modes_s=[[12]*9])
        common = solve(dict(self.case,clock_uncertainty=clock))["contrasts"][-1]
        free = solve(dict(self.case,clock_uncertainty=None))["contrasts"][-1]
        self.assertEqual(common["lower"]["clock_linear_K"],0)
        self.assertEqual(common["lower"]["clock_remainder_K"],0)
        self.assertEqual(common["lower"]["value_K"],free["lower"]["value_K"])

    def test_lag_box(self):
        data = dict(self.case,near_lag_s=[.79,.81],far_lag_s=[1.19,1.21],lag_cells=2)
        result = solve(data)
        self.assertGreater(result["near_slew_K_s"],4.1)
        t = np.array(data["times_s"])
        for sign in [-1,1]:
            move = sign*(.0005*(-1.)**t+.0001*t)
            moved = (t+move-move[0]).tolist()
            test = solve(dict(self.case,times_s=moved,clock_Hz=None,clock_uncertainty=None))
            for (lo,hi),rec in zip(result["ranges_K"],test["contrasts"]):
                self.assertGreater(rec["lower"]["value_K"],lo)
                self.assertLess(rec["upper"]["value_K"],hi)

    def test_invalid(self):
        for change in [{},dict(jitter_s=.5,modes_s=[]),dict(jitter_s=0,modes_s=[[0,1]])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,clock_uncertainty=change))
