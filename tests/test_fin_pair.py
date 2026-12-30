import json
from pathlib import Path
import unittest

import mpmath as mp
import numpy as np

from os_physics import solve


class FinPair(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_pair.json").read_text())

    def test_equal_footprints(self):
        pair = solve(dict(self.case,far_width_m=.002))
        point = solve(dict(kind="fin",times_s=self.case["times_s"],boundary_K=self.case["near_K"],
                           ambient_K=300, initial_K=300, length_m=.02, position_m=.007,
                           diffusivity_m2_s=4e-6,loss_per_s=.04))
        np.testing.assert_allclose(pair["far_K"],point["temperature_K"],rtol=0,atol=1e-12)

    def test_transform(self):
        # Independently invert the ratio of the two spatial integrals of
        # cosh(q(L-x)) for a ramp, without image expansion or subdivision.
        for width,gamma in [(.001,0.),(.002,.04),(.003,.04),(.004,.04)]:
            case = dict(self.case,far_width_m=width,loss_per_s=gamma,
                        times_s=[0,5],near_K=[300,305],near_error_K=0,width_pairs=16)
            found = solve(case)
            with mp.workdps(30):
                def response(s):
                    q = mp.sqrt((s+gamma)/4e-6)
                    return (mp.cosh(q*.013)/mp.cosh(q*.02)
                            *mp.sinh(q*width/2)/mp.sinh(q*.001)*(.002/width))
                ref = float(mp.invertlaplace(lambda s: response(s)/s**2,5,method="talbot"))
                self.assertAlmostEqual(found["steady_gain"],float(response(0)) if gamma else 1.)
            self.assertLessEqual(abs(found["rise_K"][-1]-ref),found["radius_K"][-1]+1e-12)
            self.assertLess(found["radius_K"][-1],5e-6)

    def test_short_tail(self):
        case = dict(self.case, near_error_K=0,tip_pairs=1,width_pairs=1)
        a = solve(case)
        b = solve(dict(case,tip_pairs=3,width_pairs=32))
        for x,y,r,s in zip(a["far_K"],b["far_K"],a["radius_K"],b["radius_K"]):
            self.assertLessEqual(abs(x-y),r+s+1e-12)
        self.assertGreater(abs(a["far_K"][4]-b["far_K"][4]),.05)

    def test_invalid(self):
        for options in [dict(far_width_m=.014),dict(near_width_m=.04),dict(near_K=[1]),
                        dict(width_pairs=0),dict(tip_pairs=True),dict(near_width_m=0)]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,**options))
