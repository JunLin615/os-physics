import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Quantised(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_quantum.json").read_text())

    def pair(self):
        case = dict(self.case,kind="fin_pair",near_K=[303,299,301,300,302],
                    times_s=[0,.25,1,1.25,4],position_m=.006,far_width_m=.001,
                    width_pairs=3,tip_pairs=1,knot_weights=[[2,-1,.5,0,-.1],[0,0,1,0,-1]],
                    clock_Hz=4)
        for name in ("far_bins","contrasts","quantum_K"):
            del case[name]
        return case

    def test_adjoint(self):
        case = self.pair()
        c = np.array(case["knot_weights"])
        grid = np.array(solve(case)["knot_sensitivities"])
        direct = dict(case,clock_Hz=None)
        expected = np.array(solve(direct)["knot_sensitivities"])
        np.testing.assert_allclose(grid,expected,atol=1e-12,rtol=0)
        # Rebuild the forward matrix column by column, independent of
        # both transposes. Include a nonzero initial step.
        for i,unit in enumerate(np.eye(5)):
            y = solve(dict(direct,near_K=(300+unit).tolist(),knot_weights=None))["rise_K"]
            np.testing.assert_allclose(c@y,grid[:,i],atol=1e-12,rtol=0)

    def test_joint(self):
        a,b,d = solve(self.case)["contrasts"]
        cost = d["upper"]["radius_K"]
        self.assertLess(cost,(a["upper"]["radius_K"]+b["upper"]["radius_K"])/5)
        # Replay both maximising corners from the combined causal row.
        c = self.case["contrasts"][-1]
        grad = np.zeros(len(c))
        for x,f in ((.006,.55),(.008,.45)):
            case = dict(self.pair(),position_m=x,far_width_m=.002,
                        times_s=self.case["times_s"],near_K=self.case["near_K"],
                        knot_weights=[c],clock_Hz=None,tip_pairs=4)
            grad += f*np.array(solve(case)["knot_sensitivities"][0])
        for sign,key in [(-1,"lower"),(1,"upper")]:
            knots = np.array(self.case["near_K"])+sign*np.sign(grad)*.05
            replay = solve(dict(self.case,quantum_K=0,near_K=knots.tolist(),clock_Hz=None))
            self.assertAlmostEqual(replay["contrasts"][-1][key]["value_K"],d[key]["value_K"])
            self.assertEqual(d[key]["profile_relaxation_K"],0)
        grad[0] -= sum(grad)
        anchored = solve(dict(self.case,subtract_initial=True))["contrasts"][-1]
        self.assertAlmostEqual(anchored["upper"]["knot_radius_K"],.05*sum(abs(grad)))
        delta = .05*np.sign(grad)
        knots = np.array(self.case["near_K"])+delta-delta[0]
        replay = solve(dict(self.case,quantum_K=0,near_K=knots.tolist()))
        self.assertAlmostEqual(replay["contrasts"][-1]["upper"]["value_K"],
                               anchored["upper"]["value_K"])

    def test_centroid(self):
        bins = [[.005,.007,.1,.9],[.007,.009,.1,.9]]
        case = dict(self.case,far_bins=bins,centroid_m=[.0069,.0069])
        direct = solve(self.case)["contrasts"][-1]
        relaxed = solve(case)["contrasts"][-1]
        for sign,key in [(-1,"lower"),(1,"upper")]:
            diff = sign*(relaxed[key]["value_K"]-direct[key]["value_K"])
            self.assertGreater(diff,0)
            self.assertAlmostEqual(diff,relaxed[key]["profile_relaxation_K"])

    def test_invalid(self):
        for q in (-.1,True,601):
            with self.assertRaises(ValueError):
                solve(dict(self.case,quantum_K=q))
        for rows in ([], [1], [[1,1]]):
            with self.assertRaises(ValueError):
                solve(dict(self.pair(),knot_weights=rows))
