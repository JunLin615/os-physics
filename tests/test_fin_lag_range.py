import json
from pathlib import Path
import unittest

from os_physics import solve


class LagRange(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_lag_range.json").read_text())
        self.case["tip_pairs"] = 1

    def test_fixed(self):
        fixed = solve(dict(self.case,near_lag_s=.8,far_lag_s=1.2,lag_cells=None))
        same = solve(dict(self.case,near_lag_s=[.8,.8],far_lag_s=[1.2,1.2],lag_cells=1))
        for row,span in zip(fixed["contrasts"],same["ranges_K"]):
            self.assertEqual(span,[row[k]["value_K"] for k in ("lower","upper")])

    def test_any_lag(self):
        case = dict(self.case,near_lag_s=[.8,1.2],far_lag_s=[.79,.81],near_error_K=.02)
        box = solve(case)
        for near,far in [(.8,.791),(.92,.795),(1.,.8),(1.2,.809)]:
            fixed = solve(dict(case,near_lag_s=near,far_lag_s=far,lag_cells=None))
            for row,(a,b) in zip(fixed["contrasts"],box["ranges_K"]):
                self.assertGreaterEqual(row["lower"]["value_K"],a)
                self.assertLessEqual(row["upper"]["value_K"],b)
        p,q,d = box["spatial_norm"]
        self.assertLess(d,p+q)

    def test_curvature(self):
        # Use an initial short pulse and a lag interval straddling
        # the near lag, with no interpolation of the near endpoints.
        data = dict(self.case,near_lag_s=[1.,1.],far_lag_s=[.9,1.1],lag_cells=1,
                    quantum_K=0.,subtract_initial=False)
        coarse = solve(data)["cells"][0]["contrasts"]
        fine = solve(dict(data,lag_cells=4))["cells"]
        for i,row in enumerate(coarse):
            self.assertLess(max(item["contrasts"][i]["interpolation_K"] for item in fine),
                            row["interpolation_K"]/10)

    def test_invalid(self):
        for change in [dict(lag_cells=0),dict(lag_cells=True),dict(near_lag_s=[1,.2]),
                       dict(far_lag_s=[0,.1]),dict(near_lag_s=.2),dict(subtract_initial=False)]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,**change))
