import json
from pathlib import Path
import unittest

from os_physics import solve


class CommonHistory(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_lag_change.json").read_text())

    def test_shared(self):
        result = solve(self.case)
        one,two = result["primary_K"][-1],result["baseline_K"][-1]
        a,b = result["ranges_K"][-1]
        self.assertGreater(a,one[0]-two[1]+.005)
        self.assertLess(b,one[1]-two[0]-.005)
        reverse = solve(dict(self.case,near_lag_s=self.case["far_lag_s"],
                             far_lag_s=self.case["near_lag_s"],
                             baseline_lags_s=[self.case["near_lag_s"],self.case["far_lag_s"]]))
        u,v = reverse["ranges_K"][-1]
        self.assertAlmostEqual(a,-v)
        self.assertAlmostEqual(b,-u)

    def test_common_knots_and_clock(self):
        data = dict(self.case,near_lag_s=1.,far_lag_s=.4,lag_cells=None,
                    baseline_lags_s=[1.,.4],clock_uncertainty=dict(jitter_s=.001,modes_s=[]))
        row = solve(data)["contrasts"][-1]["upper"]
        self.assertEqual(row["knot_radius_K"],0)
        self.assertEqual(row["clock_linear_K"],0)
        self.assertGreater(row["clock_remainder_K"],0)
        self.assertAlmostEqual(row["radius_K"],row["clock_remainder_K"])

    def test_fixed_interiors(self):
        result = solve(self.case)
        a,b = result["ranges_K"][-1]
        for f,g in [(1.195,.798),(1.203,.806)]:
            row = solve(dict(self.case,near_lag_s=.795,far_lag_s=f,lag_cells=None,
                             baseline_lags_s=[1.21,g]))["contrasts"][-1]
            self.assertLess(a,row["lower"]["value_K"])
            self.assertGreater(b,row["upper"]["value_K"])

    def test_invalid(self):
        for value in [[1],True,[[.1,.2],[0,1]]]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,baseline_lags_s=value))
