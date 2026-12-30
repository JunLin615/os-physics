import json
import unittest
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from os_physics import solve


class Clock(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"refresh_clock.json").read_text())

    def test_endpoint(self):
        row = solve(self.case)
        self.assertEqual(row["phase_open_closed_s"], [["1/25","19/100"]])
        self.assertEqual(row["slots"]["far"], [-1,0,1])

    def test_phase_conflict(self):
        groups = self.case["groups"]
        groups["near"].update(windows_s=[[.19,.19],[.24,.24]],channels_K={"c":[290,291]})
        self.assertFalse(solve(self.case)["feasible"])
        for key in groups:
            self.assertTrue(solve(dict(self.case,groups={key:groups[key]}))["feasible"])

    def test_direct_enumeration(self):
        windows = [[-1,0],[1,2],[3,3],[5,6]]
        for a in product(range(3),repeat=4):
            columns = [a,a[::-1]]
            g = dict(windows_s=windows,channels_K={str(i):[300+x for x in c] for i,c in enumerate(columns)})
            result = solve(dict(self.case,period_s=4,error_K=.5,groups={"r":g}))
            for j in range(1,9):
                phi = F(j,2)
                choices = [range((lo-phi)//4,(hi-phi)//4+1) for lo,hi in windows]
                possible = any(all(k[i]!=k[h] or abs(c[i]-c[h])<=1 for c in columns
                                   for i in range(4) for h in range(i)) for k in product(*choices))
                self.assertEqual(possible,any(F(l)<phi<=F(u) for l,u in result["phase_open_closed_s"]))

    def test_errors(self):
        for opts in [dict(groups={}),dict(period_s=False),dict(error_K=-1),dict(source="")]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,**opts))
        self.case["groups"]["near"]["windows_s"][1][0] = 0
        with self.assertRaises(ValueError):
            solve(self.case)
