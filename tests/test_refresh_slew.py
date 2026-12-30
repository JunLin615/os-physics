import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import unittest

from os_physics import solve


class HeldSlew(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/refresh_slew.json").read_text())

    def test_common_phase(self):
        self.assertFalse(solve(self.case)["feasible"])
        for key, group in self.case["groups"].items():
            self.assertEqual(solve(dict(self.case, groups={key: group}))["minimum_error_K"], "0")
        result = solve(dict(self.case, error_K=.5))
        self.assertEqual(result["minimum_error_K"], "1/2")
        self.assertEqual(result["phase_open_closed_s"], [["0","1"]])

    def test_nonadjacent_pair(self):
        row = dict(windows_s=[[0,0],[1,1],[2,2]], channels_K={"x":[300,302,304]})
        result = solve(dict(self.case, groups=dict(test=row)))
        self.assertEqual(result["limiting_pair"]["rows"], [0,2])
        self.assertEqual(result["minimum_error_K"], "1")

    def test_all_pairs(self):
        times = [-4,0,1,5]
        for values in product((300,301,304),repeat=4):
            for slew in [0, .5]:
                g = dict(windows_s=[[t,t] for t in times], channels_K=dict(v=list(values)))
                result = solve(dict(self.case, groups={"x":g}, period_s=3, slew_K_s=slew))
                radii = []
                for k in range(1,7):
                    p = F(k,2)
                    slots = [(t-p)//3 for t in times]
                    radius = max([0]+[(abs(values[j]-values[i])-3*F(slew)*(slots[j]-slots[i]))/2
                                      for i,j in combinations(range(4),2)])
                    self.assertEqual(radius <= .25, any(F(a)<p<=F(b)
                                     for a,b in result["phase_open_closed_s"]))
                    radii.append(radius)
                self.assertEqual(min(radii), F(result["minimum_error_K"]))
                self.assertEqual(max(radii), F(result["worst_phase_error_K"]))
                row = result["optimal_history"]["x"]
                found = list(map(F,row["indications_K"]["v"]))
                self.assertEqual(max(abs(a-b) for a,b in zip(values,found)), min(radii))
                for i,j in combinations(range(4),2):
                    self.assertLessEqual(abs(found[j]-found[i]),
                                         3*F(slew)*(row["slots"][j]-row["slots"][i]))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, slew_K_s=-1))
        self.case["groups"]["near"]["windows_s"][0][1] = .1
        with self.assertRaises(ValueError):
            solve(self.case)
