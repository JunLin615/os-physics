from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import unittest

from os_physics import solve


class Gaps(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/refresh_gaps.json").read_text())

    def test_one_loss(self):
        self.assertFalse(solve(dict(self.case, max_missed=0))["feasible"])
        result = solve(self.case)
        self.assertEqual(result["minimum_missed"], 1)
        self.assertEqual(result["history"]["bank"]["slots"], [-1,-1,1])

    def test_shared_bank(self):
        self.case["groups"]["bank"]["channels_K"]["b"] = [302,300,300]
        self.assertFalse(solve(self.case)["feasible"])
        self.assertFalse(solve(dict(self.case, max_missed=2))["feasible"])
        del self.case["groups"]["bank"]["channels_K"]["a"]
        self.assertTrue(solve(self.case)["feasible"])

    def test_masks(self):
        times = [0,1,3,6]
        for a in product(range(3), repeat=4):
            signals = {"a":[300+v for v in a], "b":[300,300,301,301]}
            group = dict(windows_s=[[t,t] for t in times], channels_K=signals)
            case = dict(self.case, groups={"g":group}, period_s=2, slew_K_s=.5, error_K=.25)
            result = solve(case)
            best = None
            for phase in [1,2]:
                slots = [(t-phase)//2 for t in times]
                possible = []
                for mask in product((0,1), repeat=slots[-1]-slots[0]+1):
                    if any(x and y for x,y in zip(mask, mask[1:])):
                        continue
                    held = [k-mask[k-slots[0]] for k in slots]
                    if all(abs(v[j]-v[i]) <= held[j]-held[i]+.5
                           for v in signals.values() for i,j in combinations(range(4),2)):
                        possible.append(sum(mask))
                self.assertEqual(bool(possible), any(F(l)<phase<=F(h)
                                     for l,h in result["phase_open_closed_s"]))
                if possible and (best is None or min(possible)<best):
                    best = min(possible)
            self.assertEqual(best, result.get("minimum_missed"))
            if best is not None:
                row = result["history"]["g"]
                for key, col in signals.items():
                    y = list(map(F,row["indications_K"][key]))
                    self.assertTrue(all(abs(v-x) <= .25 for v,x in zip(y,col)))
                    for i,j in combinations(range(4),2):
                        self.assertLessEqual(abs(y[j]-y[i]), row["slots"][j]-row["slots"][i])

    def test_serial(self):
        from benchmarks.fin_held_slew import case, replay

        data = case([0, 1, 2], [[0,100], [0,100], [200,0]], 1000000, 1, 100)
        data.update(max_missed=1)
        result = solve(data)
        self.assertEqual(result["minimum_missed"], 1)
        self.assertEqual(len(replay(data, result)), 1)
        result["history"]["TC2"]["slots"][-1] -= 1
        with self.assertRaises(ArithmeticError):
            replay(data, result)

    def test_limits(self):
        for v in [-1, True, .5]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,max_missed=v))
        with self.assertRaises(ArithmeticError):
            solve(dict(self.case,work_limit=1))
