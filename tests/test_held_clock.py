import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
import unittest

from os_physics import solve
from os_physics._held_clock import _scales, _witness
from os_physics.clock_checks import _clip


def pairwise(marks, r):
    low, high = F(1,2), F(3,2)
    for (x, a, b), (y, c, d) in combinations(marks, 2):
        low = max(low, (c-b)/(y-x)-r)
        high = min(high, (d-a)/(y-x)+r)
    return low, high


class HeldClock(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/held_clock.json").read_text())

    def test_tangents(self):
        rng = Random(712)
        for _ in range(80):
            marks = [(F(t), F(t-rng.randrange(30)), F(t+rng.randrange(30)))
                     for t in sorted(rng.sample(range(500), 32))]
            r = F(1,20)
            self.assertEqual(_clip(F(1,2), F(3,2), r, marks), pairwise(marks, r))

    def test_branches(self):
        choices = {F(0): [(F(0), F(0))]}
        r = F(1,8)
        for t in range(1,6):
            choices[F(t)] = [(t+F(k,8), t+F(k+1,8)) for k in (-2,1)]
        result = _scales(choices, F(1,2), F(3,2), r, [1000])
        expected = []
        for bounds in product(*choices.values()):
            interval = pairwise([(t,a,b) for t,(a,b) in zip(choices, bounds)], r)
            if interval[0] <= interval[1]:
                expected.append(interval)
        for n in range(40,121):
            scale = F(n,80)
            good = any(a <= scale <= b for a,b in expected)
            self.assertEqual(good, any(a <= scale <= b for a,b in result))
            self.assertEqual(good, bool(_witness(choices, scale, r)))

    def test_two_modes(self):
        row = solve(self.case)
        self.assertEqual(row["scale_intervals"],
                         [["89/100", "183/200"], ["217/200", "111/100"]])
        self.assertEqual(row["clocks_s"]["rise"],
                         [["0","0"], ["1","9/10"], ["2","9/5"], ["3","27/10"]])
        self.assertFalse(solve(dict(self.case, scale=[1,1]))["feasible"])
        with self.assertRaises(ArithmeticError):
            solve(dict(self.case, branch_limit=1))

    def test_two_runs(self):
        self.case["held"]["second"] = self.case["held"]["rise"]
        self.case["runs"]["second"] = dict(end_s=3, checks_s=[[3,3.3,3.3]])
        self.assertEqual(solve(self.case)["scale_intervals"], [["109/100","111/100"]])
        self.case["runs"]["rise"]["checks_s"] = [[3,2.7,2.7]]
        self.assertFalse(solve(self.case)["feasible"])

    def test_last_tick(self):
        spec = self.case["held"]["rise"]
        spec["readings"] = {"a":[[3,300]], "b":[[3,301]]}
        case = dict(self.case, scale=[1,1], rate=0)
        self.assertTrue(solve(case)["feasible"])
        spec["readings"]["a"].append([3,300.1])
        self.assertFalse(solve(case)["feasible"])

    def test_single_clock(self):
        # Both samples fit their individual clock ranges but require a
        # 1.3 second increment over one nominal second.
        spec = self.case["held"]["rise"]
        spec.update(readings={"a":[[1,.9+300],[2,302.2]]}, error_K=0,
                    history=dict(times_s=[0,3], channels_K={"a":[300,303]}))
        case = dict(self.case, scale=[1,1], rate=.1)
        self.assertFalse(solve(case)["feasible"])
        for pair in spec["readings"]["a"][:]:
            spec["readings"]["a"] = [pair]
            self.assertTrue(solve(case)["feasible"])

    def test_invalid(self):
        spec = self.case["held"]["rise"]
        for change in [dict(period_s=0), dict(phase_s=.9, period_s=3, readings={"a":[[0,300]]}),
                       dict(readings={"a":[[4,300]]}), dict(history={}), dict(error_K=-1)]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, held=dict(rise=dict(spec, **change))))
