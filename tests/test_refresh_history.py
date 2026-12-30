import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import unittest

from os_physics import solve


def contains(result, phase):
    for part in result["phase_intervals"]:
        a, b = F(part["start_s"]), F(part["end_s"])
        if ((a < phase or a == phase and part["start_closed"])
                and (b > phase or b == phase and part["end_closed"])):
            return True
    return False


class ThermalScan(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/refresh_history.json").read_text())

    def test_singleton_and_conflict(self):
        result = solve(self.case)
        self.assertEqual(result["phase_intervals"], [
            dict(start_s="1/2", start_closed=True, end_s="1/2", end_closed=True)])
        self.assertEqual(result["updates_s"], [["1/2"]*2, ["3/2"]*2])
        self.case["channels_K"]["hot"][0] += .25
        self.assertTrue(solve(dict(self.case, history=None))["feasible"])
        self.assertFalse(solve(self.case)["feasible"])
        self.assertEqual(solve(dict(self.case, error_K=.125))["phase_s"], "5/8")

    def test_phase_wrap(self):
        case = dict(self.case, channels_K=dict(hot=[301,302], cold=[309,308]), error_K=.25)
        self.assertEqual(solve(case)["phase_intervals"], [
            dict(start_s="0", start_closed=False, end_s="1/20", end_closed=True),
            dict(start_s="3/4", start_closed=True, end_s="1", end_closed=True)])

    def test_exhaustive_slots(self):
        # Half-second grid. Each update, window and minimum spacing is
        # on the grid so any feasible read can be moved down to it.
        history = dict(times_s=[-2,0,2,4,6], channels_K=dict(
            hot=[300,302,300,302,300], cold=[302,302,300,300,302]))
        for spacing in [0,1]:
            for x, y in product(range(300,303), repeat=2):
                case = dict(self.case, period_s=2, min_spacing_s=spacing, history=history,
                            windows_s=[[0,3],[4,6]], error_K=.5,
                            channels_K=dict(hot=[x,301], cold=[y,301]))
                result = solve(case)
                for j in range(1,5):
                    def fits(name, r, i):
                        t = r-(r-j)%4
                        k, s = divmod(t+4,4)
                        u = history["channels_K"][name]
                        temp = u[k] if not s else u[k]+s*(u[k+1]-u[k])/4
                        return abs(temp-case["channels_K"][name][i]) <= .5

                    good = all(any(fits("hot", r, i) and fits("cold", q, i)
                                   for r in range(2*a, 2*b+1)
                                   for q in range(r+2*spacing, 2*b+1))
                               for i, (a,b) in enumerate(case["windows_s"]))
                    self.assertEqual(good, contains(result, F(j,2)))

    def test_invalid(self):
        for history in [{}, dict(self.case["history"], times_s=[1,3]),
                        dict(self.case["history"], times_s=[0,2,3]),
                        dict(self.case["history"], channels_K=dict(hot=[300,303]))]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, history=history))
        with self.assertRaises(ValueError):
            solve(dict(self.case, loss_check=True))
