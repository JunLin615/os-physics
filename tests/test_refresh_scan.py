from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import unittest

from os_physics import solve


class Serial(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"refresh_scan.json").read_text())

    def test_order(self):
        data = solve(self.case)
        self.assertEqual(data["phase_open_closed_s"],[["9/100","11/100"]])
        self.assertEqual(data["reads_s"][1],["9/100","11/100"])
        self.assertFalse(solve(dict(self.case,order=["b","a"]))["feasible"])

    def test_enumerate(self):
        # Times and spacing are integers. At half-integer phases the
        # earliest solution, if any, lies on the half-integer grid too.
        for step in (0,1):
            for period in (2,5,7):
                for phase in range(1,2*period+1):
                    possible = set()
                    for row in product(range(5),repeat=2):
                        if row[0]+2*step<=row[1]:
                            possible.add(row)
                    slots = [[tuple((x+6*j-phase)//(2*period) for x in pair)
                              for pair in possible] for j in range(3)]

                    def fits(pattern):
                        reachable = set(slots[0])
                        for i in (1,2):
                            reachable = {new for new in slots[i] for old in reachable
                                         if all(new[c]>old[c] or not pattern[(i-1)*2+c]
                                                for c in (0,1))}
                        return bool(reachable)

                    for pattern in product(range(2),repeat=4):
                        v = {key:[300,300+pattern[i],300+pattern[i]+pattern[i+2]]
                             for i,key in enumerate("ab")}
                        row = solve(dict(self.case,windows_s=[[0,2],[3,5],[6,8]],
                                         channels_K=v,period_s=period,min_spacing_s=step))
                        self.assertEqual(fits(pattern),any(F(a)<F(phase,2)<=F(b)
                                                          for a,b in row["phase_open_closed_s"]))

    def test_validation(self):
        for opts in [dict(order=["b","b"]),dict(min_spacing_s=.03),dict(error_K=-.1),
                     dict(period_s=.01),dict(order="ab"),dict(windows_s=[[1,2],[2,3]])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,**opts))

    def test_ordered_radius(self):
        from benchmarks.fin_jitter import limit
        rows = [[0,0],[0,2],[2,2]]
        self.assertEqual(limit([0,10,20],rows,24,spacing=1)["radius_us"],1)
        self.assertEqual(limit([0,10,20],rows,24,spacing=1,reverse=True)["radius_us"],3)
        self.assertEqual(limit([0,10,20],rows,24,spacing=10)["excluded_through_us"],4)
