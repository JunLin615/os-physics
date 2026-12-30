import json
from pathlib import Path
import unittest

from os_physics import solve


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_side.json").read_text())


class WireLoss(unittest.TestCase):
    def test_cover(self):
        a = example()
        result = solve(a)
        self.assertTrue(result["trial"]["matches"])
        branch, = result["branches"]
        t,u = branch["delay_s"]
        self.assertTrue(.014<t<.0143<u<.0146)
        for key in ("lead_capacity_J_K","bead_capacity_J_K"):
            x,y = branch[key]
            self.assertTrue(x<a["trial"][key]<y)
        self.assertEqual(solve(dict(a,trial=None,side_ratio=None,side_cells=1))["branches"],[])

    def test_ladder(self):
        from math import pi
        def input_ratio(s):
            n = 512
            shunt = (.5+s*30)/n
            y = n+shunt/2
            for _ in range(n-1):
                y = shunt/2+1/(1/n+1/(y+shunt/2))
            return 1+.1*y+.4*s
        d = input_ratio(0.)
        for f in (.01,.2,1.):
            r = input_ratio(2j*pi*f)
            a = dict(kind="fin_contact",lead_W_K=[.001,.001],dc_ratio=[d-1e-6,d+1e-6],
                     frequency_Hz=f,ac_ratio=[r.real,r.imag,.0002],side_ratio=[.5,.5])
            result = solve(a)
            for key, x in [("contact_W_K",.01),("lead_capacity_J_K",.03),
                           ("bead_capacity_J_K",.004)]:
                lo,hi = result[key]
                self.assertTrue(lo<x<hi)

    def test_invalid(self):
        for d in (dict(side_ratio=[-.1,1.]),dict(side_cells=0),dict(side_ratio=[0,.1])):
            with self.assertRaises(ValueError):
                solve(dict(example(),**d))
