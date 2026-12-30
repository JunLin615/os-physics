import json
from pathlib import Path
import unittest

from os_physics import solve


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_delay.json").read_text())


class Delay(unittest.TestCase):
    def test_aliases(self):
        a = example()
        a["tones"].pop()
        result = solve(a)
        self.assertEqual(len(result["branches"]), 4)
        for shift, branch in zip((-2,-1,0,1), result["branches"]):
            t = .0143+shift
            self.assertTrue(branch["delay_s"][0] <= t <= branch["delay_s"][1])
            a["trial"]["delay_s"] = t
            self.assertTrue(solve(dict(a,delay_s=[t,t]))["trial"]["matches"])

    def test_shared(self):
        a = example()
        result = solve(a)
        self.assertTrue(result["trial"]["matches"])
        branch, = result["branches"]
        lo,hi = branch["delay_s"]
        self.assertTrue(.0141 < lo < .0143 < hi < .0145)
        for key in ("bead_capacity_J_K","lead_capacity_J_K"):
            low,high = branch[key]
            self.assertTrue(low <= a["trial"][key] <= high)
        a["trial"]["delay_s"] += 1
        t = a["trial"]["delay_s"]
        other = solve(dict(a,delay_s=[t-.01,t+.01]))
        self.assertFalse(other["trial"]["matches"])
        self.assertEqual(other["branches"],[])

    def test_independent_ladder(self):
        # Conductance b=1, total lead capacity 0.2, 256 equal RC intervals.
        import cmath
        from math import pi
        tones = []
        for f in (.1,.5,2.):
            s = 2j*pi*f
            n = 256
            y = n+.1*s/n
            for _ in range(n-1):
                y = .1*s/n + 1/(1/n+1/(y+.1*s/n))
            value = (1+(y+.3*s)/2)*cmath.exp(-s*.011)
            tones.append(dict(frequency_Hz=f,ac_ratio=[value.real,value.imag,.00002]))
        a = dict(kind="fin_delay", lead_W_K=[1,1], dc_ratio=[1.5,1.5],
                 delay_s=[-.1,.1],resolution_s=.0001,tones=tones,
                 trial=dict(contact_W_K=2.,lead_W_K=1,bead_capacity_J_K=.3,
                            lead_capacity_J_K=.2,delay_s=-.011))
        r = solve(a)
        self.assertTrue(r["trial"]["matches"])
        self.assertTrue(any(b["delay_s"][0] <= -.011 <= b["delay_s"][1] for b in r["branches"]))

    def test_invalid(self):
        for d in (dict(tones=[]),dict(dc_ratio=[1.,1.2]),dict(resolution_s=0.)):
            with self.assertRaises(ValueError):
                solve(dict(example(), **d))
