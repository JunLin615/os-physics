import json
from pathlib import Path
import unittest

from os_physics import solve


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_timed.json").read_text())


class Timed(unittest.TestCase):
    def test_common_read(self):
        a = example()
        self.assertLess(solve(dict(a, partitions=1))["outer_K"][0], 0)
        y = solve(a)
        self.assertGreater(y["outer_K"][0], .0077)
        self.assertLess(y["outer_K"][1], .008)
        for name in ("low","high"):
            w = y[name]
            replay = solve(dict(a["timer"],kind="fin_flag",
                                readings_us=[[r,r] for r in w["read_us"]]))
            self.assertTrue(replay["feasible"])
            self.assertEqual(w["lost"],1)

    def test_signed_drive(self):
        a = example()
        a["times_us"] = [-20000000,100000,350000]
        a["power_W"] = [.1,-.2]
        a["terms"] = [[1,1,-200000,200000,1],[2,0,-300000,300000,-.2]]
        y = solve(a)
        for name in ("low","high"):
            w = y[name]
            r,s = [u/1e6 for u in w["read_us"][1:3]]
            direct = solve(dict(a["rod"], kind="fin_gate", times_s=[-20,.1,.35],
                                power_W=[.1,-.2], windows_s=[[r-.2,r],[s-.3,s]]))["windows"]
            x = direct[0]["mean_K"][1]-.2*direct[1]["mean_K"][0]
            self.assertAlmostEqual(x, sum(w["contrast_K"])/2, places=9)
            self.assertLess(y["outer_K"][0], x)
            self.assertGreater(y["outer_K"][1], x)

    def test_known(self):
        a = example()
        a["timer"]["readings_us"][1] = [200000,200000]
        y = solve(dict(a, power_W=[0.]))
        self.assertEqual(y["partitions"], 1)
        self.assertEqual(y["outer_K"], [0.,0.])
        a["timer"]["readings_us"][1] = [300000,300000]
        self.assertFalse(solve(a)["feasible"])

    def test_bad_terms(self):
        for terms in ([], [[1,0,0,0,1]], [[1,2,0,1,1]], [[4,0,0,1,1]]):
            with self.assertRaises(ValueError):
                solve(dict(example(),terms=terms))
