from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from os_physics import solve


class Margin(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_bank.json").read_text())

    def test_replay(self):
        modes = {"common":[1e-7]*3, "tilt":[-2e-7,0,2e-7], "centre":[0,2e-7,0]}
        m = solve(dict(self.case, overlap_modes_m=modes))["contact_margin"]
        self.assertEqual(m["status"], "touch_possible")
        self.assertLess(F(m["scale"]), 1)
        for scale in (.9999, 1.0001):
            overlap = [d+scale*sum(float(F(m["weights"][k]))*v[i] for k,v in modes.items())
                       for i,d in enumerate(self.case["free_overlap_m"])]
            r = solve(dict(self.case, free_overlap_m=overlap))
            self.assertEqual([f>0 for f in r["compression_N"]] == m["loaded"], scale<1)

    def test_rational_limit(self):
        case = dict(self.case, local_N_m=[1,1,1], support_N_m=1, torsion_Nm_rad=1,
                    offset_m=[-1,0,1], free_overlap_m=[-3,1,-3], overlap_modes_m={"middle":[0,1,0]})
        m = solve(case)["contact_margin"]
        self.assertEqual(m["scale"], "1")
        self.assertEqual(m["weights"], {"middle":"-1"})
        self.assertEqual(m["status"], "touch_possible")
        case["free_overlap_m"] = [-3,0,-3]
        self.assertEqual(solve(case)["contact_margin"]["status"], "initial_touch")

    def test_invariant_and_bad_input(self):
        m = solve(dict(self.case, overlap_modes_m={"zero":[0]*3}))["contact_margin"]
        self.assertEqual(m["status"], "invariant")
        for modes in ({}, {"x":[1,2]}, {"a":[True]*3}):
            with self.assertRaises(ValueError):
                solve(dict(self.case, overlap_modes_m=modes))
