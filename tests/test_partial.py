import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Partial(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples/partial.json").read_text())

    def test_rebuild(self):
        for n,m in ((1,1),(2,3),(3,2)):
            self.case["parts"]["base"]["shape"] = [1,n,m]
            self.case["parts"]["tip"]["shape"] = [1,m,n]
            r = solve(self.case)
            replay = solve(r["case"])
            report = replay["thermal_interfaces"][0]
            self.assertEqual(report, r["fields"]["thermal_interfaces"][0])
            self.assertAlmostEqual(report["mean_jump_K"],12.5)
            self.assertAlmostEqual(replay["balance_W"],0)
            for key,sign in (("a",1),("b",-1)):
                self.assertAlmostEqual(report["uncovered_"+key+"_m2"],2e-5)
                self.assertAlmostEqual(sum(report[key]["outward_W"]),sign)
                self.assertAlmostEqual(np.mean(report[key]["covered_fraction"]),.8)
                self.assertEqual(len(report[key]["nodes"]), (n+1)*(m+1))

    def test_area_guard(self):
        interface = self.case["thermal"]["thermal_interfaces"][0]
        interface.pop("overlap_m2")
        with self.assertRaisesRegex(ValueError,"incomplete coverage"):
            solve(self.case)
        interface["overlap_m2"] = 8e-5
        self.case["parts"]["tip"]["origin_m"][1] = .003
        self.case["thermal"]["absorption"]["points_m"][0][1] = .008
        with self.assertRaisesRegex(ValueError,"overlap_m2"):
            solve(self.case)
