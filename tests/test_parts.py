import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from os_physics import solve


class Parts(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/parts.json").read_text())

    def test_series(self):
        for n in (1,2):
            for p in self.case["parts"].values():
                p["shape"] = [n,n,n]
            self.case["order"] = n
            out = solve(self.case)
            self.assertAlmostEqual(out["anchors"]["probe"]["mean_displacement_m"][0],1.5e-6,places=13)
            np.testing.assert_allclose(np.array(out["fields"]["stress_Pa"])[:,0],1e5)
            self.assertEqual(out["max_snap_m"],0)
            self.assertEqual(solve(out["case"])["displacement_m"],out["fields"]["displacement_m"])

    def test_wrong_part(self):
        self.case["anchors"]["probe"]["part"] = "base"
        with self.assertRaisesRegex(ValueError,"matches 0"):
            solve(self.case)

    def test_bad_bond(self):
        self.case["parts"]["base"]["shape"] = [1,2,1]
        with self.assertRaisesRegex(ValueError,"nonconforming"):
            solve(self.case)
        self.case["parts"]["tip"]["origin_m"][0] = .009
        with self.assertRaisesRegex(ValueError,"overlap"):
            solve(self.case)
