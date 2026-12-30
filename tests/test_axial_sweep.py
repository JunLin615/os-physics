from fractions import Fraction as F
import json
from pathlib import Path
import unittest
import numpy as np

from os_physics import solve


class Sweep(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples"/"axial_sweep.json"
        self.case = json.loads(path.read_text())

    def test_interior_peak(self):
        r = solve(self.case)["sweep"]
        self.assertFalse(r["unresolved"])
        self.assertEqual(len(r["pieces"]), 2)
        self.assertAlmostEqual(float(F(r["peaks"][2]["parameter"])), 7/48)
        self.assertAlmostEqual(r["peaks"][2]["force_N"], 125/3)
        self.assertLess(r["pieces"][0]["start"]["compression_N"][2], 30.)
        self.assertLess(r["pieces"][-1]["end"]["compression_N"][2], 30.)

    def test_replay(self):
        rng = np.random.default_rng(53)
        for _ in range(8):
            d, v = rng.normal(size=(2,3))*1e-6
            data = dict(self.case, free_overlap_m=d.tolist(), overlap_sweep_m=v.tolist())
            result = solve(data)["sweep"]
            self.assertFalse(result["unresolved"])
            last = "-1"
            for row in result["pieces"]:
                self.assertEqual(last, row["start"]["parameter"])
                last = row["end"]["parameter"]
                for point in (row["start"], row["end"]):
                    z = float(F(point["parameter"]))
                    ref = solve(dict(self.case, free_overlap_m=(d+v*z).tolist(), overlap_sweep_m=None))
                    np.testing.assert_allclose(point["compression_N"], ref["compression_N"], atol=1e-10)
            self.assertEqual(last, "1")

    def test_binary_near_tie(self):
        data = dict(self.case, free_overlap_m=[-3e-7,1e-7,7e-7])
        r = solve(data)["sweep"]
        if not r["unresolved"]:
            self.assertGreater(r["peaks"][0]["force_N"], 0)
            self.assertLess(r["peaks"][0]["force_N"], 1e-14)
        else:
            self.assertNotIn("peaks", r)
        with self.assertRaises(ValueError):
            solve(dict(self.case, overlap_sweep_m=[0]))
