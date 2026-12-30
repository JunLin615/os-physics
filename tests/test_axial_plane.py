from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import unittest

from os_physics import solve


class Plane(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_plane.json").read_text())

    def evaluate(self, x, y):
        free = [x*1e-6,1e-6+(x+y)*1e-7,y*1e-6]
        return solve(dict(self.data, free_overlap_m=free, overlap_plane_m=None))["compression_N"]

    def test_interior_peak_and_coverage(self):
        plane = solve(self.data)["plane"]
        self.assertEqual(plane["axes"], ["left","right"])
        self.assertEqual(len(plane["regions"]), 4)
        self.assertEqual(sum(F(r["area_fraction"]) for r in plane["regions"]),1)
        for i,row in enumerate(plane["peaks"]):
            x,y = map(F,row["parameters"])
            self.assertAlmostEqual(row["force_N"], self.evaluate(float(x),float(y))[i])
        self.assertEqual(plane["peaks"][1]["parameters"],["5/14"]*2)
        self.assertAlmostEqual(plane["peaks"][1]["force_N"],1000/7)
        self.assertAlmostEqual(max(self.evaluate(x,y)[1] for x,y in product((-1,1),repeat=2)),120.)

    def test_coincident(self):
        case = dict(self.data, free_overlap_m=[0]*3, overlap_plane_m={"x":[0]*3,"y":[0]*3})
        plane = solve(case)["plane"]
        self.assertEqual([r["loaded"] for r in plane["regions"]],[[False]*3])
        with self.assertRaises(ValueError):
            solve(dict(case, branch_limit=7))
        with self.assertRaises(ValueError):
            solve(dict(case, overlap_plane_m={"x":[0]*3}))
