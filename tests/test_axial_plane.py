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

    def test_fragments_against_enumeration(self):
        from random import Random
        rng = Random(571)
        for i in range(20):
            def v():
                return [rng.randint(-2, 2) for _ in range(5)]
            case = dict(self.data, local_N_m=[1]*5, offset_m=[-2,-1,0,1,2],
                        support_N_m=2, torsion_Nm_rad=3, free_overlap_m=v() if i else [0]*5,
                        overlap_plane_m={"x":v(), "y":v()})
            a = solve(case)["plane"]
            b = solve(dict(case, plane_search="adaptive"))["plane"]
            self.assertEqual(sorted(a["regions"], key=str), sorted(b["regions"], key=str))
            self.assertEqual([r["exact_N"] for r in a["peaks"]], [r["exact_N"] for r in b["peaks"]])

    def test_many_rods_and_ties(self):
        n = 40
        case = dict(self.data, local_N_m=[1]*n, offset_m=list(range(n)),
                    support_N_m=1, torsion_Nm_rad=1, free_overlap_m=[0]+[-3]*(n-1),
                    overlap_plane_m={"x":[1]+[0]*(n-1), "y":[0]*n},
                    plane_search="adaptive", branch_limit=2)
        p = solve(case)["plane"]
        self.assertEqual([r["area_fraction"] for r in p["regions"]], ["1/2"]*2)
        self.assertEqual(p["peaks"][0]["exact_N"], "1/2")
        with self.assertRaisesRegex(ValueError, "exhausted"):
            solve(dict(case, branch_limit=1))
