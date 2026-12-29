import json
from pathlib import Path
import unittest
from os_physics import solve


class Gauges(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/gauge.json").read_text())

    def test_rosette(self):
        for order in (1,2):
            result = solve(dict(self.case, order=order))
            gauges = result["fields"]["structure"]["strain_gauges"]
            for name, fraction in [("axial",0), ("diagonal",.5), ("lateral",1)]:
                grid = gauges[name]
                self.assertAlmostEqual(grid["area_m2"],5e-5)
                self.assertAlmostEqual(grid["strain"]*1e6,200*fraction)
                self.assertAlmostEqual(grid["free_strain"]*1e6,200)
                self.assertAlmostEqual(grid["elastic_strain"]*1e6,200*(fraction-1))
                self.assertAlmostEqual(grid["stress_Pa"]/1e6,14*(fraction-1))
            self.assertEqual(solve(result["case"])["structure"]["strain_gauges"], gauges)

    def test_shear(self):
        structure = solve(self.case)["case"]["structure"]
        structure["fixed"] = []
        structure["prescribed_m"] = [[3*i+j, point[1]*2e-4 if j==0 else 0]
                                     for i,point in enumerate(structure["nodes_m"]) for j in range(3)]
        out = solve(dict(structure, kind="solid"))["strain_gauges"]["diagonal"]
        self.assertAlmostEqual(out["strain"]*1e6,100)
        self.assertAlmostEqual(out["stress_Pa"]/1e6,7)

    def test_temperature_gradient(self):
        self.case["thermal"]["fixed_K"] = dict(left=300,right=320)
        self.case["materials"]["metal"]["alpha_law"] = dict(
            slope_per_K2=2e-7,range_delta_K=[-1,21])
        out = solve(self.case)["fields"]["structure"]["strain_gauges"]["axial"]
        # The patch spans temperature changes 5 to 15 K. Integrate d² before averaging.
        self.assertAlmostEqual(out["free_strain"]*1e6,200+.1*(15**3-5**3)/30)

    def test_tangent(self):
        self.case["strain_gauges"]["axial"]["axis"] = [0,0,1]
        with self.assertRaisesRegex(ValueError,"tangent"):
            solve(self.case)
