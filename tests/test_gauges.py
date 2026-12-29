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

    def test_offset_shear(self):
        from benchmarks.gauge_placement import case
        for n in (1,3):
            model = case(.001)
            model["parts"]["bar"]["shape"] = [n,n,1]
            grids = solve(model)["fields"]["structure"]["strain_gauges"]
            diagonal = grids["diagonal"]
            self.assertAlmostEqual(diagonal["area_m2"]*1e6,12)
            self.assertAlmostEqual(diagonal["centroid_m"][0],.011)
            gamma = 2*diagonal["strain"]-grids["axial"]["strain"]-grids["lateral"]["strain"]
            self.assertAlmostEqual(gamma*1e6,40)
            self.assertAlmostEqual(diagonal["elastic_strain"]*1e6,0)
        with self.assertRaisesRegex(ValueError,"uncovered"):
            solve(case(.009))

    def test_rotated_second_moment(self):
        from benchmarks.gauge_placement import case
        model = case(0)
        model["materials"]["metal"]["alpha_law"] = dict(
            slope_per_K2=2e-7,range_delta_K=[-1,21])
        reading = solve(model)["fields"]["structure"]["strain_gauges"]["diagonal"]
        var = (6**2+2**2)/24
        self.assertAlmostEqual(reading["free_strain"]*1e6,200+.1*(100+var))
