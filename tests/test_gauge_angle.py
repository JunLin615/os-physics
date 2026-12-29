import unittest

import numpy as np

from benchmarks.gauge_angle import case
from benchmarks.gauge_placement import case as placement
from os_physics import solve
from os_physics.identify import solve as fit


class GaugeAngle(unittest.TestCase):
    def test_identifiability(self):
        rank = fit(**case("pair", angle=0.))
        self.assertEqual(rank["rank"], 6)
        self.assertEqual(rank["designs"]["diagonal"]["rank"], 7)
        self.assertIsNone(rank["std"])
        result = fit(**case(angle=-.15))
        self.assertEqual(result["fit_coordinates"][-1], "rad")
        np.testing.assert_allclose(result["estimates"][-4:], [70e9, 6e6, .25, -.15])
        for row in result["holdout"]:
            self.assertLess(abs(row["error"]), 1e-16)

    def test_grid_follows_axis(self):
        model = placement(0.)
        model["materials"]["metal"]["alpha_law"] = dict(
            slope_per_K2=2e-7, range_delta_K=[-1,21])
        model["strain_gauges"]["axial"]["offset_rad"] = np.pi/2
        assembly = solve(model)["case"]
        gauge = assembly["structure"]["strain_gauges"]["axial"]
        for face in gauge["faces"]:
            face.reverse()
        rotated = solve(assembly)["structure"]["strain_gauges"]["axial"]
        np.testing.assert_allclose(rotated["axis"], [0,1,0], atol=1e-15)
        self.assertAlmostEqual(rotated["free_strain"]*1e6, 200+.1*(100+2**2/12))
        for value in (True, "0", np.inf):
            gauge["offset_rad"] = value
            with self.assertRaisesRegex(ValueError, "offset_rad|JSON"):
                solve(assembly)

    def test_assembly_binding(self):
        model = placement(0.)
        model["strain_gauges"]["axial"]["offset_rad"] = 0.
        model["materials"]["metal"]["alpha_law"] = dict(
            slope_per_K2=2e-7, range_delta_K=[-1,21])
        assembly = solve(model)["case"]
        reading = dict(path="structure/strain_gauges/axial/free_strain",
                       value=1e-6*(200+.1*(100+20/12)), sigma=1e-9)
        run = dict(model=assembly, name="rotated", holdout=False, observations=[reading],
                   bindings={"structure/strain_gauges/axial/offset_rad": "angle"})
        result = fit(source="synthetic footprint variance", initial=dict(angle=.75), experiments=[run])
        self.assertAlmostEqual(result["estimates"][0], np.pi/4)
