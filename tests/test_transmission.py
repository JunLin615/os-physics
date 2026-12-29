import json
from pathlib import Path
import unittest

from os_physics import solve


class Window(unittest.TestCase):
    def setUp(self):
        self.request = json.loads((Path(__file__).parents[1]/"examples/transmission.json").read_text())
        self.case = self.request["case"]

    def test_uniform_and_translation(self):
        for order in (1,2):
            self.case["order"] = order
            for row in solve(self.request)["samples"]:
                self.assertAlmostEqual(row["waves"], 1.6)
        base = self.case["anchors"]["base"]
        del base["fixed_axes"]
        base["displacement_m"] = [None,None,3e-6]
        for row in solve(self.request)["samples"]:
            self.assertAlmostEqual(row["entrance_m"], 3e-6, places=13)
            self.assertAlmostEqual(row["waves"], 1.6)

    def test_quadratic_bending(self):
        del self.case["anchors"]["base"]["fixed_axes"]
        self.case["anchors"]["pin"] = dict(part="pane", point_m=[0,0,0], fixed_axes=[2])
        self.case["thermal"]["fixed_K"] = dict(base=300, top=320)
        self.case["mirror_axes"] = "xy"
        out = solve(self.request)
        for (x,y), row in zip(out["xy_m"],out["samples"]):
            # Free affine thermal strain gives u_z = alpha*g*(z²-x²-y²)/2.
            self.assertAlmostEqual(row["entrance_m"], -.05*(x*x+y*y), places=13)
            self.assertAlmostEqual(row["mean_delta_K"],10)
            self.assertAlmostEqual(row["waves"],1.6)

    def test_snapshots(self):
        thermal = self.case["thermal"]
        thermal.update(times_s=[0,.5,1], initial_K=300, capacity_J_m3K={"glass":2e6},
                       fixed_K=dict(base=[300,300,300], top=[300,320,300]),
                       snapshot_indices=[0,1,2])
        self.request["ambient_index"] = 1.5
        result = solve(self.request)
        cold,hot,end = result["snapshots"]
        self.assertEqual(cold["samples"][0]["waves"],0)
        self.assertGreater(hot["samples"][1]["thermo_optic_m"],0)
        self.assertEqual(hot["samples"][1]["thickness_path_m"],0)
        self.assertEqual(end["samples"],result["samples"])

    def test_reject(self):
        for changes in (dict(xy_m=[[.011,0]]), dict(range_K=[290,305]),
                        dict(frame="other"), dict(wavelength_m=0)):
            with self.assertRaises(ValueError):
                solve(dict(self.request, **changes))
