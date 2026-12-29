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

    def test_pointing(self):
        from benchmarks.window_readout import case
        request = case()
        result = solve(request)["readout"]
        for term, microrad in [("thermo_optic",-64), ("thickness",80), ("total",16)]:
            self.assertAlmostEqual(result[term]["angle_rad"][0]*1e6, microrad)
            self.assertAlmostEqual(result[term]["angle_rad"][1]*1e6, 0)
            self.assertLess(result[term]["rms_m"], 1e-18)
        request["case"]["order"] = 1
        self.assertLess(solve(request)["readout"]["total"]["angle_rad"][0],0)

    def test_aperture(self):
        from benchmarks.window_readout import case
        request = case()
        plate = request["case"]
        # A fixed top point and cold base create a non-affine temperature footprint.
        plate["anchors"]["warm"] = dict(part="pane",point_m=[.005,.005,.004])
        plate["thermal"]["fixed_K"] = dict(base=300,warm=320)
        out = solve(request)["readout"]
        self.assertLess(out["cross_m2"], -1e-18)
        self.assertAlmostEqual((out["total"]["rms_m"]*1e9)**2,
                               sum((out[k]["rms_m"]*1e9)**2 for k in ("thermo_optic","thickness"))
                               +2*out["cross_m2"]*1e18)
        request["weights"] = [1,1,1,0,0,0,0,0,0]
        with self.assertRaisesRegex(ValueError, "noncollinear"):
            solve(request)
