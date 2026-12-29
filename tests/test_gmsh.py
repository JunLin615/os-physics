from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np
from benchmarks.import_coupon import case
from os_physics import solve
from os_physics.gmsh import read


FILE = Path(__file__).parents[1]/"examples/coupon.msh"
TEXT = FILE.read_text()


class Import(unittest.TestCase):
    def test_load(self):
        result = read(TEXT, "bench", .001)
        self.assertEqual(result["unlabelled_faces"], 2)
        self.assertEqual(result["node_tags"], [10,30,20,50])
        self.assertEqual(result["faces"]["clamp"], [[2,1,0]])
        self.assertEqual(result["cell_regions"], ["glass"])
        np.testing.assert_allclose(np.sum(solve(case())["reaction_N"], axis=0), [5]*3)

    @unittest.skipUnless(find_spec("meshio"), "optional independent reader")
    def test_readback(self):
        import meshio
        other = meshio.read(FILE)
        result = read(TEXT, "bench", .001)
        np.testing.assert_allclose(other.points*.001, result["nodes_m"])
        np.testing.assert_array_equal(other.cells_dict["tetra"], result["tetrahedra"])
        for tag, face in zip(other.cell_data_dict["gmsh:physical"]["triangle"],
                             other.cells_dict["triangle"]):
            name, = [k for k,v in other.field_data.items() if tuple(v)==(tag, 2)]
            self.assertEqual(sorted(face), result["node_sets"][name])

    def test_reject(self):
        for source, bad in [("2.2 0 8", "4.1 0 8"), ("10 30 20 50", "10 20 30 50"),
                            ("10 30 20 50", "10 30 20 99"), ("9 2 2", "8 2 2"),
                            ("30 20 50\n12", "30 20 10\n12"),
                            ("12 4 2", "12 11 2"), ("$EndNodes", "$End")]:
            with self.assertRaises(ValueError):
                read(TEXT.replace(source, bad), "bench", .001)

    def test_placement(self):
        import json
        spec = json.loads((FILE.parents[1]/"studies/coupon_registration.json").read_text())
        mesh = read(TEXT, "bench", .001, **spec)
        np.testing.assert_allclose(mesh["nodes_m"][1], [.1, .21, .3])
        np.testing.assert_allclose(mesh["patches"]["clamp"]["outward_area_m2"], [0,0,-.00005])
        with self.assertRaisesRegex(ValueError, "loaded face"):
            read(TEXT, "bench", .01, **spec)
        spec["placement"]["axes"][0][1] = -1
        with self.assertRaisesRegex(ValueError, "right-handed"):
            read(TEXT, "bench", .001, **spec)

    def test_placed_guides(self):
        from benchmarks.registered_support import case as registered
        for order in (1,2):
            data = registered(order)
            result = solve(data)
            support = result["roller_resultants"]
            np.testing.assert_allclose([row["force_N"] for row in support],
                                       [[0,5,0],[-5,0,0],[0,0,5]],atol=1e-11)
            moment = np.sum([row["moment_Nm"] for row in support],axis=0)
            point = data["metadata"]["patches"]["loaded face"]["centroid_m"]
            np.testing.assert_allclose(moment,np.cross(point,[-5,5,5]),atol=1e-11)

    def test_reject_interior_edge(self):
        from os_physics.gmsh import solid_case
        mesh = read(TEXT, "bench", .001)
        mesh["faces"]["clamp"].extend(mesh["faces"].pop("loaded face"))
        mesh["node_sets"]["clamp"] = [0,1,2,3]
        support = dict(patch="clamp",normal=[1,0,0],frame="bench")
        with self.assertRaisesRegex(ValueError,"off-patch"):
            solid_case(mesh,{"glass":{}},[support],{},"synthetic",2)
        with self.assertRaisesRegex(ValueError,"frame"):
            solid_case(mesh,{"glass":{}},[dict(support,frame="wrong")],{},"synthetic")

    def test_registered_clearance(self):
        from benchmarks.registered_support import case as registered
        for order in (1,2):
            model = registered(order,1e-9)
            self.assertEqual(model["metadata"]["stop_patches"],["loaded face"])
            self.assertEqual(model["stops"][0]["normal"],[1,-1,-1])
            out = solve(model)
            groups = out["stop_resultants"]+out["roller_resultants"]
            self.assertLess(groups[0]["normal_force_N"],0.)
            expected = [-5,5,5]
            np.testing.assert_allclose(np.sum([g["force_N"] for g in groups],axis=0),expected)
            np.testing.assert_allclose(np.sum([g["moment_Nm"] for g in groups],axis=0),
                                       np.cross([.1-1/300,.2+1/300,.3+1/300],expected))
            self.assertEqual(solve(registered(order,1e-5))["stop_resultants"][0]["energy_J"],0.)

    def test_stop_options(self):
        from os_physics.gmsh import solid_case
        mesh = read(TEXT, "bench", .001)
        spec = dict(patch="clamp",normal=[1,0,0],frame="bench",gap_m=0)
        for row in (spec,dict(spec,stiffness_N_m3=1e10,travel_m=1e-6)):
            with self.assertRaises(ValueError):
                solid_case(mesh,{"glass":{}},[row],{},"synthetic")
