import unittest

from benchmarks.mesh_edits import job
from os_physics import mesh_edits


class Patch(unittest.TestCase):
    def test_cut(self):
        h = job()
        h["layers"] = h["layers"][:2]
        step = h["layers"][1]
        for p in step["layer"]["mesh"]["nodes_m"]:
            p[1] *= .5
        step["expected_regions"]["body"].update(centroid_m=[.005,.0025,.005], volume_m3=5e-7)
        step["retained_m3"]["body"] = 5e-7
        a,b,c,d = [[0,y,z] for y,z in [(0,0),(0,.01),(.005,.01),(.005,0)]]
        spec = dict(footprint_m=[[a,b,c],[a,c,d]])
        step["patch_changes"] = dict(support=dict(mount=spec))
        result = mesh_edits.compile_history(**h)
        check = result["edits"][1]["registration"]["patches"]["mount"]
        self.assertAlmostEqual(check["reference_only_m2"],5e-5)
        self.assertTrue(check["expected_coverage"]["within"])
        # Same area but attached to the wrong half.
        for p in (a,b,c,d):
            p[1] += .005
        with self.assertRaisesRegex(ValueError,"footprint"):
            mesh_edits.compile_history(**h)

    def test_rotation(self):
        h = job()
        h["layers"] = h["layers"][:2]
        step = h["layers"][1]
        for p in step["layer"]["mesh"]["nodes_m"]:
            p[0],p[1] = .01-p[1],p[0]
        step["offsets_m"] = dict(support=dict(mount=[.01,0,0]))
        spec = dict(rotation=[[0,-1,0],[1,0,0],[0,0,1]])
        step["patch_changes"] = dict(support=dict(mount=spec))
        mesh_edits.compile_history(**h)
        spec["rotation"][2][2] = -1
        with self.assertRaisesRegex(ValueError,"proper"):
            mesh_edits.compile_history(**h)
