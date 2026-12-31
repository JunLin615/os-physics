import unittest

from os_physics import examples, gmsh, mesh_project, project, solve


def split():
    job = examples.load("mesh_contact")
    mesh = job["mount"]["bodies"]["hot"]["mesh"]
    a,b = mesh["faces"].pop("mount")
    mesh["faces"].update(first=[a], second=[b])
    # Independent opposite diagonal of x=0, outward -x.
    p,q,r,s = [0,0,0], [0,0,.01], [0,.01,.01], [0,.01,0]
    mesh["bind_boundaries"] = dict(mount=dict(groups=["first","second"], region="pad",
                                              footprint_m=[[p,q,s],[q,r,s]]))
    return job, mesh


class Binding(unittest.TestCase):
    def test_named(self):
        job, mesh = split()
        expected = examples.solve("mesh_contact")
        actual = solve(job)
        self.assertEqual(expected["response"], actual["response"])
        audit = actual["mount"]["case"]["metadata"]["bodies"]["hot"]["boundary_audit"]
        self.assertAlmostEqual(audit["mount"]["common_m2"], 1e-4)
        self.assertIn("first", mesh["faces"])

    def test_errors(self):
        for change, error in [(dict(groups=["first"]), "footprint"),
                              (dict(groups=["joint"]), "boundary"),
                              (dict(region="glass"), "region")]:
            _, mesh = split()
            mesh["bind_boundaries"]["mount"].update(change)
            with self.assertRaisesRegex(ValueError, error):
                mesh_project.read_mesh(dict(mesh, frame="bench"))
        _, mesh = split()
        mesh["bind_boundaries"]["second"] = mesh["bind_boundaries"]["mount"]
        with self.assertRaisesRegex(ValueError, "reused"):
            mesh_project.read_mesh(dict(mesh, frame="bench"))

    def test_follow(self):
        j = examples.load("analysis/follower_slip")
        j["steps"] = j["steps"][:1]
        expected = project.run(j, "follower_solid")
        m = j["geometry"]["bodies"]["shoe"]["mesh"]
        original = gmsh.read(**m)
        tri = [[original["nodes_m"][i] for i in f] for f in original["faces"]["z-"]]
        m["text"] = m["text"].replace('"z-"','"renamed"')
        m["bind_boundaries"] = {"z-":dict(groups=["renamed"], region="solid", footprint_m=tri)}
        r = project.run(j, "follower_solid")
        self.assertTrue(r["boundary_audit"]["shoe"]["z-"]["within"])
        self.assertEqual(r["history"], expected["history"])
