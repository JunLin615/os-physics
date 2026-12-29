import unittest

from benchmarks.solid_readings import case
from os_physics.project import run, record, replay


class SolidReadings(unittest.TestCase):
    def test_gradient_and_replay(self):
        project = record(case(), analysis="solid_gauges", source="synthetic", revision="test",
                         readings={"gauges/top/mean_strain": dict(unit="1", absolute=1e-12)})
        fields = project["fields"]
        self.assertEqual(len(fields["snapshots"]), 2)
        for name, expected in [("top", 100), ("side", 50)]:
            patch = fields["gauges"][name]
            self.assertAlmostEqual(patch["mean_strain"]*1e6, expected)
            self.assertAlmostEqual(patch["pose"]["mean_m"][1]*1e6, expected*.005)
        self.assertTrue(replay(project)["within"])
        project["case"]["states"][1]["delta_K"] = [0]*8
        self.assertFalse(replay(project)["within"])

    def test_coverage_and_clock(self):
        data = case(2)
        data["clock_pairs_s"] = [[0,0],[.5,.75],[1,1]]
        for p in data["gauges"]["side"]["patch"]["nodes_m"]:
            p[1] += .005
        fields = run(data, "solid_gauges")
        self.assertEqual(fields["gauges"]["side"]["status"], "incomplete")
        self.assertAlmostEqual(fields["gauges"]["top"]["mean_strain"]*1e6, 75)
        self.assertEqual(fields["local_times_s"], [0,1])
        self.assertEqual(fields["gauges"]["top"]["times_s"], [0,.75,1])

    def test_shared_mesh(self):
        data = case()
        data["states"][1]["order"] = 1
        with self.assertRaisesRegex(ValueError, "state 1"):
            run(data, "solid_gauges")
        data = case()
        faces = data["gauges"]["side"]["triangles"]
        faces.append(faces[0][::-1])
        with self.assertRaisesRegex(ValueError, "side.*exterior"):
            run(data, "solid_gauges")
