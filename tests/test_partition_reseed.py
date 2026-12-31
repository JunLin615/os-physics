import unittest

from os_physics import project
from test_partition_skin import cut
from test_partition_radial import radial


def refined(job,level=1):
    for step in job["edits"][1:]:
        f = step["advance"]["follower"]
        f.update(split=True,front=True)
        f["pairs"][0]["competition"] = "minimum_gap"
        f["pairs"][0]["friction"].setdefault("wear_m3_J",1e-6)
    job["edits"][1]["advance"]["follower"]["front_levels"] = level
    return job


class Reseed(unittest.TestCase):
    def check_transfer(self,job,level):
        rows = project.run(refined(job,level),"partition_history")["history"]
        for row in rows[1:]:
            self.assertEqual(row["skin_history"]["front_levels"],level)
        first = rows[2]["interval"]["contact_steps"][0]
        transfer = first["skin_transfer"]["bar"]
        detail = transfer["refinement"]
        self.assertEqual(detail["method"],"reseed")
        self.assertGreaterEqual(min(detail["receiver_panels"]),4**level)
        for sample in first["contact"]["samples"]:
            self.assertLessEqual(sample["fraction"],.25**level)
        return transfer

    def test_cut(self):
        t = self.check_transfer(cut(),1)
        area = .25-.5*.005**2
        self.assertAlmostEqual(t["materials"]["A"]["carried_m2"],area,12)
        self.assertAlmostEqual(t["spring_after_J"],area*.002,12)
        self.assertAlmostEqual(t["wear"]["retained"]["wear_m3"],area*.0048*20e-6,15)

    def test_restart(self):
        from tempfile import TemporaryDirectory
        from os_physics import segment_store
        job = refined(cut())
        history = project.run(job,"partition_history")["history"]
        with TemporaryDirectory() as root:
            db = root+"/job.db"
            segment_store.create(db,job,analysis="partition_history",revision="a",source="synthetic")
            first = segment_store.advance(db,revision="a",budget=2)
            segment_store.advance(db,revision="a",checkpoint=first["checkpoint"])
            self.assertEqual(segment_store.sample(db,2)["result"]["history"],history[2:])

    @unittest.expectedFailure  # #2823
    def test_radial(self):
        job = radial(True)
        mesh = job["reference"]
        mesh["nodes_m"][6][0] = mesh["nodes_m"][7][1] = 1.1
        t = self.check_transfer(job,1)
        self.assertAlmostEqual(t["wear"]["retained"]["slip_J"],.048,12)
        self.assertAlmostEqual(sum(t["heat"]["retained"].values()),.048,12)

    @unittest.expectedFailure  # #2823
    def test_radial_edge(self):
        t = self.check_transfer(radial(True),1)
        self.assertAlmostEqual(t["wear"]["retained"]["slip_J"],.048*.995**2,12)
        self.assertAlmostEqual(sum(t["heat"]["retained"].values()),.048*.995**2,12)
