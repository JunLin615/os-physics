import json
from tempfile import TemporaryDirectory
import unittest

from os_physics import examples, follower_solid, segment_store as store


def crossing():
    job = examples.load("analysis/follower_slip")
    for body in job["bodies"].values():
        body["fixed_axes"] = {"z-":[0,1,2],"z+":[0,1,2]}
    steps = job["steps"]
    job.update(track_motion=True, steps=[steps[0],dict(steps[-1],scans=3,event_s=.02),steps[-1]])
    return job


class Stream(unittest.TestCase):
    def test_stream(self):
        job = crossing()
        direct = follower_solid.solve(**job)
        with TemporaryDirectory() as root:
            path = root+"/shoe"
            store.create(path,job,analysis="follower_stream",revision="local",source="test")
            token = None
            for i,expected in enumerate(direct["history"]):
                report = store.advance(path,revision="local",budget=1,checkpoint=token,
                                       fields=["history/0/contact/slip_work_J"])
                token = json.loads(json.dumps(report["checkpoint"]))
                result = store.sample(path,i)["result"]
                self.assertEqual(result["history"],[expected])
                if i==1:
                    self.assertIsNone(report["total"])
                    self.assertGreater(len(result["command"]["cursor"]["pending"]),1)
                    self.assertEqual(report["processed_commands"],1)
                    self.assertTrue(store.advance(path,revision="local",replay=True)["complete"])
            self.assertEqual(result["restart"],direct["restart"])
            self.assertEqual(report["processed_commands"],3)
            self.assertEqual(report["summary"]["history/0/contact/slip_work_J"]["sum"],
                             direct["restart"]["cumulative_slip_J"])
            self.assertEqual(store.advance(path,revision="local",replay=True)["total"],
                             len(direct["history"]))

    def test_limit(self):
        job = crossing()
        job["steps"][1]["max_trials"] = 6
        with TemporaryDirectory() as root:
            path = root+"/shoe"
            store.create(path,job,analysis="follower_stream",revision="local",source="test")
            for _ in range(2):
                with self.assertRaisesRegex(ValueError,"max_trials exhausted"):
                    store.advance(path,revision="local")
                self.assertEqual(store.sample(path,1)["result"]["command"]["cursor"]["trials"],4)
                self.assertEqual(store.sample(path,2)["result"]["command"]["cursor"]["trials"],6)
