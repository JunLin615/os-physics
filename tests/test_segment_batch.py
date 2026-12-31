from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from os_physics import examples, segment_batch, segment_store


class Batch(unittest.TestCase):
    def setUp(self):
        root = TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.files = {k:Path(root.name)/k for k in ("light","heavy")}
        for k,path in self.files.items():
            job = examples.load("analysis/solid_pulse")
            if k=="heavy":
                job["segments"][0]["base_m_s2"][0] *= 2
            segment_store.create(path,job,analysis="solid_pulse",source="synthetic",revision="t")

    def batch(self,**kwargs):
        return segment_batch.run(self.files,revision="t",fields=["steps/0/damping_J"],**kwargs)

    def test_rounds(self):
        first = self.batch(budget=1)
        self.assertEqual(first["next"],"heavy")
        self.assertFalse(first["observed_peaks"])
        second = self.batch(previous=first,budget=2)
        self.assertEqual(second["rows"]["light"]["processed"],2)
        self.assertEqual(second["rows"]["heavy"]["processed"],1)
        early = self.batch(replay=True)
        self.assertFalse(early["complete"])
        self.assertFalse(early["completed"])
        last = self.batch(previous=second)
        self.assertTrue(last["complete"])
        self.assertEqual(last["observed_peaks"]["steps/0/damping_J"]["case"],"heavy")
        with self.assertRaisesRegex(ValueError,"stale"):
            self.batch(previous=first)
        review = self.batch(replay=True,budget=4)
        finish = self.batch(replay=True,previous=review)
        self.assertEqual(finish["advanced"],2)
        self.assertEqual(finish["observed_peaks"],last["observed_peaks"])

    def test_pending(self):
        job = examples.load("analysis/solid_pulse")
        job["segments"][1]["dt_s"] = -1
        self.files["bad"] = self.files["light"].with_name("bad")
        segment_store.create(self.files["bad"],job,analysis="solid_pulse",source="synthetic",revision="t")
        self.assertEqual(self.batch(time_budget_s=0)["attempts"],0)
        result = self.batch()
        self.assertEqual(result["completed"],["light","heavy"])
        self.assertEqual(result["attempts"],8)
        self.assertIn("pending",result["rows"]["bad"]["error"])
        self.assertEqual(result["rows"]["bad"]["committed"],1)
