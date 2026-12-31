import unittest

from os_physics import examples, workflow


class Audit(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("workflow/assembly_audit")
        self.new = self.job["inputs"]["rebuilt"]

    def check(self):
        return workflow.solve(**self.job)["steps"]["audit"]["fields"]

    def test_declared(self):
        row = self.check()
        self.assertTrue(row["solved"])
        self.assertEqual(len(row["patches"]), 4)
        self.assertAlmostEqual(sum(p["common_m2"] for p in row["patches"]), 4e-4)
        self.assertNotEqual(*[s["vibration"]["frequency_Hz"][0] for s in row["fields"].values()])
        self.assertEqual(set(row["fields"]["rebuilt"]["observations"]), {"optic", "reference"})

    def test_mismatch(self):
        self.new["ties"][0]["a"][1] = "joint"
        self.new["observations"]["reference"]["datum"][0] = "cold"
        self.new["vibration"]["transient"]["loads"][1][0]["force_N"][0] = -20
        row = self.check()
        self.assertTrue(row["geometry_within"])
        self.assertFalse(row["solved"])
        for path in ("ties/0/a/1", "observations/reference/datum/0",
                     "vibration/transient/loads/1/0/force_N/0"):
            self.assertFalse(row["changes"][path]["intended"])

    def test_geometry(self):
        self.new["bodies"]["cold"]["mesh"]["placement"]["origin_m"][1] += .001
        hot = self.new["bodies"]["hot"]["mesh"]
        hot["text"] = hot["text"].replace('"mount"', '"lost"')
        row = self.check()
        self.assertFalse(row["solved"])
        self.assertEqual(sum(p["within"] for p in row["patches"]), 1)
        lost = next(p for p in row["patches"] if "reason" in p and p["body"] == "hot")
        self.assertIn("beams/scan/face", lost["uses"]["rebuilt"])
        self.assertIn("ties/0/a", lost["uses"]["reference"])

    def test_wrong_intent(self):
        self.new["bodies"]["hot"]["foundations"]["mount"]["stiffness_N_m3"] = 1e10
        self.assertFalse(self.check()["within"])
