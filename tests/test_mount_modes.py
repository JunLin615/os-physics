import unittest
import numpy as np

from os_physics import examples
from os_physics.project import run


class MountModes(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("analysis/tie_preload")
        self.job["materials"]["pad"]["rho_kg_m3"] = 2700
        self.job["vibration"] = dict(stage=0, count=48)

    def solve(self):
        return run(self.job, "import_contact")["vibration"]

    def test_static_compliance_from_modes(self):
        # Equal opposite unit forces on the two outer faces. Foundations,
        # pad stack and tie carry 5, 10/3 and 10 MN/m in parallel.
        result = self.solve()
        self.assertAlmostEqual(result["mass_kg"], .0054)
        np.testing.assert_allclose(result["tie_extension_m"], [2.5e-6])
        self.assertTrue(all(result["sticking"]))
        shape = np.asarray(result["mass_normalized_modes"])
        left = shape[:, [0, 2, 4, 6], 0] @ [2, 1, 1, 2]/6
        right = shape[:, [8, 10, 12, 14], 0] @ [2, 1, 1, 2]/6
        w = 2*np.pi*np.asarray(result["frequency_Hz"])
        self.assertAlmostEqual(1e6*np.sum(((left-right)/w)**2), 1/(5+10/3+10))

    def test_separated(self):
        self.job["pairs"][0]["gap_m"] = 2e-6
        self.job["vibration"]["stage"] = 2
        result = self.solve()
        self.assertFalse(any(result["closed"]))
        self.assertLess(result["tie_extension_m"][0], 0)
        # Identical uncoupled bodies have paired frequencies.
        freq = result["frequency_Hz"]
        np.testing.assert_allclose(freq[::2], freq[1::2])
        del self.job["ties"]
        self.job.update(stages=[{}], vibration=dict(stage=0, count=48))
        np.testing.assert_allclose(freq, self.solve()["frequency_Hz"])

    def test_switching(self):
        self.job["stages"] = [{}]
        result = self.solve()
        self.assertFalse(result["linearizable"])
        self.assertEqual(result["blocked"]["zero_extension_ties"], [0])
        self.assertTrue(result["blocked"]["touch_samples"])
        self.assertNotIn("frequency_Hz", result)

    def test_slip(self):
        self.job["pairs"][0]["mu"] = .001
        self.job["stages"] = [dict(shortening_m=[5.5e-6], loads=[
            dict(face=["hot","mount"], force_N=[0,100,0])])]
        self.assertTrue(self.solve()["blocked"]["friction_limit_samples"])

    def test_heated(self):
        report = examples.solve("analysis/mount_modes")
        result = report["vibration"]
        link = report["result"]["history"][1]["structure"]["ties"][0]
        self.assertAlmostEqual(result["tie_extension_m"][0]*1e7, link["tension_N"])
        self.assertEqual(len(result["frequency_Hz"]), 6)
