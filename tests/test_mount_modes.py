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

    def test_force_response(self):
        # Equal outward 5 N forces in stage 1. At DC the increment on the
        # loaded branch must match the difference between static solutions.
        drive = dict(drive_Hz=[0], mass_per_s=0, loads=self.job["stages"][1]["loads"])
        self.job["vibration"].update(count=6, harmonic=drive)
        data = run(self.job, "import_contact")
        dc = data["vibration"]["harmonic"]["responses"][0]
        self.assertEqual(dc["branch"], "within")
        a, b = [h["structure"] for h in data["result"]["history"][:2]]
        np.testing.assert_allclose(dc["relative_real_m"],
            np.subtract(b["displacement_m"], a["displacement_m"]), atol=1e-17)
        self.assertAlmostEqual(dc["tie_tension_real_N"][0], 5*10/(5+10+10/3))
        drive["loads"][0]["force_N"][0] = -500
        self.assertEqual(self.solve()["harmonic"]["responses"][0]["branch"], "switch")

    def test_support_balance(self):
        self.job["bodies"]["hot"]["fixed_axes"]["mount"] = [0, 1, 2]
        drive = dict(drive_Hz=[4100], mass_per_s=400, base_m_s2=[1,2,3],
                     base_imag_m_s2=[0,-1,0])
        self.job["vibration"].update(count=6, harmonic=drive)
        data = run(self.job, "import_contact")
        row = data["vibration"]["harmonic"]["responses"][0]
        self.assertEqual(row["branch"], "within")
        tets = np.asarray(data["case"]["structure"]["tetrahedra"])
        for part in ("real","imag"):
            total = sum(np.sum(row[f"{field}_{part}_N"], axis=0)
                        for field in ("reaction","foundation","drag"))
            acceleration = np.asarray(row[f"absolute_accel_{part}_m_s2"])
            np.testing.assert_allclose(total, .0054*acceleration[tets].mean(axis=(0,1)),
                                       atol=1e-13)

    def test_invalid_response(self):
        self.job["vibration"]["harmonic"] = dict(drive_Hz=[50], mass_per_s=-1)
        with self.assertRaisesRegex(ValueError, "mass_per_s"):
            self.solve()

    def test_transient_first_step(self):
        dt = 1e-6
        self.job["vibration"]["transient"] = dict(times_s=[0, dt], mass_per_s=0,
            loads=[[], self.job["stages"][1]["loads"]])
        report = self.solve()
        first = report["transient"][1]
        self.assertFalse(first["changed_samples"])
        # For a ramp starting at zero, Newmark's first modal displacement
        # is q = f_end / (omega^2 + 4/dt^2).
        phi = np.asarray(report["mass_normalized_modes"]).reshape(48, 48)
        omega = 2*np.pi*np.asarray(report["frequency_Hz"])
        expected = phi.T @ ((phi @ np.ravel(first["loads_N"]))/(omega**2+4/dt**2))
        np.testing.assert_allclose(np.ravel(first["relative_m"]), expected, atol=1e-19)

    def test_transient_switches(self):
        data = examples.solve("analysis/mount_modes")
        rows = data["vibration"]["transient"]
        self.assertTrue(any("open" in r["state"] for r in rows))
        self.assertEqual([r["tie_tension_N"][0] > 0 for r in rows if r["changed_ties"]],
                         [False, True])
        cells = np.asarray(data["case"]["structure"]["tetrahedra"])
        for row in rows:
            inertia = .0054*np.asarray(row["absolute_accel_m_s2"])[cells].mean(axis=(0,1))
            total = sum(np.sum(row[k], axis=0) for k in
                        ("loads_N", "reaction_N", "foundation_N", "drag_N"))
            np.testing.assert_allclose(inertia, total, atol=1e-10)

    def test_transient_at_switch(self):
        self.job["stages"] = [{}]
        self.job["vibration"] = dict(stage=0, transient=dict(times_s=[0, 1e-6],
            mass_per_s=0, base_m_s2=[[0,0,0],[1,0,0]]))
        report = self.solve()
        self.assertFalse(report["linearizable"])
        self.assertLess(report["transient"][1]["max_free_residual_N"], 1e-8)
