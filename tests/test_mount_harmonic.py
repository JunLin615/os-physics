import unittest

import numpy as np

from os_physics import examples, import_contact


def phasor(row, field, unit):
    return np.array(row[f"{field}_real_{unit}"])+1j*np.array(row[f"{field}_imag_{unit}"])


class MountHarmonic(unittest.TestCase):
    def test_two_driven_supports(self):
        data = examples.solve("analysis/mount_harmonic")
        harmonic = data["vibration"]["harmonic"]
        cells = np.asarray(data["case"]["structure"]["tetrahedra"])
        for row in harmonic["responses"]:
            self.assertEqual(row["branch"], "within")
            w = 2*np.pi*row["drive_Hz"]
            # Known relative support velocity with a quarter-cycle phase offset.
            v = 1j*w*(1-1j)*1e-8
            np.testing.assert_allclose(phasor(row, "dashpot_force_on_a", "N")[0], -10*v)
            self.assertAlmostEqual(row["dashpot_loss_W"][0], 5*abs(v)**2, places=17)
            self.assertLess(abs(row["mean_power_W"]["imbalance"]), 1e-16)
            self.assertLess(row["max_free_residual_N"], 1e-12)
            inertia = .0054*phasor(row, "absolute_accel", "m_s2")[cells].mean(axis=(0, 1))
            forces = sum(phasor(row, field, "N") for field in ("reaction", "foundation", "drag"))
            forces += harmonic["loads_N"]+1j*np.array(harmonic["loads_imag_N"])
            np.testing.assert_allclose(forces.sum(axis=0), inertia, atol=1e-13)

    def test_driving_point_feedback(self):
        job = examples.load("analysis/tie_preload")
        job["materials"]["pad"]["rho_kg_m3"] = 2700
        device = dict(a=["hot", "mount"], b=["cold", "mount"], axis=[0, 1, 0],
                      damping_N_s_m=50)
        loads = [dict(face=device["a"], force_N=[0, .1, 0]),
                 dict(face=device["b"], force_N=[0, -.1, 0])]
        drive = dict(drive_Hz=[0, 7400, 15000], mass_per_s=0, loads=loads)
        job["vibration"] = dict(stage=0, count=6, harmonic=drive)
        plain = import_contact.solve(**job)["vibration"]
        drive["dashpots"] = [device]
        damped = import_contact.solve(**job)["vibration"]
        for a, b in zip(plain["harmonic"]["responses"], damped["harmonic"]["responses"], strict=True):
            # Scalar feedback through the undamped receptance. A single device
            # changes the entire field by the same complex ratio for this load.
            u = phasor(a, "relative", "m")
            du = np.array([2, 1, 1, 2]) @ (u[:8:2, 1]-u[8::2, 1])/6
            gain = 1/(1+2j*np.pi*a["drive_Hz"]*50*du/.1)
            np.testing.assert_allclose(phasor(b, "relative", "m"), gain*u, atol=1e-18)
        # At a coupled simple pole the damper carries the entire applied load.
        drive["drive_Hz"] = [plain["frequency_Hz"][3]]
        row = import_contact.solve(**job)["vibration"]["harmonic"]["responses"][0]
        np.testing.assert_allclose(phasor(row, "dashpot_force_on_a", "N"), [-.1], atol=1e-12)
        del drive["dashpots"]
        with self.assertRaisesRegex(ValueError, "resonance"):
            import_contact.solve(**job)

    def test_invalid(self):
        job = examples.load("analysis/mount_harmonic")
        drive = job["vibration"]["harmonic"]
        drive["drive_Hz"] = [0]
        with self.assertRaisesRegex(ValueError, "positive drive"):
            import_contact.solve(**job)
        drive["drive_Hz"] = [500]
        drive["dashpots"][0]["heat_fractions"] = [.5, .5]
        with self.assertRaisesRegex(ValueError, "pulse heat"):
            import_contact.solve(**job)
        del drive["dashpots"]
        drive["moves"][0]["translation_m"] = [1, 0, 0]
        with self.assertRaisesRegex(ValueError, "fixed axes"):
            import_contact.solve(**job)
