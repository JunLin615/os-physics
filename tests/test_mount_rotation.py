import unittest

import numpy as np

from os_physics import examples, import_contact


def project(data, values):
    # Exact degree-two tetrahedral quadrature, twelve equal-volume cells.
    cells = np.asarray(data["case"]["structure"]["tetrahedra"])
    modes = np.asarray(data["vibration"]["mass_normalized_modes"])
    a = 1/np.sqrt(5.)
    rule = a*np.eye(4)+(1-a)/4
    phi = rule @ modes[:, cells]
    return .0054*np.einsum("mcqi,cqi->m", phi, rule @ values[cells])/(12*4)


class Rotation(unittest.TestCase):
    def test_modal_force(self):
        job = examples.load("analysis/mount_harmonic")
        rotation = dict(origin_m=[.002, .001, 0], alpha_rad_s2=[0, 0, 100],
                        alpha_imag_rad_s2=[0, 50, 0])
        job["vibration"]["harmonic"] = dict(
            mass_per_s=500, drive_Hz=[1000, 5500], base_m_s2=[0, 0, 1],
            base_rotation=rotation, accelerometers={"sensor": ["hot", "joint"]})
        data = import_contact.solve(**job)
        x, y, z = np.asarray(data["case"]["structure"]["nodes_m"]).T
        base = np.column_stack((-100*(y-.001)+50j*z, 100*(x-.002), 1-50j*(x-.002)))
        v = data["vibration"]
        omega = 2*np.pi*np.array(v["frequency_Hz"])
        for row in v["harmonic"]["responses"]:
            w = 2*np.pi*row["drive_Hz"]
            actual = np.array(row["relative_real_m"])+1j*np.array(row["relative_imag_m"])
            expected = -project(data, base)/(omega**2-w**2+500j*w)
            np.testing.assert_allclose(project(data, actual), expected, rtol=1e-8, atol=1e-20)
            self.assertLess(abs(row["mean_power_W"]["imbalance"]), 1e-15)
            face = row["accelerometers"]["sensor"]
            np.testing.assert_allclose(face["base_real_m_s2"], [-.4, .8, 1])
            np.testing.assert_allclose(face["base_imag_m_s2"], [.25, 0, -.4])
            mean = np.array([2, 1, 1, 2]) @ (base-w*w*actual)[1:8:2]/6
            np.testing.assert_allclose(face["absolute_real_m_s2"], mean.real)
            np.testing.assert_allclose(face["absolute_imag_m_s2"], mean.imag)

    def test_step_response(self):
        job = examples.load("analysis/mount_harmonic")
        del job["vibration"]["harmonic"]
        step = 1e-6
        pulse = dict(times_s=[i*step for i in range(11)], mass_per_s=0,
                     base_rotation=dict(origin_m=[0, 0, 0], alpha_rad_s2=[[0, 0, 100]]*11))
        job["vibration"]["transient"] = pulse
        data = import_contact.solve(**job)
        x, y, z = np.asarray(data["case"]["structure"]["nodes_m"]).T
        base = np.column_stack((-100*y, 100*x, 0*z))
        v = data["vibration"]
        omega = 2*np.pi*np.array(v["frequency_Hz"])
        last = v["transient"][-1]
        # Constant forcing from rest, average acceleration phase per step.
        phase = 2*np.arctan(omega*step/2)
        expected = -project(data, base)*(1-np.cos(10*phase))/omega**2
        np.testing.assert_allclose(project(data, np.array(last["relative_m"])), expected,
                                   rtol=1e-6, atol=1e-19)

    def test_thermal_pulse(self):
        job = examples.load("analysis/mount_supports")
        pulse = job["vibration"]["transient"]
        pulse["base_rotation"] = dict(origin_m=[0, 0, 0],
                                      alpha_rad_s2=[[0, 0, 1e8*t] for t in pulse["times_s"]])
        pulse["accelerometers"] = {"foot": ["cold", "mount"]}
        pulse["heat"]["damping_fraction"] = .8
        v = import_contact.solve(**job)["vibration"]
        row = next(s for s in v["transient"] if s["time_s"] == 7e-6)
        face = row["accelerometers"]["foot"]
        np.testing.assert_allclose(face["base_m_s2"], [-3.5, 14, 43.75])
        self.assertAlmostEqual(face["absolute_m_s2"][1], 14-1e5)
        self.assertGreater(v["pulse_heat"]["damping_J"], 0)

    def test_invalid(self):
        job = examples.load("analysis/mount_harmonic")
        drive = dict(drive_Hz=[0], mass_per_s=0,
                     base_rotation=dict(origin_m=[0]*3, alpha_rad_s2=[0]*3, alpha_imag_rad_s2=[1]*3))
        job["vibration"]["harmonic"] = drive
        with self.assertRaisesRegex(ValueError, "positive drive"):
            import_contact.solve(**job)
        drive.pop("base_rotation")
        drive["accelerometers"] = {"wrong": ["hot", "missing"]}
        with self.assertRaisesRegex(ValueError, "accelerometer"):
            import_contact.solve(**job)
