import unittest

import numpy as np

from os_physics import examples, import_contact, workflow


class InertialFaces(unittest.TestCase):
    def test_rocking_pulse(self):
        job = examples.load("workflow/live_pulse")
        a = job["inputs"]["assembly"]
        del a["vibration"]["harmonic"]
        p = a["vibration"]["transient"]
        origin = np.array([.002, .001, 0])
        p.update(base_rotation=dict(origin_m=origin.tolist(),
                                    alpha_rad_s2=[[0, 0, 3e10*t] for t in p["times_s"]]),
                 inertial_observations=True)
        p["heat"]["inertial"] = dict(velocity_m_s=[0, -1, 0], substeps=2)
        detector = job["steps"][-1]
        detector["case"]["source"] = "Synthetic fixed beam"
        detector["bind"] = {k: v.replace("/observations/", "/inertial_observations/")
                            for k, v in detector["bind"].items()}
        steps = workflow.solve(**job)["steps"]
        fields = steps["mount"]["fields"]
        v = fields["vibration"]
        start = fields["result"]["history"][v["stage"]]["structure"]["deformed_m"]
        for i, row in enumerate(v["transient"]):
            t = row["time_s"]
            angle = 3e10*t**3/6
            self.assertAlmostEqual(row["base_pose"]["rotation_rad"][2], angle, places=17)
            c, s = np.cos(angle), np.sin(angle)
            rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
            x = (start+np.asarray(row["relative_m"])-origin) @ rotation.T + origin-[0, t, 0]
            for name, surface in v["inertial_observations"].items():
                obs = surface["history"][i]
                rel = v["observations"][name]["history"][i]
                np.testing.assert_allclose(obs["residual_m"], rel["residual_m"], atol=1e-16)
                np.testing.assert_allclose(obs["relative"]["translation_m"],
                                           rel["relative"]["translation_m"], atol=1e-16)
                np.testing.assert_allclose(np.array(surface["points_m"])+obs["displacement_m"],
                                           x[surface["nodes"]], atol=1e-17, rtol=0)
            if i:
                beam = row["heat"]["projections"]["scan"]
                watts = [hit["target_W"] for hit in beam["hits"]]
                # Two fixed light lines: y - 0.75 x = 3 and 4 mm, z = 7 mm.
                self.assertAlmostEqual(beam["nodal_W"] @ (x[:, 1]-.75*x[:, 0]),
                                       np.dot(watts, [.003, .004]), places=13)
                self.assertAlmostEqual(beam["nodal_W"] @ x[:, 2], sum(watts)*.007, places=13)
        self.assertTrue(steps["detector"]["fields"]["exposures"][0]["detected"])
        self.assertAlmostEqual(v["pulse_heat"]["input_J"], v["pulse_heat"]["stored_J"], places=12)
        p["stop_s"] = v["transient"][9]["time_s"]
        checkpoint = import_contact.solve(**a)["vibration"]["checkpoint"]
        del p["stop_s"]
        p["resume"] = checkpoint
        tail = import_contact.solve(**a)["vibration"]
        self.assertEqual(tail["transient"][1:], v["transient"][10:])
        self.assertEqual(tail["inertial_observations"]["optic"]["history"][0]["displacement_m"],
                         v["inertial_observations"]["optic"]["history"][9]["displacement_m"])

    def test_harmonic(self):
        job = examples.load("analysis/mount_harmonic")
        job["observations"] = dict(sensor=dict(face=["hot", "joint"], datum=["cold", "mount"]))
        drive = dict(drive_Hz=[1000], mass_per_s=500, base_m_s2=[0, 0, 1],
                     base_rotation=dict(origin_m=[.002, .001, 0], alpha_rad_s2=[0, 0, 100],
                                        alpha_imag_rad_s2=[0, 50, 0]), inertial_observations=True)
        job["vibration"]["harmonic"] = drive
        data = import_contact.solve(**job)
        v = data["vibration"]
        row = v["harmonic"]["responses"][0]
        preload = data["observations"]["sensor"]["history"][v["stage"]]
        lab = row["inertial_observations"]["sensor"]
        local = row["observations"]["sensor"]
        self.assertEqual(lab["relative"], local["relative"])
        x, y, z = preload["translation_m"]
        scale = -(2*np.pi*1000)**2
        for key, accel in (("translation_real_m", [-100*(y-.001), 100*(x-.002), 1]),
                           ("translation_imag_m", [50*z, 0, -50*(x-.002)])):
            np.testing.assert_allclose(scale*(np.array(lab[key])-local[key]), accel, atol=1e-14)
        drive.pop("base_rotation")
        drive["drive_Hz"] = [0]
        with self.assertRaisesRegex(ValueError, "positive drive_Hz"):
            import_contact.solve(**job)
