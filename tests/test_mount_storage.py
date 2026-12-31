import unittest

import numpy as np

from os_physics import examples, import_contact, posts


class Storage(unittest.TestCase):
    def test_heat_refresh_and_incremental_stress(self):
        j = examples.load("analysis/mount_heating")
        v = j["vibration"]
        v["storage"] = dict(E_Pa={"pad":dict(K=[250,350], values=[1.5e9,.5e9])},
                            foundation_scale=[dict(K=[250,350], values=[2.,1.]), 1.])
        v["harmonic"]["drive_Hz"] = [5000]
        v["harmonic"]["heat"]["rebalance"] = True
        data = import_contact.solve(**j)
        response = data["vibration"]["harmonic"]["responses"][0]
        steps = response["heat"]["history"]
        self.assertEqual(len(steps), 2)
        self.assertGreater(steps[0]["response"]["frequency_Hz"][0], steps[1]["response"]["frequency_Hz"][0])
        s = data["case"]["structure"]
        ids = s["tetrahedra"][0]
        x = np.array(s["nodes_m"])[ids]
        for step, previous in zip(steps, [data["result"]["history"][1], steps[0]], strict=True):
            z = step["response"]
            E = 4e9-1e7*np.mean(np.array(previous["temperature_K"])[ids])
            self.assertAlmostEqual(E, z["storage"]["cell_E_Pa"][0], places=5)
            # nu=0: normal stress = E times the corresponding normal strain.
            for phase in ("real", "imag"):
                u = np.array(z[f"relative_{phase}_m"])[ids]
                grad = np.linalg.solve(x[1:]-x[0], u[1:]-u[0])
                np.testing.assert_allclose(z["stress"][f"stress_{phase}_Pa"][0][:3],
                                           E*np.diag(grad), atol=1e-10)
            self.assertLess(abs(z["mean_power_W"]["imbalance"]), 1e-15)

    def test_joint(self):
        j = posts.example(.001)["assembly"]
        j["vibration"] = dict(stage=9, count=5)
        original = import_contact.solve(**j)
        j["vibration"]["storage"] = dict(joint_scale=[.5,.5])
        modified = import_contact.solve(**j)
        self.assertEqual(original["result"], modified["result"])
        self.assertLess(modified["vibration"]["frequency_Hz"][0], original["vibration"]["frequency_Hz"][0])

    def test_frozen(self):
        j = examples.load("analysis/mount_supports")
        v = j["vibration"]
        v["storage"] = dict(E_Pa={"pad":1.e9})
        with self.assertRaisesRegex(ValueError, "frozen"):
            import_contact.solve(**j)
        del v["transient"]["heat"]
        pulse = import_contact.solve(**j)["vibration"]["transient"]
        del v["storage"]
        self.assertEqual(pulse, import_contact.solve(**j)["vibration"]["transient"])
