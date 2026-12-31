import unittest

import numpy as np

from os_physics import examples
from os_physics.project import run


class DrivenMount(unittest.TestCase):
    def test_clocks_and_balance(self):
        job = examples.load("analysis/mount_supports")
        del job["vibration"]["transient"]["heat"]
        data = run(job, "import_contact")
        report = data["vibration"]
        rows = report["transient"]
        cells = np.asarray(data["case"]["structure"]["tetrahedra"])
        np.testing.assert_allclose([r["time_s"]*1e6 for r in rows],
                                   [0, 4, 5, 6, 7, 8, 11, 12, 16, 20])
        trace = report["observations"]["optic"]["history"]
        self.assertFalse(report["geometric_stiffness"])
        for row, obs in zip(rows, trace, strict=True):
            self.assertEqual(obs["thermal_time_s"], 3.)
            self.assertEqual(obs["time_s"], row["time_s"])
            t = row["time_s"]*1e6
            acc = np.asarray(row["absolute_accel_m_s2"])
            np.testing.assert_allclose(acc[:8:2, 1], 1e5*max(0, 1-t/6), atol=1e-7)
            np.testing.assert_allclose(acc[8::2, 1], -1e5*max(0, min((t-5)/2, (11-t)/4)), atol=1e-7)
            inertia = .0054*acc[cells].mean(axis=(0, 1))
            force = sum(np.sum(row[k], axis=0) for k in
                        ("loads_N", "reaction_N", "foundation_N", "drag_N"))
            np.testing.assert_allclose(inertia, force, atol=1e-9)
        self.assertAlmostEqual(rows[-1]["relative_velocity_m_s"][0][1], .3)
        self.assertAlmostEqual(rows[-1]["relative_velocity_m_s"][8][1], -.3)

    def test_invalid(self):
        job = examples.load("analysis/mount_supports")
        supports = job["vibration"]["transient"]["supports"]
        supports[1]["face"] = supports[0]["face"]
        with self.assertRaisesRegex(ValueError, "disjoint"):
            run(job, "import_contact")
