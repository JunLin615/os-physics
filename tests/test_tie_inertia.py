import unittest

import numpy as np

from os_physics import examples, import_contact


class Inertia(unittest.TestCase):
    def test_gravity_modes(self):
        job = examples.load("analysis/tie_preload")
        job["materials"]["pad"]["rho_kg_m3"] = 2700
        job.update(gravity_m_s2=[0, 0, -10], vibration=dict(stage=0, count=3))
        bare = import_contact.solve(**job)
        job["ties"][0]["mass_kg"] = .006
        loaded = import_contact.solve(**job)
        vibration = loaded["vibration"]
        self.assertAlmostEqual(vibration["mass_kg"], .0114)
        self.assertLess(vibration["frequency_Hz"][0], bare["vibration"]["frequency_Hz"][0])
        total = sum(np.array(x["foundation_force_N"]) for x in loaded["reactions"][0].values())
        np.testing.assert_allclose(total, [0, 0, .114], atol=1e-9)
        m = np.asarray(vibration["tie_nodal_mass_kg"])
        x = np.asarray(loaded["case"]["structure"]["nodes_m"])
        np.testing.assert_allclose(m @ x, .006*np.array([.01, .005, .005]))
        job["ties"][0]["mass_kg"] = -1
        with self.assertRaisesRegex(ValueError, "mass_kg"):
            import_contact.solve(**job)

    def test_pulse(self):
        job = examples.load("analysis/mount_supports")
        job["ties"][0]["mass_kg"] = .006
        pulse = job["vibration"]["transient"]
        pulse["heat"]["damping_fraction"] = .7
        v = import_contact.solve(**job)["vibration"]
        rows = v["transient"]
        heat = 0.
        for a, b in zip(rows, rows[1:]):
            velocity = .5*np.add(a["relative_velocity_m_s"], b["relative_velocity_m_s"])
            dt = b["time_s"]-a["time_s"]
            expected = dt*.7*pulse["mass_per_s"]*(v["tie_nodal_mass_kg"] @ (velocity**2).sum(axis=1))
            self.assertAlmostEqual(b["heat"]["tie_damping_J"], expected, places=17)
            heat += expected
        self.assertGreater(heat, 0.)
        self.assertAlmostEqual(v["pulse_heat"]["stored_J"], v["pulse_heat"]["input_J"], places=12)
