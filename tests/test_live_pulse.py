import unittest

import numpy as np

from os_physics import examples
from os_physics.project import run


class LivePulse(unittest.TestCase):
    def test_dynamic_mapping_and_heat(self):
        fields = examples.solve("workflow/live_pulse")["steps"]["mount"]["fields"]
        vibration = fields["vibration"]
        summary = vibration["pulse_heat"]
        self.assertAlmostEqual(summary["input_J"], summary["absorbed_J"]["scan"]
                               + summary["friction_J"], places=15)
        self.assertAlmostEqual(summary["stored_J"], summary["input_J"], places=12)
        start = fields["result"]["history"][1]["structure"]["deformed_m"]
        angles = []
        for row in vibration["transient"][1:]:
            beam = row["heat"]["projections"]["scan"]
            moved = np.asarray(start) + row["relative_m"]
            q = np.asarray(beam["nodal_W"])
            self.assertAlmostEqual(q @ moved[:, 2], q.sum()*.007, places=13)
            self.assertAlmostEqual(q @ (moved[:, 1]-.75*moved[:, 0]),
                                   sum(h["target_W"]*y for h, y in zip(beam["hits"], [.003, .004])),
                                   places=13)
            angles.append(beam["hits"][0]["stack"]["angle_deg"])
        self.assertGreater(np.ptp(angles), 1e-6)

    def test_no_preload_rays(self):
        job = examples.load("analysis/mount_supports")
        job["vibration"]["transient"]["heat"]["retrace"] = True
        with self.assertRaisesRegex(ValueError, "illuminated"):
            run(job, "import_contact")

    def test_inertial_retrace_coupled_loss_and_restart(self):
        from os_physics import import_contact

        job = examples.load("workflow/live_pulse")["inputs"]["assembly"]
        del job["vibration"]["harmonic"]
        pulse = job["vibration"]["transient"]
        pulse["heat"].update(inertial=dict(velocity_m_s=[0,-10,0], substeps=2),
                             damping_fraction=.8, opening_substeps=16)
        pulse["base_m_s2"] = [[0, 1e7*t, 0] for t in pulse["times_s"]]
        data = import_contact.solve(**job)
        start = data["result"]["history"][1]["structure"]["deformed_m"]
        rows = data["vibration"]["transient"]
        self.assertEqual(len(rows), 21)
        ledger = data["vibration"]["pulse_heat"]
        self.assertGreater(ledger["friction_J"], ledger["opening_J"])
        self.assertGreater(ledger["opening_J"], 0)
        self.assertAlmostEqual(ledger["stored_J"], ledger["absorbed_J"]["scan"]
                               + ledger["friction_J"] + ledger["damping_J"], places=12)
        for row in rows[1:]:
            t = row["time_s"]
            shift = [0, -10*t+1e7*t**3/6, 0]
            np.testing.assert_allclose(row["heat"]["base_translation_m"], shift, atol=1e-18, rtol=0)
            xyz = np.asarray(start) + row["relative_m"] + shift
            beam = row["heat"]["projections"]["scan"]
            watts = [h["target_W"] for h in beam["hits"]]
            self.assertAlmostEqual(beam["nodal_W"] @ (xyz[:, 1]-.75*xyz[:, 0]),
                                   np.dot(watts, [.003, .004]), places=13)
        pulse["stop_s"] = rows[9]["time_s"]
        checkpoint = import_contact.solve(**job)["vibration"]["checkpoint"]
        del pulse["stop_s"]
        pulse["resume"] = checkpoint
        tail = import_contact.solve(**job)["vibration"]["transient"]
        self.assertEqual(tail[1:], rows[10:])

    def test_inertial_requires_illumination(self):
        job = examples.load("analysis/mount_supports")
        job["vibration"]["transient"]["heat"]["inertial"] = {}
        with self.assertRaisesRegex(ValueError, "inertial requires retrace"):
            run(job, "import_contact")
