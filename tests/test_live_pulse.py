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
