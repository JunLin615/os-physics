import unittest

import numpy as np

from os_physics import examples
from os_physics.project import run


class Reintegration(unittest.TestCase):
    def test_return_before_opening(self):
        job = examples.load("analysis/mount_modes")
        pulse = job["vibration"]["transient"]
        pulse.update(event_step_s=1e-7, heat=dict(friction_heat_to_faces=[.3]))
        report = run(job, "import_contact")["vibration"]
        rows = report["transient"]
        changes = report["reintegration"]["transitions"]
        self.assertEqual([e["after"] for e in changes if e["kind"] == "tie"],
                         ["slack", "taut"])
        self.assertTrue(set(pulse["times_s"]) <= {r["time_s"] for r in rows})
        for e in changes:
            a, b = e["bracket_s"]
            self.assertLessEqual(b-a, pulse["event_step_s"])
        opening = next(e for e in changes if e["after"] == "open")
        self.assertEqual(opening["before"], "slip")
        left = rows[opening["interval"]]
        self.assertGreater(left["heat"]["slip_m"][opening["index"]], 0.)
        self.assertGreater(left["heat"]["friction_J"], 0.)
        for row, obs in zip(rows, report["observations"]["optic"]["history"], strict=True):
            self.assertEqual(obs["thermal_time_s"], 3+row["time_s"])

    def test_replay_accepted_grid(self):
        job = examples.load("analysis/mount_supports")
        pulse = job["vibration"]["transient"]
        pulse.update(event_step_s=1e-7)
        pulse["heat"]["heaters"] = [
            dict(face=["cold", "mount"], times_s=[9e-6, 17e-6], increment_W=[2.])]
        adapted = run(job, "import_contact")["vibration"]
        rows = adapted["transient"]
        ledger = adapted["pulse_heat"]
        self.assertAlmostEqual(ledger["input_J"]-ledger["friction_J"], 36e-6, places=15)
        self.assertAlmostEqual(ledger["input_J"], ledger["stored_J"], places=12)
        # Replay without any rejected trials, preserving all drive knots.
        del pulse["event_step_s"]
        times = [r["time_s"] for r in rows]
        pulse["base_m_s2"] = np.array([np.interp(times, pulse["times_s"], component)
                                      for component in np.asarray(pulse["base_m_s2"]).T]).T.tolist()
        pulse["times_s"] = times
        replay = run(job, "import_contact")["vibration"]
        for a, b in zip(rows, replay["transient"], strict=True):
            self.assertEqual(a["state"], b["state"])
            np.testing.assert_allclose(a["relative_m"], b["relative_m"], atol=1e-16)
            np.testing.assert_allclose(a["temperature_K"], b["temperature_K"], rtol=1e-13)
        self.assertAlmostEqual(ledger["friction_J"], replay["pulse_heat"]["friction_J"], places=15)

    def test_bad_step(self):
        job = examples.load("analysis/mount_modes")
        job["vibration"]["transient"]["event_step_s"] = 0
        with self.assertRaisesRegex(ValueError, "event_step_s"):
            run(job, "import_contact")
