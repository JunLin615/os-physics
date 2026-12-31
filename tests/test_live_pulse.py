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

    def test_body_storage_both_clocks(self):
        from os_physics import import_contact

        job = examples.load("analysis/mount_drift")
        job["thermal"]["capacity_law"] = dict(
            pad=dict(reference_K=300, slope_J_m3K2=2e4, range_K=[280,350]))
        job["vibration"]["body_heat"] = True
        data = import_contact.solve(**job)
        v = data["vibration"]
        h = v["harmonic"]["responses"][0]["heat"]
        for report, rows in ((v["body_heat"], [r["heat"] for r in v["transient"][1:]]),
                             (h["body_heat"], h["history"])):
            self.assertAlmostEqual(sum(r["stored_J"] for r in report.values()),
                                   sum(r["stored_J"] for r in rows), places=13)
            for i, row in enumerate(rows, 1):
                self.assertAlmostEqual(sum(r["history"][i]["stored_J"] for r in report.values()),
                                       row["stored_J"], places=13)
        hot = v["body_heat"]["hot"]
        T = np.array([r["temperature_K"][:8] for r in v["transient"]])
        i, j = np.unravel_index(T.argmax(), T.shape)
        self.assertEqual(hot["peak_node_tag"], j+1)
        self.assertEqual(hot["peak_time_s"], v["transient"][i]["time_s"])
        self.assertEqual(hot["peak_K"], T.max())

    def test_body_analytic_heating_and_cooling(self):
        from os_physics import import_contact

        job = examples.load("analysis/mount_modes")
        del job["vibration"]
        case = import_contact.solve(**job)["case"]
        # One cm cube, 1 J/K at 300 K, 0.02 J/K². Opposite ramps
        # heat then cool the hot cube, leaving its net storage zero.
        case["thermal"]["capacity_law"] = dict(reference_K=[300], slope_J_m3K2=[2e4],
                                              range_K=[[280,350]])
        states = [dict(time_s=i, temperature_K=[t]*8+[300]*8)
                  for i, t in enumerate((300,310,300))]
        hot = import_contact.body_heat(case, states)["hot"]
        self.assertAlmostEqual(hot["stored_J"], 0.)
        self.assertAlmostEqual(hot["history"][1]["stored_J"], 11.)
        self.assertAlmostEqual(hot["history"][1]["volume_mean_K"], 310.)
        self.assertEqual(hot["peak_time_s"], 1.)
        with self.assertRaisesRegex(ValueError, "increase time_s"):
            import_contact.body_heat(case, states[::-1])

    def test_inertial_turns_between_positive_endpoint_speeds(self):
        from os_physics import import_contact

        job = examples.load("workflow/live_pulse")["inputs"]["assembly"]
        del job["vibration"]["harmonic"]
        pulse = job["vibration"]["transient"]
        # v_y = 16*(t/h-1/4)*(t/h-3/4) mm/s. A second axis
        # reaches zero at the first turn, sharing that solve.
        h = 2e-5
        pulse.update(times_s=[0, h], loads=[[], []],
                     base_m_s2=[[0, -800, -200], [0, 800, -200]])
        pulse["heat"]["inertial"] = dict(velocity_m_s=[0, .003, .001], turns=True)
        result = import_contact.solve(**job)["vibration"]
        rows = result["transient"]
        np.testing.assert_allclose([r["time_s"] for r in rows], [0, h/4, 3*h/4, h])
        for row in rows[1:]:
            t = row["time_s"]/h
            self.assertAlmostEqual(row["heat"]["base_translation_m"][1],
                                   h*.001*(3*t-8*t*t+16*t**3/3), places=18)
        pulse["stop_s"] = rows[1]["time_s"]
        checkpoint = import_contact.solve(**job)["vibration"]["checkpoint"]
        del pulse["stop_s"]
        pulse["resume"] = checkpoint
        self.assertEqual(import_contact.solve(**job)["vibration"]["transient"][1:], rows[2:])
