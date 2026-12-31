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

    def test_temperature_and_heat_partition(self):
        data = examples.solve("analysis/mount_heating")
        for row in data["vibration"]["harmonic"]["responses"]:
            self.assertEqual(row["heat"]["status"], "complete")
            first, second = row["heat"]["history"]
            for previous, step in [(data["result"]["history"][1], first), (first, second)]:
                response = step["response"]
                self.assertAlmostEqual(response["mass_per_s"], 4*np.mean(previous["temperature_K"])-700)
                p = response["mean_power_W"]
                self.assertAlmostEqual(p["imbalance"], 0., places=16)
                self.assertAlmostEqual(step["mass_heat_W"], p["mass_loss"]*.8, places=17)
                heating = .6*p["support_0_loss"] + .7*p["dashpot_loss"] + p["contact_loss"]
                self.assertAlmostEqual(step["device_heat_W"], heating, places=17)
                self.assertAlmostEqual(step["deposited_J"], sum(step["nodal_W"])*.1, places=17)
                self.assertLess(abs(step["imbalance_J"]), 1e-11)
                self.assertGreater(p["contact_loss"], 0.)
                self.assertGreaterEqual(min(step["nodal_W"]), 0.)

    def test_stops_on_release_and_rejects_extrapolation(self):
        job = examples.load("analysis/mount_heating")
        h = job["vibration"]["harmonic"]
        h["contact_N_s_m3"] = [dict(K=[200, 400], values=[1e16, 1e16])]
        h["moves"][0]["translation_m"][1] = .001
        heat = import_contact.solve(**job)["vibration"]["harmonic"]["responses"][0]["heat"]
        self.assertEqual(heat["status"], "switch")
        self.assertEqual(heat["history"], [])
        h["mass_per_s"]["K"] = [100, 200]
        with self.assertRaisesRegex(ValueError, "extrapolation"):
            import_contact.solve(**job)

    def test_rebalance_matches_explicit_thermal_stages(self):
        from os_physics import surface_contact
        job = examples.load("analysis/mount_heating")
        job["ties"][0].update(core_initial_K=305., capacity_J_K=.5, conductance_W_K=.3)
        job["vibration"]["geometric_stiffness"] = True
        h = job["vibration"]["harmonic"]
        h.update(drive_Hz=[5000])
        h["heat"]["rebalance"] = True
        data = import_contact.solve(**job)
        history = data["vibration"]["harmonic"]["responses"][0]["heat"]["history"]
        self.assertEqual(len(history), 2)
        drive = data["vibration"]["harmonic"]["responses"][0]
        self.assertEqual(history[0]["response"]["observations"], drive["observations"])
        for face in drive["heat"]["observations"].values():
            self.assertEqual([row["time_s"] for row in face["history"]], [3.1, 3.2])
        # Replay from the original start using the deposited power as an
        # external load. No static restart or harmonic solver in this path.
        case = data["case"]
        held = case["steps"][1]
        extra = np.array(held["extra_power_W"])
        steps = case["steps"][:2] + [
            dict(held, extra_power_W=(extra+f["nodal_W"]).tolist()) for f in history]
        replay = surface_contact.solve(
            case["structure"], case["patches"], steps,
            thermal=dict(case["thermal"], times_s=[0, 1, 3, 3.1, 3.2]),
            ties=case["ties"], foundations=case["foundations"])["history"]
        for previous, step, expected in zip(replay[1:3], history, replay[2:], strict=True):
            end = step["equilibrium"]
            self.assertAlmostEqual(step["response"]["mass_per_s"], 4*np.mean(previous["temperature_K"])-700)
            np.testing.assert_allclose(step["response"]["stress"]["preload_Pa"],
                                       np.asarray(previous["structure"]["stress_Pa"])[[0, 6]])
            self.assertAlmostEqual(end["time_s"], expected["time_s"])
            self.assertAlmostEqual(end["tie_cores"][0]["core_K"], expected["tie_cores"][0]["core_K"])
            for key in ("temperature_K", "pressure_Pa", "anchor_m", "conductance_W_K"):
                np.testing.assert_allclose(end[key], expected[key], atol=1e-12)
            self.assertFalse(np.allclose(previous["conductance_W_K"], end["conductance_W_K"]))
            self.assertLess(abs(step["imbalance_J"]), 1e-11)

    def test_drift_to_friction_limit(self):
        job = examples.load("analysis/mount_heating")
        job["pairs"][0]["mu"] = .03
        h = job["vibration"]["harmonic"]
        h["drive_Hz"] = [5000]
        h["heat"].update(rebalance=True, times_s=[0, 30, 60])
        heat = import_contact.solve(**job)["vibration"]["harmonic"]["responses"][0]["heat"]
        self.assertEqual(heat["status"], "blocked")
        self.assertEqual(len(heat["history"]), 1)
        self.assertIn("slip", heat["history"][0]["equilibrium"]["state"])
        self.assertTrue(heat["blocked"]["blocked"]["friction_limit_samples"])

    def test_slow_slip_heat(self):
        job = examples.load("analysis/mount_drift")
        del job["vibration"]["transient"]
        job["pairs"][0]["mu"] = .03
        h = job["vibration"]["harmonic"]["heat"]
        h.update(times_s=[0, 30, 60], friction_heat_to_faces=[.3])
        data = import_contact.solve(**job)
        heat = data["vibration"]["harmonic"]["responses"][0]["heat"]
        self.assertEqual(heat["status"], "blocked")
        step, = heat["history"]
        start = data["result"]["history"][1]
        end = step["equilibrium"]
        ds = np.linalg.norm(np.array(end["anchor_m"])-start["anchor_m"], axis=1)
        loss = .03*np.dot(data["result"]["weight_m2"], ds*end["pressure_Pa"])
        self.assertGreater(loss, 1e-8)
        self.assertAlmostEqual(step["friction_J"], loss, places=18)
        self.assertAlmostEqual(sum(step["friction_nodal_J"][:8]), .3*loss, places=18)
        self.assertAlmostEqual(sum(step["friction_nodal_J"][8:]), .7*loss, places=18)
        self.assertEqual(step["friction_external_J"], 0)
        self.assertAlmostEqual(step["stored_J"], 30+step["deposited_J"]+loss, places=11)
        h["rebalance"] = False
        with self.assertRaisesRegex(ValueError, "requires rebalance"):
            import_contact.solve(**job)

    def test_retraced_slow_beam(self):
        job = examples.load("analysis/mount_drift")
        del job["vibration"]["transient"]
        scan = examples.load("workflow/absorbing_scan")["inputs"]["assembly"]
        job.update(frame=scan["frame"], beams=scan["beams"], retrace=scan["retrace"])
        h = job["vibration"]["harmonic"]["heat"]
        h.update(retrace=True, friction_heat_to_faces=[.3])
        data = import_contact.solve(**job)
        heat = data["vibration"]["harmonic"]["responses"][0]["heat"]
        self.assertEqual(heat["status"], "complete")
        previous = data["case"]["metadata"]["beams"]["scan"]["absorbed_W"][1]
        for step in heat["history"]:
            tracking = step["retrace"]
            beam = tracking["projections"]["scan"]
            self.assertGreater(tracking["maximum_l1_W"][0], 1e-3)
            self.assertLessEqual(beam["residual_W"], 1e-11)
            # Fixed oblique rays, local absorption and spatial moments on the
            # deformed mesh. The original 1 W heater is still present.
            q = np.array(beam["applied_W"])
            self.assertGreater(q.sum(), previous)
            previous = q.sum()
            xyz = np.array(step["equilibrium"]["structure"]["deformed_m"])
            watts = [h["reference_W"]*(1+.02*(h["temperature_K"]-300)) for h in beam["hits"]]
            self.assertAlmostEqual(q.sum(), sum(watts), places=10)
            self.assertAlmostEqual(q @ xyz[:, 2], .007*q.sum(), places=13)
            self.assertAlmostEqual(q @ (xyz[:, 1]-.75*xyz[:, 0]), np.dot(watts, [.003, .004]), places=13)
            self.assertAlmostEqual(beam["absorbed_J"], .1*q.sum(), places=14)
            self.assertAlmostEqual(step["stored_J"], .1+beam["absorbed_J"]+step["deposited_J"]
                                   +step["friction_J"], places=11)

    def test_cycle_illumination(self):
        job = examples.load("analysis/mount_drift")
        del job["vibration"]["transient"]
        scan = examples.load("workflow/absorbing_scan")["inputs"]["assembly"]
        job.update(frame=scan["frame"], beams=scan["beams"], retrace=scan["retrace"])
        job["beams"]["scan"]["placement"]["translation_m"][1] = .005
        drive = job["vibration"]["harmonic"]
        drive.update(drive_Hz=[5], base_m_s2=[0, 0, 0], base_imag_m_s2=[0, 2, 0])
        for frame in ("base", "inertial"):
            drive["heat"].update(retrace=True, cycle_frame=frame, cycle_samples=8, times_s=[0, .2])
            result = import_contact.solve(**job)
            step, = result["vibration"]["harmonic"]["responses"][0]["heat"]["history"]
            beam = step["retrace"]["projections"]["scan"]
            phases = beam["phases"]
            self.assertEqual(len(phases), 8)
            self.assertEqual(len({p["hits"][1]["triangle"] for p in phases}),
                             1 if frame == "base" else 2)
            np.testing.assert_allclose(np.mean([p["nodal_W"] for p in phases], axis=0),
                                       beam["applied_W"], atol=1e-11, rtol=0)
            self.assertAlmostEqual(step["stored_J"], .2+beam["absorbed_J"]+step["deposited_J"], places=11)
            # Reconstruct absolute translation from prescribed base motion and
            # relative response. The projected moment must stay on the two rays.
            u = phasor(step["response"], "relative", "m")
            if frame == "inertial":
                u[:, 1] -= 2j/(10*np.pi)**2
            for j, phase in enumerate(phases):
                xyz = np.array(step["equilibrium"]["structure"]["deformed_m"])
                xyz += (u*np.exp(2j*np.pi*j/8)).real
                q = np.array(phase["nodal_W"])
                watts = [h["target_W"] for h in phase["hits"]]
                self.assertAlmostEqual(q @ (xyz[:, 1]-.75*xyz[:, 0]), np.dot(watts, [.005, .006]), places=14)
        drive["heat"]["cycle_samples"] = 2
        with self.assertRaisesRegex(ValueError, "cycle_samples"):
            import_contact.solve(**job)

    def test_opening_heat_before_release(self):
        from os_physics._mount_heat import _opening_path

        job = examples.load("analysis/mount_drift")
        del job["vibration"]["transient"]
        job["ties"][0]["alpha_per_K"] = 4e-5
        job["materials"]["pad"]["alpha_per_K"] = -2e-5
        h = job["vibration"]["harmonic"]["heat"]
        h.update(times_s=[0, 10, 20], slip_rule="release", friction_heat_to_faces=[.3])
        data = import_contact.solve(**job)
        first, second = data["vibration"]["harmonic"]["responses"][0]["heat"]["history"]
        start = data["result"]["history"][1]
        end = first["equilibrium"]
        self.assertEqual(set(start["state"]), {"stick"})
        self.assertEqual(set(end["state"]), {"open"})
        # Independent discrete pulse return on shrinking Coulomb disks.
        law = (None, None, None, None, np.array(end["anchor_m"]), np.array(end["effective_gap_m"]))
        area = np.asarray(data["result"]["weight_m2"])
        params = np.tile([[1e11], [1e10], [.3]], (1, len(area)))
        _, distance, work = _opening_path(start, law, np.array(start["anchor_m"]), area, params, 4096)
        np.testing.assert_allclose(end["slip_m"], distance, rtol=.001)
        np.testing.assert_allclose(end["slip_work_J"], work, rtol=.001)
        loss = first["opening_J"]
        self.assertGreater(loss, 3e-8)
        self.assertEqual(first["friction_J"], loss)
        self.assertAlmostEqual(sum(first["friction_nodal_J"][:8]), .3*loss, places=18)
        self.assertAlmostEqual(first["stored_J"], 10+first["deposited_J"]+loss, places=11)
        self.assertEqual(second["opening_J"], 0)
        self.assertAlmostEqual(second["equilibrium"]["resultants"][0]["cumulative_slip_work_J"],
                               start["resultants"][0]["cumulative_slip_work_J"]+loss, places=18)
