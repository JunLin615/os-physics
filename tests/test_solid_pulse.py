import json
import unittest
from importlib.resources import files

import numpy as np

from os_physics import mesh, solid_pulse


class Pulse(unittest.TestCase):
    def setUp(self):
        self.job = json.loads(files("os_physics.study_inputs").joinpath("solid_pulse.json").read_text())

    def test_two_mass(self):
        # Each unit tetrahedron has V=1/6. Its only free axial tip has
        # m=rho V/10=1, k=EV=1000, and base participation rho V/4=2.5.
        a, b, c = solid_pulse.solve(**self.job)["steps"]
        np.testing.assert_allclose(a["frequency_Hz"], np.sqrt([1000, 2000]) / (2 * np.pi))
        w = 8 * np.pi
        h = a["harmonic"]
        self.assertLess(h["peak_difference_m"], 1e-16)
        ref = -2.5 / (1000 - w**2 + 1j * w)
        for i in (1, 5):
            self.assertAlmostEqual(h["relative_real_m"][i][0] + 1j * h["relative_imag_m"][i][0], ref)
            self.assertAlmostEqual(h["inertial_real_m"][i][0], ref.real - 1 / w**2)
            v = -2.5 * 0.005 / (1 + 0.005 + 0.005**2 * 1000)
            self.assertAlmostEqual(a["relative_m"][i][0], 0.01 * v)
            self.assertAlmostEqual(a["velocity_m_s"][i][0], 2 * v)
        self.assertAlmostEqual(a["damping_J"], 0.02 * v**2)
        self.assertAlmostEqual(b["relative_m"][1][0], 0)
        self.assertAlmostEqual(b["velocity_m_s"][1][0], 0)
        k = 1000 - 20 * (np.mean(a["temperature_K"][:4]) - 300)
        self.assertAlmostEqual(b["switch_J"], 0.5 * ((500 - k) * (0.01 * v) ** 2 - (2 * v) ** 2))
        self.assertLess(c["frequency_Hz"][0], a["frequency_Hz"][0])
        self.assertAlmostEqual(c["inertial_m"][5][1], 0.0006)
        self.assertAlmostEqual(b["absolute_accel_m_s2"][5][1], 4.0)
        for step in (a, b, c):
            self.assertLess(abs(step["thermal_residual_J"]), 1e-11)
            self.assertLess(abs(step["mechanical_residual_J"]), 1e-15)
            self.assertAlmostEqual(sum(step["deposited_J"]), step["damping_J"])

    def test_mass_projection(self):
        seed = np.zeros((8, 3))
        seed[0, 0] = 1
        self.job["initial"] = dict(relative_m=seed * 0.0001, velocity_m_s=seed)
        a = solid_pulse.solve(**self.job)["steps"][0]
        # M_10/M_11=1/2 in a P1 tetrahedron.
        self.assertAlmostEqual(a["projection_m"][1][0], 0.00005)
        self.assertAlmostEqual(a["impulse_N_s"][1][0], 0.0)
        self.assertAlmostEqual(a["impulse_N_s"][0][0], -0.75)

    def test_restart(self):
        full = solid_pulse.solve(**self.job)
        segments = self.job.pop("segments")
        restart = None
        for i, segment in enumerate(segments):
            part = solid_pulse.solve(**self.job, segments=[segment], restart=restart)
            self.assertEqual(part["steps"], [full["steps"][i]])
            restart = json.loads(json.dumps(part["restart"]))
        self.assertEqual(restart, full["restart"])
        restart["state"]["time_s"] = 17.0
        with self.assertRaisesRegex(ValueError, "restart"):
            solid_pulse.solve(**self.job, segments=segments, restart=restart)
        self.job["structure"]["frame"] = "moved"
        with self.assertRaisesRegex(ValueError, "restart"):
            solid_pulse.solve(**self.job, segments=segments, restart=full["restart"])

    def test_thermal_expansion_and_bath(self):
        self.job["thermal"].update(initial_K=[301.0] * 8, bath_W_K=[1.0] * 8)
        self.job["structure"]["materials"][0]["alpha_per_K"] = 1e-5
        self.job["segments"] = [dict(dt_s=0.01)]
        a = solid_pulse.solve(**self.job)["steps"][0]
        self.assertGreater(a["relative_m"][1][0], 0)
        self.assertAlmostEqual(a["relative_m"][1][0], -a["relative_m"][5][0])
        self.assertGreater(a["rejected_J"], 0.0)
        self.assertLess(abs(a["thermal_residual_J"]), 1e-11)

    def test_unrestrained(self):
        self.job["structure"]["fixed"] = []
        with self.assertRaisesRegex(ValueError, "unrestrained"):
            solid_pulse.solve(**self.job)

    def test_cantilever(self):
        # Uniform square beam. Euler-Bernoulli comparison, no fitted constants.
        reference = 1.8751040687**2 / (2 * np.pi) * np.sqrt(1e6 * 0.1**2 / (12 * 1000))
        values = []
        for m in (6, 12):
            a = mesh.solve([m, 2, 2], [1.0, 0.1, 0.1], "bench")
            n = len(a["nodes_m"])
            s = {k: a[k] for k in ("nodes_m", "tetrahedra", "frame")}
            material = dict(
                E_Pa=1e6, nu=0.0, rho_kg_m3=1000.0, capacity_J_m3K=1e6, conductivity_W_mK=1.0
            )
            s.update(
                materials=[material],
                material_ids=[0] * len(a["tetrahedra"]),
                fixed=[3 * i + j for i in a["node_sets"]["x-"] for j in range(3)],
            )
            step = solid_pulse.solve(
                structure=s,
                thermal=dict(initial_K=[300] * n, reference_K=300),
                segments=[dict(dt_s=0.01)],
            )["steps"][0]
            values.append(step["frequency_Hz"][0])
        self.assertLess(abs(values[1] - reference), abs(values[0] - reference))

    def test_tagged_equilibrium(self):
        from os_physics import examples, import_contact

        j = examples.load("analysis/mount_heating")
        j["ties"][0].update(mass_kg=0.001, capacity_J_K=0.05)
        law = dict(K=[250.0, 350.0], values=[1.5e9, 0.5e9])
        j["vibration"] = dict(stage=1, count=4, storage=dict(E_Pa={"pad": law}))
        mount = import_contact.solve(**j)
        job = solid_pulse.from_mount(mount, 1)
        job["structure"]["materials"][0].update(E_Pa=law, viscous_s=1e-7)
        job["segments"] = [dict(dt_s=1e-6, base_m_s2=[0.0, 0.0, 100.0]), dict(dt_s=1e-6)]
        a, b = solid_pulse.solve(**job)["steps"]
        np.testing.assert_allclose(
            a["frequency_Hz"][:4], mount["vibration"]["frequency_Hz"], rtol=1e-10
        )
        row = mount["result"]["history"][1]
        for step in (a, b):
            self.assertTrue(step["branch"]["within"])
            np.testing.assert_allclose(
                step["total_relative_m"],
                np.array(row["structure"]["displacement_m"]) + step["relative_m"],
            )
            self.assertGreater(step["damping_J"], 0.0)
            self.assertLess(abs(step["mechanical_residual_J"]), 1e-18)
            self.assertLess(abs(step["thermal_residual_J"]), 1e-11)
        # A large imposed shift invalidates the fixed branch even if the
        # subsequent vibration were to bring the bearing back in contact.
        job["initial"] = dict(relative_m=[[0.0001, 0, 0]] * 8 + [[0, 0, 0]] * 8)
        self.assertFalse(solid_pulse.solve(**job)["steps"][0]["entry_branch"]["within"])
        job["segments"][0]["fixed"] = []
        with self.assertRaisesRegex(ValueError, "release"):
            solid_pulse.solve(**job)

    def test_sparse_switch(self):
        self.job.pop("harmonic")
        reference = solid_pulse.solve(**self.job)
        full = solid_pulse.solve(**self.job, sparse_modes=0)
        restart = None
        for a, b, load in zip(reference["steps"], full["steps"], self.job["segments"]):
            self.assertEqual(b["frequency_Hz"], [])
            for name in ("switch_J", "relative_m", "velocity_m_s", "temperature_K",
                         "mechanical_residual_J", "damping_J", "support_N"):
                np.testing.assert_allclose(a[name], b[name], atol=1e-14)
            one = solid_pulse.solve(**dict(self.job, segments=[load]), restart=restart, sparse_modes=0)
            self.assertEqual(one["steps"], [b])
            restart = one["restart"]
        self.assertEqual(restart, full["restart"])
        with self.assertRaisesRegex(ValueError, "restart"):
            solid_pulse.solve(**self.job, restart=restart)
        self.job["structure"]["fixed"] = []
        with self.assertRaisesRegex(ValueError, "unrestrained"):
            solid_pulse.solve(**self.job, sparse_modes=0)

    def test_sparse_mount(self):
        from os_physics import examples, import_contact

        j = examples.load("analysis/mount_heating")
        j["vibration"] = dict(stage=1, count=2)
        job = solid_pulse.from_mount(import_contact.solve(**j), 1)
        job["segments"] = [dict(dt_s=1e-6, base_m_s2=[0, 0, 100])]
        job["harmonic"] = dict(frequency_Hz=1000, base_m_s2=[0, 0, 100], modes=4)
        ref = solid_pulse.solve(**job)["steps"][0]
        b = solid_pulse.solve(**job, sparse_modes=4)["steps"][0]
        self.assertLess(max(b["mode_residual"]), 1e-10)
        self.assertLess(b["harmonic_residual_N"], 1e-12)
        np.testing.assert_allclose(b["frequency_Hz"], ref["frequency_Hz"][:4], rtol=1e-10)
        for key in ("relative_real_m", "modal_real_m"):
            np.testing.assert_allclose(b["harmonic"][key], ref["harmonic"][key], atol=1e-18)
        self.assertEqual(b["branch"], ref["branch"])
        with self.assertRaisesRegex(ValueError, "positive sparse_modes"):
            solid_pulse.solve(**job, sparse_modes=0)

    def test_unloaded_face(self):
        tag = ["a", "face"]
        self.job["readout"] = dict(surfaces=[[tag, [[0, 1, 2]]]],
                                   observations={"spot": dict(face=tag, datum=tag)})
        pulse = solid_pulse.solve(**self.job)
        self.assertIsNone(pulse["invalid_since_s"])
        rows = pulse["inertial_observations"]["spot"]["history"]
        for row, step in zip(rows[1:], pulse["steps"]):
            self.assertEqual(row["displacement_m"], step["inertial_m"][:3])
            self.assertIsNone(step["invalid_since_s"])

    def stopping(self):
        job = self.job
        mat = job["structure"]["materials"][0]
        mat.update(E_Pa=6000., viscous_s=0., conductivity_W_mK=0.)
        job.pop("harmonic")
        job.update(links=[], stops=[dict(nodes=[1], axis=[1, 0, 0], gap_m=.001,
                                        stiffness_N_m=2000.)], equilibrium=True)
        force = np.zeros((8, 3))
        force[1, 0] = 3.
        job["segments"] = [dict(dt_s=.04, loads_N=force.tolist())]
        return job

    def test_event_restart(self):
        job = self.stopping()
        segment, = job.pop("segments")
        job["sparse_modes"] = 0
        split = solid_pulse.to_event(segment=segment, tolerance_s=1e-10, **job)
        # Exact midpoint threshold: x=F t²/(2m + k t²/2) reaches g.
        a, b = split["bracket_s"]
        self.assertLessEqual(a, np.sqrt(.002/2.5))
        self.assertGreaterEqual(b, np.sqrt(.002/2.5))
        r = split["result"]
        self.assertEqual(r["steps"][0]["stops"]["changed"], [0])
        rest = solid_pulse.solve(**job, restart=r["restart"], segments=[split["remaining"]])
        double = solid_pulse.solve(**job, segments=[dict(segment, dt_s=b), split["remaining"]])
        self.assertEqual(double["restart"], rest["restart"])
        end = rest["steps"][0]
        self.assertAlmostEqual(end["equilibrium"]["relative_m"][1][0], 5/3000)
        self.assertAlmostEqual(end["equilibrium"]["stops"]["force_N"][0], 4/3)
        self.assertLess(abs(end["mechanical_residual_J"]), 1e-14)

    def test_contact_exchange(self):
        job = self.stopping()
        job["stops"][0].update(nodes=[1, 5], conductance_W_K=10.)
        job["thermal"]["initial_K"][1] = 304.
        step = solid_pulse.solve(**job)["steps"][0]
        f, = step["stops"]["closed_fraction"]
        self.assertTrue(0 < f < 1)
        # Two 1 J/K cells coupled for fraction f, backward Euler.
        heat = .4*f*4/(1+.8*f)
        self.assertAlmostEqual(step["stops"]["transferred_J"][0], heat)
        self.assertAlmostEqual(step["temperature_K"][5], 300+heat)
        self.assertLess(abs(step["mechanical_residual_J"]), 1e-12)
        self.assertLess(abs(step["thermal_residual_J"]), 1e-12)
        self.assertAlmostEqual(step["equilibrium"]["stops"]["force_N"][0], .8)
        dense = step["relative_m"]
        sparse = solid_pulse.solve(**job, sparse_modes=1)["steps"][0]
        np.testing.assert_allclose(dense, sparse["relative_m"], atol=1e-14)

    def test_thermal_equilibrium(self):
        job = self.stopping()
        job["structure"]["materials"][0]["alpha_per_K"] = .001
        job["segments"] = [dict(dt_s=1., power_W=[2.]*8)]
        step = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(step["stops"]["force_N"], [0.])
        self.assertAlmostEqual(step["equilibrium"]["relative_m"][1][0], .004/3)
        self.assertAlmostEqual(step["equilibrium"]["stops"]["force_N"][0], 2/3)
