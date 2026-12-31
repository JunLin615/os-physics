import json
import unittest

import numpy as np

from os_physics import examples, import_contact, solid_pulse


def blocks(axis, force):
    job = examples.load("analysis/solid_pulse")
    s = job["structure"]
    s["nodes_m"][4:] = [[0,0,0],[1,0,0],[0,1,0],[0,0,-1]]
    s["materials"][0].update(E_Pa=6000., viscous_s=0., conductivity_W_mK=0.)
    s["fixed"] = [j for j in range(24) if j != 3+axis]
    pair = dict(faces=[[0,1,2]], other=[[4,5,6]], kn_Pa_m=12000., kt_Pa_m=6000.,
                mu=.1, preload_Pa=120., slope_W_KN=.5)
    p = dict(patches=[pair], foundations=[], joints=[], ties=[], shortening_m=[],
             displacement_m=[[0.]*3]*8, stress_Pa=[[0.]*6]*2,
             pressure_Pa=[120.]*3, effective_gap_m=[-.01]*3, shear_Pa=[[0.]*3]*3)
    loads = np.zeros((8, 3))
    loads[1, axis] = force
    return dict(structure=s, preload=p, stops="preload_faces", thermal=job["thermal"],
                segments=[dict(dt_s=.04, loads_N=loads.tolist())])


class SurfacePulse(unittest.TestCase):
    def test_normal_impulse_and_heat(self):
        # 1 kg with 500 N/m shear stiffness and a 2000 N/m normal contact.
        job = blocks(2, -4.)
        job["thermal"]["initial_K"][1] = 304.
        step = solid_pulse.solve(**job)["steps"][0]
        face = step["stops"]
        x = 4*.04**2/(2+2500*.04**2/2)
        self.assertAlmostEqual(step["relative_m"][1][2], -x)
        self.assertAlmostEqual(face["pressure_Pa"][1], 120+12000*x)
        impulse = .04*(20+1000*x)
        self.assertAlmostEqual(face["normal_impulse_N_s"][1], impulse)
        self.assertAlmostEqual(face["normal_work_J"][1], -impulse*x/.04)
        # 1 J/K each, integrated conductance = 0.5 times normal impulse.
        heat = 2*impulse/(1+impulse)
        self.assertAlmostEqual(step["temperature_K"][5], 300+heat)
        self.assertAlmostEqual(face["transferred_J"][1], heat)

    def test_slide(self):
        # 1 kg, 1000 N/m bulk, friction plateau 2 N after 2 mm.
        job = blocks(0, 10.)
        step = solid_pulse.solve(**job)["steps"][0]
        x = 8*.04**2/(2+1000*.04**2/2)
        self.assertAlmostEqual(step["relative_m"][1][0], x)
        self.assertAlmostEqual(step["slip_J"], 2*(x-.002))
        self.assertAlmostEqual(step["shear_discretization_J"], .002)
        self.assertAlmostEqual(step["deposited_J"][5], x-.002)
        self.assertAlmostEqual(step["stops"]["shear_impulse_N_s"][1][0], -.08)
        self.assertLess(abs(step["mechanical_residual_J"]), 1e-14)

    def test_nonmatching(self):
        stage = import_contact.solve(**examples.load("analysis/mount_heating"))
        job = solid_pulse.from_mount(stage, 1)
        job.update(stops="preload_faces", sparse_modes=0)
        load = dict(dt_s=1e-5, loads_N=[[-5.,5.,0.]]*8+[[0.]*3]*8)
        full = solid_pulse.solve(**job, segments=[load,load])
        first, second = full["steps"]
        self.assertGreater(first["slip_J"], 0.)
        self.assertIn("open", second["stops"]["state"])
        self.assertLess(abs(second["thermal_residual_J"]), 1e-11)
        self.assertLess(abs(second["mechanical_residual_J"]), 1e-15)
        checkpoint = solid_pulse.solve(**job, segments=[load])["restart"]
        tail = solid_pulse.solve(**job, segments=[load], restart=json.loads(json.dumps(checkpoint)))
        self.assertEqual(tail["steps"], [second])
        event = solid_pulse.to_event(**job, segment=dict(load,dt_s=2e-5), tolerance_s=1e-8)
        self.assertTrue(event["result"]["steps"][0]["stops"]["changed"])
        self.assertTrue(event["remaining"])

    def test_operating_point(self):
        # Compression spring unloads by 20 N, leaving 10 N on the 500 N/m bulk.
        job = blocks(2, 30.)
        drive = dict(frequency_Hz=1., loads_N=blocks(2, 1.)["segments"][0]["loads_N"])
        step = solid_pulse.solve(**job, equilibrium=True, harmonic=drive)["steps"][0]
        static = step["equilibrium"]
        self.assertAlmostEqual(static["relative_m"][1][2], .02)
        self.assertEqual(static["stops"]["state"][1], "open")
        for row, k in ((step, 2500.), (static, 500.)):
            self.assertAlmostEqual(row["frequency_Hz"][0], np.sqrt(k)/(2*np.pi))
            h = row["harmonic"]
            self.assertAlmostEqual(h["relative_real_m"][1][2], 1/(k-(2*np.pi)**2))
            self.assertTrue(h["faces"]["within"])
        drive["loads_N"] = job["segments"][0]["loads_N"]
        result = solid_pulse.solve(**job, harmonic=drive)["steps"][0]
        self.assertEqual(result["harmonic"]["faces"]["contact_switch"], [1])

    def test_sliding_equilibrium_preserves_history(self):
        job = blocks(0, 10.)
        job.update(sparse_modes=1)
        baseline = solid_pulse.solve(**job)
        drive = dict(frequency_Hz=1., loads_N=job["segments"][0]["loads_N"])
        run = solid_pulse.solve(**job, equilibrium=True, harmonic=drive)
        self.assertEqual(run["restart"], baseline["restart"])
        e = run["steps"][0]["equilibrium"]
        self.assertAlmostEqual(e["relative_m"][1][0], .008)
        self.assertEqual(e["stops"]["state"][1], "slip")
        self.assertEqual(e["harmonic"]["faces"]["friction_limit"], [1])

    def test_sparse_rebalance(self):
        stage = import_contact.solve(**examples.load("analysis/mount_heating"))
        job = solid_pulse.from_mount(stage, 1)
        load = dict(dt_s=1e-5, loads_N=[[-5.,5.,0.]]*8+[[0.]*3]*8)
        job.update(stops="preload_faces", equilibrium=True, segments=[load],
                   harmonic=dict(frequency_Hz=500., base_m_s2=[0.,0.,1.], modes=3))
        dense = solid_pulse.solve(**job)["steps"][0]["equilibrium"]
        sparse = solid_pulse.solve(**job, sparse_modes=3)["steps"][0]["equilibrium"]
        self.assertLess(sparse["stops"]["residual_N"], 1e-10)
        self.assertTrue(sparse["harmonic"]["faces"]["friction_limit"])
        np.testing.assert_allclose(dense["frequency_Hz"][:3], sparse["frequency_Hz"], rtol=1e-10)
        for field in ("relative_real_m", "modal_real_m"):
            np.testing.assert_allclose(dense["harmonic"][field], sparse["harmonic"][field],
                                       rtol=1e-9, atol=1e-20)

    def test_axial_support_and_rebalance(self):
        job = blocks(2, 36.)
        # Bearing centres differ by (1,0,2)/3, each node carries one third.
        b = 2/(3*np.sqrt(5))
        tie = dict(a=[[4,6,7]], b=[[1,2,3]], stiffness_N_m=float(500/b**2))
        job["preload"].update(ties=[tie], shortening_m=[0.])
        stop = dict(nodes=[1], axis=[0,0,1], gap_m=.01, stiffness_N_m=500.)
        drive = dict(frequency_Hz=1., loads_N=blocks(2, 1.)["segments"][0]["loads_N"])
        job.update(stops=dict(preload_faces=True, search=True, supports=[stop]),
                   sparse_modes=1, equilibrium=True, harmonic=drive)
        row = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["stops"]["changed"], [1,3,4])
        self.assertLess(abs(row["mechanical_residual_J"]), 1e-13)
        settled = row["equilibrium"]
        # 36 = 20 unloaded preload + 500 x + 500 x + 500 (x-.01).
        self.assertAlmostEqual(settled["relative_m"][1][2], .014)
        axial = settled["stops"]["axial"]
        self.assertAlmostEqual(axial["tension_N"][0]*b, 7.)
        self.assertAlmostEqual(axial["supports"]["force_N"][0], 2.)
        for sample, k in [(row,2500.), (settled,1500.)]:
            self.assertAlmostEqual(sample["frequency_Hz"][0], np.sqrt(k)/(2*np.pi))
            self.assertAlmostEqual(sample["harmonic"]["relative_real_m"][1][2],
                                   1/(k-(2*np.pi)**2))
        hold = solid_pulse.solve(**job, restart=settled["restart"])["steps"][0]
        self.assertAlmostEqual(hold["relative_m"][1][2], .014)
        self.assertAlmostEqual(hold["velocity_m_s"][1][2], 0.)
        job["segments"][0]["loads_N"][1][2] = -36.
        reverse = solid_pulse.solve(**job, restart=settled["restart"])["steps"][0]
        self.assertEqual(reverse["stops"]["axial"]["tension_N"], [0.])

    def test_thermal_slack(self):
        job = blocks(2, 0.)
        tie = dict(a=[[4,6,7]], b=[[1,2,3]], stiffness_N_m=900., alpha_per_K=.002)
        job["preload"].update(ties=[tie], shortening_m=[.001])
        job["segments"][0]["power_W"] = [25.]*8  # 1 K in 40 ms
        job.update(stops=dict(preload_faces=True))
        row = solid_pulse.solve(**job)["steps"][0]
        self.assertAlmostEqual(row["entry_stops"]["axial"]["tension_N"][0], .9)
        self.assertAlmostEqual(row["axial_parameter_J"], -.00045)
        self.assertEqual(row["stops"]["axial"]["tension_N"], [0.])
        self.assertLess(abs(row["mechanical_residual_J"]), 1e-13)

    def test_material_projection(self):
        job = blocks(0, 10.)
        job.update(stops=dict(preload_faces=True, search=True), equilibrium=True)
        row = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(row["stops"]["target"], [0,None,0])
        self.assertEqual(row["stops"]["pressure_Pa"][1], 0.)
        self.assertAlmostEqual(row["remap_J"], -.102)  # #2683
        self.assertAlmostEqual(row["equilibrium"]["relative_m"][1][0], .01)
        job["segments"][0]["loads_N"][1][0] = -10.
        other = solid_pulse.solve(**job)["steps"][0]
        self.assertEqual(other["stops"]["target"], [0,0,0])
        self.assertAlmostEqual(other["remap_J"], 0.)

    def test_search_restart(self):
        stage = import_contact.solve(**examples.load("analysis/mount_heating"))
        job = solid_pulse.from_mount(stage, 1)
        load = dict(dt_s=1e-5, loads_N=[[-5.,5.,0.]]*8+[[0.]*3]*8)
        job.update(stops=dict(preload_faces=True, search=True), equilibrium=True, sparse_modes=3)
        first = solid_pulse.solve(**job, segments=[load])
        tail = solid_pulse.solve(**job, segments=[load], restart=json.loads(json.dumps(first["restart"])))
        full = solid_pulse.solve(**job, segments=[load,load])
        self.assertEqual(tail["restart"], full["restart"])
        self.assertLess(abs(tail["steps"][0]["mechanical_residual_J"]), 1e-15)
