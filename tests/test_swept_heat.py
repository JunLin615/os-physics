import unittest

import numpy as np

from os_physics import examples, workflow
from os_physics._blade_sweep import Sweep


class SweepHeat(unittest.TestCase):
    def test_hidden_crossing(self):
        # A ray misses at both ends and spends 40% of the step on the blade.
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1],[1,0,.5],[2,0,.5],[1,1,.5]])
        calc = dict(points_m=[[.2,.2,1]], power_W=[.2],
                    optical=dict(beam_input=dict(rays=[dict(power_W=1)])))
        sweep = Sweep([[3,4,5]], times_s=[0,2], translation_m=[[0,0,0], [-2,0,0]])
        power, report = sweep.integrate(
            2., 2., xyz, xyz, np.full(6,300.), 0, "scan", np.array([[0,1,2]]),
            np.array([0,0,1]), calc, 1., {}, {}, dict(face=["a","b"], absorptance=.8),
            {("a","b"):[[3,4,5]]})
        self.assertAlmostEqual(report["intercepted_J"], .8)
        self.assertAlmostEqual(report["blade_J"], .64)
        self.assertAlmostEqual(power[:3].sum(), .12)
        np.testing.assert_allclose(power[3:], .32*np.array([.4,.4,.2]))

    def test_live_sweep(self):
        flow = examples.load("workflow/blade_pulse")
        pulse = flow["inputs"]["assembly"]["vibration"]["transient"]
        pulse["heat"].update(blade_sweeps=dict(scan=dict(
            times_s=[0,9e-6,20e-6], translation_m=[[0,0,0],[0,.002,0],[0,-.002,0]])),
            straps=[dict(from_face=["blade","mount"], to_face=["cold","mount"],
                         conductance_W_K=.1)])
        r = workflow.solve(**flow)["steps"]["mount"]["fields"]["vibration"]
        self.assertIn(9e-6, [row["time_s"] for row in r["transient"]])
        q = r["pulse_heat"]
        self.assertAlmostEqual(q["blade_J"]["scan"]+q["reflected_blade_J"]["scan"],
                               q["intercepted_J"]["scan"], places=15)
        self.assertAlmostEqual(q["input_J"], q["stored_J"], places=12)
        self.assertAlmostEqual(q["input_J"], q["absorbed_J"]["scan"]+q["friction_J"], places=15)
        self.assertGreater(q["strap_J"][0], 0.)
        self.assertAlmostEqual(q["blade_J"]["scan"], 11.7e-6, delta=1e-8)

    def test_cubic_crossing(self):
        from os_physics._blade_sweep import inertial_sweep

        # In material coordinates x=s³-1/8. The triangle intercepts
        # the ray from s=1/2 to s=3/4, both endpoints miss.
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1]])
        calc = dict(points_m=[[-1/8, 1-19/64, 1]], power_W=[2.])
        q, report = inertial_sweep(
            1., 1., xyz, xyz, np.full(3,300.), 0, "scan", np.array([[0,1,2]]),
            np.array([0,0,1]), calc, 1., {}, {}, None, {}, lambda s: np.array([-s**3,0,0]))
        self.assertAlmostEqual(report["missed_reference_J"], 1.5)
        self.assertAlmostEqual(report["absorbed_J"], .5)
        self.assertAlmostEqual(q[1], 2*((.75**4-.5**4)/4-.25/8))
        self.assertAlmostEqual(q[2], .5*(1-19/64))

    def test_inertial_blade_and_receiver_exit(self):
        flow = examples.load("workflow/blade_pulse")
        pulse = flow["inputs"]["assembly"]["vibration"]["transient"]
        pulse["heat"].update(inertial=dict(velocity_m_s=[0,500,0], crossings=True),
                             blade_sweeps=dict(scan=dict(times_s=[0,20e-6],
                                                         translation_m=[[0,0,0],[0,.002,0]])))
        v = workflow.solve(**flow)["steps"]["mount"]["fields"]["vibration"]
        q = v["pulse_heat"]
        self.assertGreater(q["missed_reference_J"]["scan"], 0.)
        self.assertGreater(q["intercepted_J"]["scan"], 0.)
        self.assertAlmostEqual(q["blade_J"]["scan"]+q["reflected_blade_J"]["scan"],
                               q["intercepted_J"]["scan"], places=15)
        self.assertAlmostEqual(q["input_J"], q["stored_J"], places=12)

    def test_optical_clock_reintegrates_and_keeps_interior_peak(self):
        from os_physics import import_contact

        job = examples.load("workflow/blade_pulse")["inputs"]["assembly"]
        pulse = job["vibration"]["transient"]
        pulse.update(times_s=[0,20e-6], loads=[[],[]])
        pulse["heat"].update(
            inertial=dict(velocity_m_s=[0,500,0], crossings=True, feedback_step_s=1e-6),
            blade_sweeps=dict(scan=dict(times_s=[0,20e-6],
                                        translation_m=[[0,0,0],[0,.002,0]])))
        v = import_contact.solve(**job)["vibration"]
        rows = v["transient"]
        window, = v["optical_feedback"]["intervals"]
        self.assertEqual(window["accepted_steps"], len(rows)-1)
        self.assertGreater(window["peak_K"], window["end_max_K"])
        self.assertGreater(window["peak_time_s"], 0.)
        self.assertLess(window["peak_time_s"], 20e-6)
        t = [r["time_s"] for r in rows]
        self.assertEqual(window["peak_K"], rows[t.index(window["peak_time_s"])][
            "temperature_K"][window["peak_node_index"]])
        self.assertAlmostEqual(window["input_J"], window["stored_J"], places=12)
        self.assertEqual(window["absorbed_J"], v["pulse_heat"]["absorbed_J"])
        self.assertGreater(max(np.diff(t)), 1e-6)
        self.assertLess(min(np.diff(t)), 1e-6)
        # Independent time prescription without any rejected trials.
        del pulse["heat"]["inertial"]["feedback_step_s"]
        pulse.update(times_s=t, loads=[[] for _ in t])
        fixed = import_contact.solve(**job)["vibration"]
        np.testing.assert_allclose([r["temperature_K"] for r in rows],
                                   [r["temperature_K"] for r in fixed["transient"]],
                                   rtol=0, atol=1e-10)
        self.assertAlmostEqual(window["input_J"], fixed["pulse_heat"]["input_J"], places=14)

    def test_predicted_sweep(self):
        from os_physics._blade_sweep import predicted_sweep
        # x displacement = t². Midpoint samples at 1/4 and 3/4 s.
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1]])
        calc = dict(points_m=[[.4,.2,1]], power_W=[.2],
                    optical=dict(beam_input=dict(rays=[dict(power_W=1)])))
        q, report = predicted_sweep(1.,1.,xyz,xyz+[1,0,0],np.full(3,300.),0,"scan",
            np.array([[0,1,2]]),np.array([0,0,1]),calc,1.,{},{},None,{},lambda t:np.zeros(3),
            previous=dict(relative_velocity_m_s=np.zeros_like(xyz)),
            mean_velocity=np.tile([1.,0,0],(3,1)),slices=2)
        self.assertAlmostEqual(report["missed_reference_J"],.1)
        np.testing.assert_allclose(q,.1*np.array([.4625,.3375,.2]))

    def test_temperature_quadrature(self):
        from os_physics._blade_sweep import predicted_sweep

        # Linear absorptance with a uniform 300 -> 310 K ramp. The
        # reference 0.2 W doubles over two seconds. Integrated heat 0.6 J.
        xyz = np.array([[0.,0,1],[1,0,1],[0,1,1]])
        calc = dict(points_m=[[.4,.2,1]], power_W=[.2],
                    optical=dict(beam_input=dict(rays=[dict(power_W=1)])))
        law = dict(temperature_K=[300,310], relative_absorption=[1.,2.])
        q, report = predicted_sweep(
            2., 2., xyz, xyz, np.full(3,310.), 0, "scan", np.array([[0,1,2]]),
            np.array([0,0,1]), calc, 1., {"scan": law}, {}, None, {}, lambda t: np.zeros(3),
            previous=dict(relative_velocity_m_s=np.zeros_like(xyz)),
            mean_velocity=np.zeros_like(xyz), slices=3, initial_K=np.full(3,300.))
        self.assertAlmostEqual(report["absorbed_J"], .6)
        np.testing.assert_allclose(q, [.12,.12,.06])
        for sample in report["samples"]:
            self.assertAlmostEqual(sample["temperature_fraction"], sample["time_s"]/2)
            self.assertAlmostEqual(sample["hits"][0]["temperature_K"], 300+5*sample["time_s"])

    def test_temperature_bisection(self):
        from os_physics import import_contact

        job = examples.load("workflow/blade_pulse")["inputs"]["assembly"]
        pulse = job["vibration"]["transient"]
        pulse.update(times_s=[0,20e-6], loads=[[],[]])
        clock = dict(crossings=True, feedback_step_s=5e-6, shape_slices=2, feedback_change_K=1e-5)
        pulse["heat"].update(inertial=clock)
        v = import_contact.solve(**job)["vibration"]
        rows = v["transient"]
        window, = v["optical_feedback"]["intervals"]
        self.assertGreater(window["accepted_steps"], 1)
        T = np.array([row["temperature_K"] for row in rows])
        change = np.max(np.abs(np.diff(T, axis=0)), axis=1)
        self.assertAlmostEqual(window["max_node_change_K"], max(change))
        self.assertTrue(window["over_limit_steps"])
        self.assertEqual(window["over_limit_steps"], np.flatnonzero(change > 1e-5).tolist())
        self.assertIsNone(window["continuous_peak_K"])
        self.assertEqual(window["substep_peak_K"], T.max())
        self.assertAlmostEqual(window["input_J"], window["stored_J"], places=12)
        self.assertAlmostEqual(window["absorbed_J"]["scan"], sum(
            sample["weight_s"]*sum(hit["target_W"] for hit in sample["hits"])
            for row in rows[1:] for sample in row["heat"]["projections"]["scan"]["samples"]),
            places=15)
