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
