"""Switch derivatives against finite runs and two-inertia torsion."""
import unittest

import numpy as np
from scipy.linalg import expm

from os_physics import solve
from os_physics.stage_cycles import stream
import test_stage_motion
from test_stage_variation import axial, pair


def brake(speed=0.):
    job = test_stage_motion.StageMotion().brake_job()
    m = job["motion"]
    m.update(initial=dict(pose_m_rad=axial(0.), velocity_m_rad_s=axial(speed)),
             variation=dict(pose_m_rad=axial(1e-8)),
             thermal=dict(capacity_J_K=.001, initial_K=300.))
    if speed:
        job["travel_m"] = m["velocity_m_s"] = [[0.]]*3
    return job


class BrakeVariation(unittest.TestCase):
    def test_switches(self):
        for speed, event in [(0., "breakaway"), (.0005, "stick"), (.003, "reverse")]:
            with self.subTest(event=event):
                job = brake(speed)
                out = solve(job)["motion"]
                hit, = out["variation"]["crossings"]
                self.assertEqual(hit["event"], event)
                if not speed:
                    # Spring force = 1e7 (t² - x0), static limit = 2.5 N.
                    self.assertAlmostEqual(hit["shift_s"], 1e-5, places=12)
                else:
                    # Slip first vanishes at atan(v*w/(1 + k*x0))/w.
                    shift = -1e-8*speed*1e7/(1+speed**2*1e7)
                    self.assertAlmostEqual(hit["shift_s"], shift, places=11)
                result = out["samples"][-1]["variation"]
                minus, plus = pair(job, "pose_m_rad", 1e-10)
                for key in ("pose_m_rad", "velocity_m_rad_s", "temperature_K"):
                    reference = (np.array(plus[key])-minus[key])*50
                    np.testing.assert_allclose(result[key], reference, rtol=2e-5, atol=3e-12)
                heat = (plus["brake"]["loss_J"]-minus["brake"]["loss_J"])*50
                self.assertAlmostEqual(result["brake_loss_J"]["legacy"], heat, places=13)

    def test_simultaneous_and_invalid_seed(self):
        job = brake()
        m = job["motion"]
        m["variation"] = dict(velocity_m_rad_s=axial(.001))
        with self.assertRaisesRegex(ValueError, "respect held"):
            solve(job)
        m["variation"] = dict(pose_m_rad=axial(1e-8))
        del m["brake"]
        m["brakes"] = {name: dict(stage="X", point_m=[0., y, .015], static_N=1.25, kinetic_N=.5)
                       for name, y in (("left", -.048), ("right", .048))}
        with self.assertRaisesRegex(ValueError, "simultaneous"):
            solve(job)

    def test_torsion(self):
        job = brake()
        base = job["stages"][0]
        tip = dict(name="tip", centre_m=[0., 0., .115], mass_kg=1., inertia_kg_m2=[.002]*3,
                   pads={}, loads=[dict(point_m=[x, 0., .115], force_N=[0., 20*x, 0.])
                                   for x in (-.05, .05)],
                   beam=dict(root_m=base["centre_m"], tip_m=[0., 0., .115],
                             EA_N=1e6, EI_Nm2=100., GJ_Nm2=100.))
        job["stages"].append(tip)
        zeros = [[0.]*6]*2
        seed = [[0.]*6, [0.]*5+[1e-6]]
        job.update(travel_m=[[0., 0.]]*2, gravity_m_s2=[0.]*3,
                   motion=dict(times_s=[0., .0005], max_step_s=.00005, velocity_m_s=[[0., 0.]]*2,
                               initial=dict(pose_m_rad=zeros, velocity_m_rad_s=zeros),
                               variation=dict(pose_m_rad=seed)))
        # Two yaw inertias linked by GJ/L, tip couple 0.1 N m.
        k = 4*2.5e6*(.064**2+.048**2)
        matrix = np.zeros((5,5))
        matrix[:2,2:4] = np.eye(2)
        matrix[2:4,:2] = [[-k-1000,1000],[1000,-1000]]
        matrix[3,4] = .1
        matrix[2] /= base["inertia_kg_m2"][2]
        matrix[3] /= .002
        advance = expm(.0005*matrix)
        reference = np.array([[0.,0.],[0.,1e-6],[0.,0.],[0.,0.],[1.,0.]])
        for cycle in stream(job, limits={"pose_m_rad":0.}, max_cycles=4, confirmations=4,
                            event_tolerance_s=0.):
            reference = advance @ reference
            row = cycle["result"]["motion"]["samples"][-1]
            for j, r in enumerate((row,row["variation"])):
                yaw = np.vstack([r["pose_m_rad"], r["velocity_m_rad_s"]])[:,5]
                np.testing.assert_allclose(yaw, reference[:4,j], rtol=1e-7, atol=1e-13)

class RailVariation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        job = brake(.003)
        m = job["motion"]
        del m["brake"]
        m.update(deflected_overlap=True, max_step_s=5e-6)
        stage = job["stages"][0]
        stage["pads"]["end"] = dict(point_m=stage["centre_m"], stiffness_N_m=[1e6, 0, 0],
                                    damping_Ns_m=[200, 0, 0],
                                    rail=dict(length_m=5e-7, span_m=[-1e-4, 3e-7]))
        cls.result = solve(job)["motion"]
        cls.minus, cls.plus = pair(job, "pose_m_rad", 1e-10)

    def test_rail(self):
        result = self.result
        self.assertEqual([row["rail"] for row in result["variation"]["crossings"]],
                         ["hi_inner", "hi_outer", "hi_outer", "hi_inner"])
        self.assertEqual([row["event"] for row in result["rail_events"]], ["exit", "entry"])

        from scipy.integrate import solve_ivp
        def trial(x0):
            def rhs(t, y):
                x, v = y
                f = max(0., min(1., (5.5e-7-x)/5e-7))
                return v, -1e7*x-f*(1e6*x+200*v)
            run = solve_ivp(rhs, (0., .001), [x0, .003], rtol=1e-12, atol=1e-17, max_step=2e-6)
            self.assertTrue(run.success)
            return run.y[:,-1]
        reference = (trial(1e-10)-trial(-1e-10))*50
        last = result["samples"][-1]["variation"]
        np.testing.assert_allclose([last[key][0][0] for key in ("pose_m_rad", "velocity_m_rad_s")],
                                   reference, rtol=5e-4, atol=1e-12)

    @unittest.expectedFailure  # #2754, full six-axis finite differences near a rail corner
    def test_rail_full_difference(self):
        for key in ("pose_m_rad", "velocity_m_rad_s"):
            reference = (np.array(self.plus[key])-self.minus[key])*50
            np.testing.assert_allclose(self.result["samples"][-1]["variation"][key],
                                       reference, rtol=5e-4, atol=1e-12)
