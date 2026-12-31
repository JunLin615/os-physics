"""Shared guards and material slip on a moving overlap."""
import unittest

import numpy as np

from os_physics import solve
import test_stage_transverse
from test_stage_variation import axial, pair


def case(y=0.):
    job = test_stage_transverse.Transverse().paired(0., y)
    job["motion"]["variation"] = dict(pose_m_rad=axial(1e-8))
    return job


class JointVariation(unittest.TestCase):
    def check_path(self, job, result, tol):
        minus, plus = pair(job, "pose_m_rad", 1e-10)
        last = result["samples"][-1]["variation"]
        for key in ("pose_m_rad", "velocity_m_rad_s", "temperature_K"):
            delta = (np.array(plus[key])-minus[key])*50
            np.testing.assert_allclose(last[key], delta, rtol=tol, atol=3e-12)

    def test_shared_guard(self):
        for disk in (False, True):
            job = case(4.)
            m = job["motion"]
            if disk:
                m["brake_pairs"] = [dict(disk=["x", "y"])]
            m["servos"] = dict(x=dict(point_m=[0,0,.015], stage="X", kp_N_m=6e6,
                                       kd_Ns_m=0., limit_N=10., encoder_m_K=-1e-6))
            m["thermal"]["baths"] = dict(hot=dict(temperature_K=302., conductance_W_K=1.))
            out = solve(job)["motion"]
            hit, = out["variation"]["crossings"]
            self.assertEqual(hit["event"], "breakaway")
            self.assertEqual(hit.get("brakes") if disk else hit["brake"], ["x","y"] if disk else "y")
            # 12(1-exp(-1000t)) - (k + kp) x = sqrt(5²-4²) N
            self.assertAlmostEqual(hit["shift_s"], .16/9000, places=11)
            if not disk:
                self.check_path(job, out, 2e-6)

    def test_radial_capture(self):
        job = case()
        m = job["motion"]
        m["brake_pairs"] = [dict(disk=["x", "y"])]
        m["initial"]["velocity_m_rad_s"][0][0] = .001
        out = solve(job)["motion"]
        hit, = out["variation"]["crossings"]
        self.assertEqual(hit["event"], "stick")
        # atan(v*w/(sqrt(2) + k*x0))/w to within the capture radius
        self.assertAlmostEqual(hit["shift_s"], -.001*.1/12, places=8)
        self.check_path(job, out, 1e-5)

    def test_pad_runoff(self):
        job = case()
        m = job["motion"]
        del m["brakes"], m["brake_pairs"]
        m["initial"]["velocity_m_rad_s"][0][0] = .003
        m.update(deflected_overlap=True, max_step_s=5e-6, times_s=[0.,.001])
        stage = job["stages"][0]
        stage["pads"]["end"] = dict(point_m=stage["centre_m"], stiffness_N_m=[0., 0., 1e6],
                                    gap_z_m=0., damping_Ns_m=[0.,0.,0.],
                                    rail=dict(length_m=5e-7, span_m=[-1e-4,3e-7]),
                                    lock=dict(static_mu=.25, kinetic_mu=.1))
        out = solve(job)["motion"]
        hits = out["variation"]["crossings"]
        self.assertEqual([e["rail"] for e in hits], ["hi_inner","hi_outer","hi_outer","hi_inner"])
        self.assertEqual([e["event"] for e in hits[1:3]], ["opening","seating"])
        self.check_path(job, out, 2e-5)
