"""Forced tangent checks on and away from a static brake envelope."""
import unittest
from copy import deepcopy

import numpy as np

from os_physics import solve
from os_physics.stage_cycles import stream
from test_stage_joint import case
from test_stage_variation import axial


class Harmonics(unittest.TestCase):
    def test_absolute_phase(self):
        job = case()
        m = job["motion"]
        del m["brake_pairs"], m["brakes"]
        f = 770.
        m["variation"] = dict(harmonics=[dict(frequency_Hz=f, cos_N_Nm=axial(.2), sin_N_Nm=axial(.3))])
        w, b = np.sqrt(1.e7), 2*np.pi*f
        for cycle in stream(job, limits={"variation/pose_m_rad":0.}, max_cycles=4,
                            confirmations=4, event_tolerance_s=0.):
            row = cycle["result"]["motion"]["samples"][-1]
            t = row["time_s"]
            expected = (.2*(np.cos(b*t)-np.cos(w*t)) +
                        .3*(np.sin(b*t)-b/w*np.sin(w*t)))/(w*w-b*b)
            self.assertAlmostEqual(row["variation"]["pose_m_rad"][0][0], expected, places=14)
            self.assertEqual(row["pose_m_rad"][0][0],0.)

    def test_release(self):
        job = case(4.)
        m = job["motion"]
        m["servos"] = dict(x=dict(point_m=[0,0,.015], stage="X", kp_N_m=6e6,
                                   kd_Ns_m=0., limit_N=10., encoder_m_K=-1e-6))
        m["thermal"]["baths"] = dict(hot=dict(temperature_K=302., conductance_W_K=1.))
        m["variation"] = dict(harmonics=[dict(frequency_Hz=0., cos_N_Nm=axial(.1), sin_N_Nm=axial(0.))])
        out = solve(job)["motion"]
        hit, = out["variation"]["crossings"]
        self.assertAlmostEqual(hit["shift_s"], -.1/9000, places=11)
        trial = deepcopy(job)
        del trial["motion"]["variation"]
        def full(force):
            trial["motion"]["wrench_N_Nm"] = axial(force)
            return solve(trial)["motion"]["samples"][-1]["velocity_m_rad_s"][0][1]
        ref = (full(.001)-full(-.001))*50
        self.assertAlmostEqual(out["samples"][-1]["variation"]["velocity_m_rad_s"][0][1],ref,places=10)
