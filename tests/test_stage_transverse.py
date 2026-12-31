import unittest

import numpy as np

from os_physics import examples, solve


class Transverse(unittest.TestCase):
    def test_sweeping_arm(self):
        job = examples.load("stage_motion")
        job["motion"]["brake"] = dict(stage="Y", point_m=[0, 0, .045], direction=[1, 0, 0],
                                     static_N=30., kinetic_N=2.)
        job["travel_m"] = [[0, .005*i] for i in range(4)]
        job["motion"]["velocity_m_s"] = [[0, 2.5]]*4
        job["motion"]["initial"] = dict(pose_m_rad=[[0]*6]*2,
            velocity_m_rad_s=[[0, 0, 0, 0, 0, 1.], [0]*6])
        result = solve(job)["motion"]
        for row in result["samples"]:
            p, c = row["velocity_m_rad_s"]
            self.assertTrue(row["brake"]["sticking"])
            # Parent velocity at the moving child COM includes yaw and pitch.
            self.assertAlmostEqual(c[0], p[0]+.03*p[4]-row["travel_m"][1]*p[5], places=12)
        self.assertLess(abs(result["imbalance_J"]), 1e-11)

    def test_lateral_pad_capture(self):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            pad["point_m"][2] = .015
            pad.update(lock=dict(direction=[0, 1, 0], static_mu=.25, kinetic_mu=.1),
                       gap_z_m=0., damping_Ns_m=[0]*3)
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0], [.0004]],
                   motion=dict(times_s=[0, .0004], velocity_m_s=[[1.]]*2, max_step_s=.000025,
                               initial=dict(pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]],
                                            velocity_m_rad_s=[[0, .001, 0, 0, 0, 0]])))
        result = solve(job)["motion"]
        # One kg with 1 N drag and 10 MN/m lateral stiffness.
        w = np.sqrt(1e7)
        stop = np.arctan(.001*w)/w
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertEqual(event["event"], "stick")
            self.assertAlmostEqual(event["time_s"], stop, places=11)
        end = result["samples"][-1]
        self.assertAlmostEqual(end["loss_J"], (np.sqrt(11)-1)/1e7, places=14)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)
        for pad in end["pads"]["X"].values():
            self.assertTrue(pad["lock"]["sticking"])
            self.assertAlmostEqual(pad["force_on_child_N"][1], 0., places=10)
        stage["pads"]["0"]["lock"]["direction"] = [0, 0, 1]
        with self.assertRaisesRegex(ValueError, "horizontal"):
            solve(job)
