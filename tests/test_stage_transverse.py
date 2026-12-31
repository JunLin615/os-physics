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

    def cone_case(self, lateral):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            pad["point_m"][2] = .015
            pad.update(gap_z_m=0., damping_Ns_m=[0]*3, lock=dict(
                direction=[0, 1, 0], static_mu=.25, kinetic_mu=.1,
                cross_sliding=dict(mu=.06, transition_m_s=.01)))
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0], [.0005]],
                   motion=dict(times_s=[0, .0005], velocity_m_s=[[1.]]*2, max_step_s=.000025,
                               thermal=dict(capacity_J_K=.001, initial_K=300.),
                               initial=dict(pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]],
                                            velocity_m_rad_s=[[0, lateral, 0, 0, 0, 0]])))
        return job

    def test_cone_capture(self):
        job = self.cone_case(.0008)
        result = solve(job)["motion"]
        start, end = result["samples"]
        # 10 N vertical load. A 0.6 N longitudinal drag leaves 0.8 N laterally.
        w = np.sqrt(1e7)
        stop = np.arctan(.0008*w/.8)/w
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertEqual(event["event"], "stick")
            self.assertAlmostEqual(event["time_s"], stop, places=11)
        for pad in start["pads"]["X"].values():
            lock = pad["lock"]
            np.testing.assert_allclose(lock["friction_xy_N"], [-.15, -.2])
            self.assertAlmostEqual(lock["static_N"], np.sqrt(2.5**2-.6**2)/4)
            self.assertAlmostEqual(lock["kinetic_N"], .2)
        dx = .0005 + .6*(np.cos(w*.0005)-1)/1e7
        dy = (np.hypot(.8, .0008*w)-.8)/1e7
        dissipated = .6*dx + .8*dy
        self.assertAlmostEqual(end["guide_work_J"], .6*.0005, places=14)
        self.assertAlmostEqual(end["loss_J"], dissipated, places=14)
        self.assertAlmostEqual(end["temperature_K"], 300+1000*dissipated)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)
        for pad in end["pads"]["X"].values():
            self.assertTrue(pad["lock"]["sticking"])
            self.assertAlmostEqual(pad["lock"]["loss_J"], dissipated/4, places=14)

    def test_cone_holding_limit(self):
        job = self.cone_case(0.)
        stage = job["stages"][0]
        stage["loads"] = [dict(point_m=stage["centre_m"], force_N=[0, 2.45, 0])]
        def sticking():
            return solve(job)["motion"]["samples"][0]["pads"]["X"]["0"]["lock"]["sticking"]
        self.assertFalse(sticking())
        for pad in stage["pads"].values():
            pad["lock"]["cross_sliding"]["mu"] = .01
        self.assertTrue(sticking())
        pad["lock"]["cross_sliding"]["mu"] = .11
        with self.assertRaisesRegex(ValueError, "cross_sliding"):
            solve(job)

    def test_deflected_rail_excursion(self):
        job = self.cone_case(0.)
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            del pad["lock"]
        # Unloaded witness pads ride opposite bodies, 0.2 µm from run-off.
        for name, span in [("child", [-.001, -.0004998]), ("parent", [.0004998, .001])]:
            stage["pads"][name] = dict(point_m=[0, 0, .015], stiffness_N_m=[0]*3, rides=name,
                                       rail=dict(length_m=.001, span_m=span))
        job["travel_m"] = [[0]]*3
        w = np.sqrt(1e7)
        motion = job["motion"]
        motion.update(times_s=[0, np.pi/(2*w), np.pi/w], velocity_m_s=[[0]]*3)
        motion["initial"]["velocity_m_rad_s"][0][0] = .001
        result = solve(job)["motion"]
        self.assertFalse(result["events"])
        for name in ("child", "parent"):
            pad = result["samples"][1]["pads"]["X"][name]
            self.assertAlmostEqual(pad["fraction"], .0002)
            self.assertEqual(pad["rail_audit"]["fraction"], 0.)
            self.assertAlmostEqual(pad["rail_audit"]["signed_margin_m"], .2e-6-.001/w, places=14)
            events = [e for e in result["rail_events"] if e["pad"] == name]
            self.assertEqual([e["event"] for e in events], ["exit", "entry"])
            first = np.arcsin(.2e-6*w/.001)/w
            np.testing.assert_allclose([e["time_s"] for e in events], [first, np.pi/w-first])
        # Remove the sample outside the rails. Both edges must still be found.
        motion.update(times_s=[0, np.pi/w], velocity_m_s=[[0]]*2)
        job["travel_m"] = [[0]]*2
        events = solve(job)["motion"]["rail_events"]
        self.assertEqual([e["event"] for e in events], ["exit", "exit", "entry", "entry"])

    def paired(self, x, y):
        job = self.cone_case(0.)
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            del pad["lock"]
        stage["loads"] = [dict(point_m=stage["centre_m"], force_N=[x, y, 0])]
        job["travel_m"] = [[0]]*2
        spec = dict(stage="X", point_m=stage["centre_m"], static_N=5., kinetic_N=np.sqrt(2))
        job["motion"].update(velocity_m_s=[[0]]*2, brakes=dict(
            x=dict(spec, direction=[1, 0, 0]), y=dict(spec, direction=[0, 1, 0])),
            brake_pairs=[["x", "y"]])
        return job

    def test_planar_stick(self):
        job = self.paired(3., 4.)
        row = solve(job)["motion"]["samples"][-1]
        pair = row["brake_pairs"][0]
        self.assertTrue(pair["sticking"])
        self.assertAlmostEqual(pair["static_fraction"], 1.)
        np.testing.assert_allclose(pair["force_N"], [-3., -4., 0.])
        self.assertEqual(row["loss_J"], 0.)
        job["motion"]["brakes"]["y"]["direction"] = [1., 0., 0.]
        with self.assertRaisesRegex(ValueError, "orthogonal"):
            solve(job)

    def test_planar_release(self):
        job = self.paired(3., 4.5)
        result = solve(job)["motion"]
        row = result["samples"][-1]
        pair = row["brake_pairs"][0]
        self.assertFalse(pair["sticking"])
        self.assertTrue(row["brakes"]["x"]["sticking"])
        np.testing.assert_allclose(pair["force_N"], [-3., -1., 0.])
        dy = 3.5/1e7*(1-np.cos(np.sqrt(1e7)*.0005))
        self.assertAlmostEqual(row["loss_J"], dy, places=15)
        self.assertLess(abs(result["imbalance_J"]), 1e-14)

    def test_thermal_planar_release(self):
        job = self.paired(0., 4.)
        motion = job["motion"]
        motion["servos"] = dict(x=dict(point_m=[0, 0, .015], stage="X", kp_N_m=6e6,
                                       kd_Ns_m=0., limit_N=10., encoder_m_K=-1e-6))
        motion["thermal"]["baths"] = dict(hot=dict(temperature_K=302., conductance_W_K=1.))
        # Y carries 4 N so X reaches the disk at 3 N. Y is released first.
        result = solve(job)["motion"]
        event = result["events"][0]
        self.assertEqual((event["event"], event["brake"]), ("breakaway", "y"))
        self.assertAlmostEqual(event["time_s"], -.001*np.log(.75), places=11)
        self.assertLess(abs(result["imbalance_J"]), 1e-14)

    def test_isotropic_disk(self):
        job = self.paired(0., 0.)
        motion = job["motion"]
        motion.update(brake_pairs=[dict(disk=["x", "y"])])
        motion["initial"]["velocity_m_rad_s"][0][:2] = [.0006, .0008]
        result = solve(job)["motion"]
        start, end = result["samples"]
        force = np.sqrt(2)
        np.testing.assert_allclose(start["brake_pairs"][0]["force_N"], [-.6*force, -.8*force, 0.])
        self.assertTrue(end["brake_pairs"][0]["sticking"])
        w = np.sqrt(1e7)
        stop = np.arctan(.001*w/force)/w
        self.assertEqual(len(result["events"]), 2)
        for event in result["events"]:
            self.assertAlmostEqual(event["time_s"], stop, places=10)
        self.assertAlmostEqual(end["loss_J"], force*(np.sqrt(12)-force)/1e7, places=14)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_normal_disk(self):
        job = self.paired(3., 4.)
        normal = dict(pads=list(job["stages"][0]["pads"]), reference_N=10.)
        job["motion"]["brake_pairs"] = [dict(disk=["x", "y"], normal=normal)]
        self.assertTrue(solve(job)["motion"]["samples"][0]["brake_pairs"][0]["sticking"])
        normal["reference_N"] = 20.
        result = solve(job)["motion"]
        pair = result["samples"][-1]["brake_pairs"][0]
        self.assertFalse(pair["sticking"])
        self.assertAlmostEqual(pair["static_N"], 2.5)
        np.testing.assert_allclose(pair["force_N"], np.array([-.6, -.8, 0.])/np.sqrt(2))
        self.assertLess(abs(result["imbalance_J"]), 1e-13)
        normal["pads"].append(normal["pads"][0])
        with self.assertRaisesRegex(ValueError, "normal"):
            solve(job)

    def test_disk_lift_off(self):
        job = self.paired(0., 0.)
        normal = dict(pads=list(job["stages"][0]["pads"]), reference_N=10.)
        job["motion"]["brake_pairs"] = [dict(disk=["x", "y"], normal=normal)]
        job["motion"]["initial"]["velocity_m_rad_s"][0][:3] = [.003, .004, .004]
        job["motion"]["max_step_s"] = 5e-6
        result = solve(job)["motion"]
        self.assertEqual([e["event"] for e in result["events"]], ["lift_off"]*4)
        end = result["samples"][-1]["brake_pairs"][0]
        self.assertIsNone(end["static_fraction"])
        self.assertEqual(end["force_N"], [0.]*3)
        self.assertEqual(end["kinetic_N"], 0.)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)
