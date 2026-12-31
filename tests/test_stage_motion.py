import json
import unittest

import numpy as np

from os_physics import examples, solve


class StageMotion(unittest.TestCase):
    def test_ballistic_rebound(self):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        # One kg, four parallel contacts. In free flight fall 5 um under
        # 10 m/s². Compression follows a gravity-shifted harmonic oscillator.
        for pad in stage["pads"].values():
            pad.update(gap_z_m=0., damping_Ns_m=[0]*3)
        w = np.sqrt(4*5e6)
        impact = .001
        rebound = impact + (2*np.pi - 2*np.arctan(w*impact))/w
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0]]*3,
                   motion=dict(times_s=[0, .0013, .0025], max_step_s=.00002,
                               velocity_m_s=[[0]]*3, initial=dict(
                                   pose_m_rad=[[0, 0, 5e-6, 0, 0, 0]], velocity_m_rad_s=[[0]*6])))
        result = solve(job)["motion"]
        self.assertEqual(len(result["events"]), 8)
        for event in result["events"]:
            first = event["event"] == "impact"
            self.assertAlmostEqual(event["time_s"], impact if first else rebound, places=10)
            self.assertAlmostEqual(event["gap_rate_m_s"], -.01 if first else .01, places=8)
        self.assertEqual(result["samples"][-1]["loss_J"], 0)
        self.assertLess(abs(result["imbalance_J"]), 1e-11)

    def test_restart_in_flight(self):
        job = examples.load("stage_motion")
        full = solve(job)["motion"]
        self.assertEqual([e["event"] for e in full["events"]], ["lift_off", "impact"]*2)
        self.assertLess(abs(full["imbalance_J"]), 1e-11)
        self.assertGreater(full["samples"][-1]["loss_J"], 0.)
        def part(interval, **options):
            m = job["motion"]
            return dict(job, travel_m=job["travel_m"][interval],
                        motion=dict(m, times_s=m["times_s"][interval],
                                    velocity_m_s=m["velocity_m_s"][interval], **options))
        first = solve(part(slice(2)))["motion"]
        saved = json.loads(json.dumps(first["restart"]))
        remaining = part(slice(1, None), restart=saved)
        second = solve(remaining)["motion"]
        self.assertEqual(full["samples"][1:], second["samples"])
        self.assertEqual(full["events"], first["events"] + second["events"])
        remaining["motion"]["velocity_m_s"][0][0] *= 2
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(remaining)

    def test_rail_motion(self):
        job = examples.load("stage_stack")
        for pad in job["stages"][0]["pads"].values():
            pad.update(rides="parent", rail=dict(span_m=[-.02, .03], length_m=.01))
        job["travel_m"] = [[.02, .01], [.022, .011]]
        reference = solve(job)["positions"]
        job["motion"] = dict(times_s=[0, .001], velocity_m_s=[[2, 1]]*2, max_step_s=.00005)
        result = solve(job)["motion"]
        rows = result["samples"]
        np.testing.assert_allclose(rows[0]["pose_m_rad"], reference[0]["static"]["pose_m_rad"],
                                   atol=1e-17)
        for row, static in zip(rows, reference):
            for stage in ("X", "Y"):
                np.testing.assert_allclose(row["pads"][stage]["0"]["point_m"],
                                           static["static"]["pads"][stage]["0"]["point_m"])
        self.assertAlmostEqual(rows[-1]["pads"]["X"]["0"]["fraction"], .3)
        self.assertGreater(abs(rows[-1]["guide_work_J"]), 1e-7)
        self.assertLess(abs(result["imbalance_J"]), 1e-11)

    def test_accelerating_carriage(self):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            pad.update(point_m=pad["point_m"][:2]+[.015], damping_Ns_m=[0]*3)
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0], [1e-6]],
                   motion=dict(times_s=[0, .001], velocity_m_s=[[0], [.002]], max_step_s=.00005))
        sample = solve(job)["motion"]["samples"][-1]
        w = np.sqrt(4*2.5e6)
        self.assertAlmostEqual(sample["pose_m_rad"][0][0], 2*(np.cos(.001*w)-1)/w**2, places=14)
        job["acceleration_m_s2"] = [[2], [2]]
        with self.assertRaisesRegex(ValueError, "own acceleration"):
            solve(job)

    def test_edge_excursion(self):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        for key, pad in stage["pads"].items():
            parent = int(key) % 2
            span = [-12.5e-6, 25e-6] if parent else [-25e-6, 12.5e-6]
            pad["point_m"][2] = .015
            pad.update(gap_z_m=0., rides="parent" if parent else "child",
                       rail=dict(span_m=span, length_m=12.5e-6))
        # x = 100 u(1-u) µm, u=t/1ms. The rail disappears between the knots.
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0], [0]],
                   motion=dict(times_s=[0, .001], velocity_m_s=[[.1], [-.1]],
                               max_step_s=.001))
        result = solve(job)["motion"]
        for key in stage["pads"]:
            events = [e for e in result["events"] if e["pad"] == key and "edge" in e["event"]]
            self.assertEqual([e["event"] for e in events], ["edge_exit", "edge_impact"])
            np.testing.assert_allclose([e["time_s"] for e in events], [.00025, .00075])
            np.testing.assert_allclose([e["inward_speed_m_s"] for e in events], [-.05, .05])
        self.assertLess(abs(result["imbalance_J"]), 1e-10)

    def test_sliding_work(self):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            pad["point_m"][2] = .015
            pad.update(gap_z_m=0., damping_Ns_m=[0]*3,
                       sliding=dict(mu=.2, transition_m_s=.001))
        # Four unloaded lateral springs driven by a combined -2 N friction.
        # Nominal velocity stays above peak perturbation velocity + transition.
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0], [1e-5]],
                   motion=dict(times_s=[0, .001], velocity_m_s=[[.01]]*2, max_step_s=.00005))
        result = solve(job)["motion"]
        row = result["samples"][-1]
        dx = 2*(np.cos(.001*np.sqrt(1e7))-1)/1e7
        self.assertAlmostEqual(row["pose_m_rad"][0][0], dx, places=14)
        self.assertAlmostEqual(row["guide_work_J"], 2e-5, places=13)
        self.assertAlmostEqual(row["loss_J"], 2*(1e-5+dx), places=13)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)
        saved = json.loads(json.dumps(result["restart"], sort_keys=True))
        job.update(travel_m=[[1e-5], [2e-5]])
        job["motion"].update(times_s=[.001, .002], restart=saved)
        resumed = solve(job)["motion"]["samples"]
        self.assertEqual(row, resumed[0])
        last = resumed[-1]
        self.assertAlmostEqual(last["pads"]["X"]["0"]["friction_J"], last["loss_J"]/4, places=13)
        pad["sliding"]["mu"] = .1
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(job)

    def test_sliding_open_and_reversed(self):
        job = examples.load("stage_motion")
        for pad in job["stages"][1]["pads"].values():
            pad.update(sliding=dict(mu=.3, transition_m_s=.01))
        job["motion"]["initial"] = dict(pose_m_rad=[[0]*6, [0, 0, -1e-6, 0, 0, 0]],
                                        velocity_m_rad_s=[[0]*6]*2)
        job["motion"]["velocity_m_s"][0][1] = -.005
        result = solve(job)["motion"]
        pads = result["samples"][0]["pads"]["Y"]
        self.assertTrue(any(not pad["closed"] for pad in pads.values()))
        for pad in pads.values():
            self.assertAlmostEqual(pad["friction_xy_N"][1], .15*pad["force_on_child_N"][2])
            if not pad["closed"]:
                self.assertIsNone(pad["slip_xy_m_s"])
                self.assertEqual(pad["friction_W"], 0.)
        self.assertLess(abs(result["imbalance_J"]), 1e-11)
        job["stages"][1]["pads"]["0"]["sliding"]["transition_m_s"] = 0
        with self.assertRaisesRegex(ValueError, "positive transition"):
            solve(job)

    def brake_job(self):
        job = examples.load("stage_motion")
        stage = job["stages"][0]
        for pad in stage["pads"].values():
            pad.update(damping_Ns_m=[0]*3)
            pad["point_m"][2] = .015
        brake = dict(stage="X", point_m=stage["centre_m"], static_N=2.5, kinetic_N=1.)
        job.update(stages=[stage], probes={}, sight=None, travel_m=[[0], [1.6e-7], [1e-6]],
                   motion=dict(times_s=[0, .0004, .001], max_step_s=.00005, brake=brake,
                               velocity_m_s=[[0], [.0008], [.002]]))
        return job

    def test_brake_release(self):
        # Locked carriage loads the springs at 10^7 t² N until 2.5 N.
        job = self.brake_job()
        result = solve(job)["motion"]
        held, released = result["samples"][1:]
        self.assertTrue(held["brake"]["sticking"])
        self.assertAlmostEqual(held["brake"]["force_N"], -1.6)
        self.assertAlmostEqual(held["pose_m_rad"][0][0], -1.6e-7, places=14)
        self.assertEqual(held["loss_J"], 0.)
        self.assertEqual([e["event"] for e in result["events"]], ["breakaway"])
        self.assertAlmostEqual(result["events"][0]["time_s"], .0005, places=13)
        self.assertAlmostEqual(released["brake"]["force_N"], -1.)
        self.assertAlmostEqual(released["loss_J"], 1e-6+released["pose_m_rad"][0][0], places=13)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)

    def test_brake_capture(self):
        job = self.brake_job()
        job.update(travel_m=[[0]]*3)
        job["motion"].update(velocity_m_s=[[0]]*3, initial=dict(
            pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]], velocity_m_rad_s=[[.0005, 0, 0, 0, 0, 0]]))
        result = solve(job)["motion"]
        w = np.sqrt(1e7)
        self.assertEqual([e["event"] for e in result["events"]], ["stick"])
        self.assertAlmostEqual(result["events"][0]["time_s"], np.arctan(.0005*w)/w, places=12)
        held = result["samples"][-1]
        self.assertAlmostEqual(held["brake"]["loss_J"], (np.hypot(1., .0005*w)-1)/w**2, places=13)
        self.assertTrue(held["brake"]["sticking"])
        self.assertLess(abs(result["imbalance_J"]), 1e-12)
        job["motion"].pop("initial")
        job["motion"].update(times_s=[.001, .002], velocity_m_s=[[0]]*2,
                             restart=json.loads(json.dumps(result["restart"])))
        job.update(travel_m=[[0]]*2)
        self.assertEqual(solve(job)["motion"]["samples"][-1]["loss_J"], held["loss_J"])
        job["motion"]["brake"]["static_N"] *= 2
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(job)

    def test_wall_heat(self):
        job = self.brake_job()
        m = job["motion"]
        m.pop("brake")
        wall = dict(stage="X", point_m=[0, 0, .015], sign=-1, gap_m=0.,
                    stiffness_N_m=1e7, damping_Ns_m=2000.)
        m.update(walls=dict(left=wall), thermal=dict(capacity_J_K=.01, initial_K=300.),
                 initial=dict(pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]],
                              velocity_m_rad_s=[[-.1, 0, 0, 0, 0, 0]]),
                 velocity_m_s=[[0]]*3)
        job.update(travel_m=[[0]]*3)
        out = solve(job)["motion"]
        # Damped oscillator compresses until peak, then unloads without damping.
        w = np.sqrt(2e7)
        wd = np.sqrt(w*w-1e6)
        peak = np.arctan(wd/1000)/wd
        lost = .005*(1-np.exp(-2000*peak))
        self.assertEqual([e["event"] for e in out["events"]], ["wall_exit"])
        self.assertAlmostEqual(out["events"][0]["time_s"], peak+np.pi/(2*w), places=9)
        row = out["samples"][-1]
        self.assertAlmostEqual(row["walls"]["left"]["loss_J"], lost, places=9)
        self.assertAlmostEqual(row["temperature_K"], 300+lost/.01, places=7)
        self.assertLess(abs(out["imbalance_J"]), 1e-9)

    def test_baths_and_continuation(self):
        job = self.brake_job()
        job["travel_m"] = [[0]]*3
        motion = job["motion"]
        motion.update(velocity_m_s=[[0]]*3, thermal=dict(
            initial_K=310., capacity_J_K=.01, baths=dict(
                warm=dict(temperature_K=320, conductance_W_K=5),
                cold=dict(temperature_K=280, conductance_W_K=5))))
        result = solve(job)["motion"]
        row = result["samples"][-1]
        self.assertAlmostEqual(row["temperature_K"], 300+10*np.exp(-1))
        self.assertLess(row["bath_out_J"]["warm"], 0)
        self.assertAlmostEqual(row["thermal_imbalance_J"], 0)
        motion.update(restart=json.loads(json.dumps(result["restart"], sort_keys=True)),
                      times_s=[.001,.0014,.002])
        end = solve(job)["motion"]["samples"][-1]
        self.assertAlmostEqual(end["temperature_K"], 300+10*np.exp(-2))
        motion["thermal"]["baths"]["warm"]["conductance_W_K"] = -5
        with self.assertRaisesRegex(ValueError, "conductances"):
            solve(job)

    def test_braking_with_heat_loss(self):
        job = self.brake_job()
        job["motion"]["thermal"] = dict(capacity_J_K=.01, initial_K=300,
            baths=dict(base=dict(temperature_K=300, conductance_W_K=10)))
        row = solve(job)["motion"]["samples"][-1]
        self.assertGreater(row["bath_out_J"]["base"], 0.)
        self.assertGreater(row["stored_J"], 0.)
        self.assertAlmostEqual(row["brake"]["loss_J"], row["stored_J"]+row["bath_out_J"]["base"], 13)

    def test_coupled_brakes(self):
        job = self.brake_job()
        motion = job["motion"]
        motion.pop("brake")
        motion.update(brakes={key: dict(stage="X", point_m=[0, y, .015],
                                        static_N=1.25, kinetic_N=.5)
                              for key, y in (("right", .048), ("left", -.048))},
                      thermal=dict(initial_K=300., capacity_J_K=.01,
                                   baths=dict(base=dict(temperature_K=300., conductance_W_K=10.))))
        result = solve(job)["motion"]
        held, released = result["samples"][1:]
        self.assertEqual({e["brake"] for e in result["events"]}, {"left", "right"})
        for event in result["events"]:
            self.assertEqual(event["event"], "breakaway")
            self.assertAlmostEqual(event["time_s"], .0005, places=12)
        for brake in held["brakes"].values():
            self.assertTrue(brake["sticking"])
            self.assertAlmostEqual(brake["force_N"], -.8)
        for brake in released["brakes"].values():
            self.assertEqual(brake["force_N"], -.5)
            self.assertAlmostEqual(brake["loss_J"], released["loss_J"]/2, places=13)
        self.assertAlmostEqual(released["loss_J"], 1e-6+released["pose_m_rad"][0][0], places=13)
        self.assertLess(abs(released["thermal_imbalance_J"]), 1e-12)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)
        motion.update(restart=json.loads(json.dumps(result["restart"], sort_keys=True)),
                      times_s=[.001, .0012], velocity_m_s=[[.002], [.002]])
        job["travel_m"] = [[1e-6], [1.4e-6]]
        self.assertEqual(released, solve(job)["motion"]["samples"][0])
        motion["brakes"]["right"]["point_m"][1] = -.048
        with self.assertRaisesRegex(ValueError, "independent axial"):
            solve(job)

    def test_one_brake_holds(self):
        job = self.brake_job()
        motion = job["motion"]
        motion.pop("brake")
        motion["brakes"] = {key: dict(stage="X", point_m=[0, y, .015],
                                      static_N=f, kinetic_N=.1)
                            for key, y, f in (("right", .048, .5), ("left", -.048, 100.))}
        result = solve(job)["motion"]
        self.assertEqual([e["brake"] for e in result["events"]], ["right"])
        self.assertAlmostEqual(result["events"][0]["time_s"], np.sqrt(1e-7), places=12)
        row = result["samples"][-1]
        self.assertAlmostEqual(row["brakes"]["left"]["slip_m_s"], 0., places=13)
        self.assertGreater(row["brakes"]["right"]["loss_J"], 0.)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)

    def lock_job(self):
        job = self.brake_job()
        job["motion"].pop("brake")
        for pad in job["stages"][0]["pads"].values():
            pad.update(lock=dict(static_mu=.25, kinetic_mu=.1), gap_z_m=0.)
        return job

    def test_load_dependent_locks(self):
        job = self.lock_job()
        job["motion"]["thermal"] = dict(initial_K=300., capacity_J_K=.01,
            baths=dict(base=dict(temperature_K=300., conductance_W_K=10.)))
        result = solve(job)["motion"]
        held, released = result["samples"][1:]
        self.assertEqual({e["pad"] for e in result["events"]}, set("0123"))
        for event in result["events"]:
            self.assertEqual(event["event"], "breakaway")
            self.assertAlmostEqual(event["time_s"], .0005, places=12)
        for pad in held["pads"]["X"].values():
            self.assertTrue(pad["lock"]["sticking"])
            self.assertAlmostEqual(pad["lock"]["force_N"], -.4)
        for pad in released["pads"]["X"].values():
            self.assertAlmostEqual(pad["lock"]["static_N"], .625)
            self.assertAlmostEqual(pad["lock"]["force_N"], -.25)
            self.assertAlmostEqual(pad["lock"]["loss_J"], released["loss_J"]/4, places=13)
        self.assertAlmostEqual(released["loss_J"], 1e-6+released["pose_m_rad"][0][0], places=13)
        self.assertLess(abs(released["thermal_imbalance_J"]), 1e-12)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)
        job["motion"].update(restart=json.loads(json.dumps(result["restart"], sort_keys=True)),
                             times_s=[.001, .0012], velocity_m_s=[[.002], [.002]])
        job["travel_m"] = [[1e-6], [1.4e-6]]
        self.assertEqual(released, solve(job)["motion"]["samples"][0])

    def test_lock_open_rebound(self):
        job = self.lock_job()
        job["motion"].update(times_s=[0, .0013, .0025], max_step_s=.00002, velocity_m_s=[[0]]*3,
            initial=dict(pose_m_rad=[[0, 0, 5e-6, 0, 0, 0]], velocity_m_rad_s=[[0]*6]))
        job["travel_m"] = [[0]]*3
        result = solve(job)["motion"]
        self.assertEqual([e["event"] for e in result["events"]], ["impact"]*4+["lift_off"]*4)
        for sample, closed in zip(result["samples"], [False, True, False]):
            for pad in sample["pads"]["X"].values():
                self.assertEqual(pad["lock"]["sticking"], closed)
                self.assertEqual(pad["lock"]["slip_m_s"] is None, not closed)
                self.assertAlmostEqual(pad["lock"]["static_N"], .25*pad["force_on_child_N"][2])
        self.assertLess(abs(result["imbalance_J"]), 1e-11)

    def test_mixed_locks(self):
        job = examples.load("stage_motion")
        job["motion"]["brake"] = dict(stage="X", point_m=[0, 0, .015], static_N=2.5, kinetic_N=1.)
        for pad in job["stages"][1]["pads"].values():
            pad["lock"] = dict(static_mu=.25, kinetic_mu=.1)
        result = solve(job)["motion"]
        self.assertTrue(any(e["event"] == "stick" and "pad" in e for e in result["events"]))
        end = result["samples"][-1]
        total = sum(p["loss_J"] for group in end["pads"].values() for p in group.values())
        self.assertAlmostEqual(end["loss_J"], total + end["brake"]["loss_J"], places=13)
        self.assertLess(abs(result["imbalance_J"]), 1e-10)
