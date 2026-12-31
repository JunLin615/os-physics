import json
import unittest

import numpy as np

from os_physics import examples, solve


def carriage():
    job = examples.load("stage_motion")
    stage = job["stages"][0]
    for pad in stage["pads"].values():
        pad.update(point_m=pad["point_m"][:2]+[.015], damping_Ns_m=[0]*3)
    servo = dict(stage="X", point_m=[0, 0, .015], kp_N_m=6e6,
                 kd_Ns_m=8000., limit_N=20., trim_m=1e-6)
    job.update(stages=[stage], probes={}, sight=None, travel_m=[[0]]*3,
               motion=dict(times_s=[0, .00025, .001], velocity_m_s=[[0]]*3,
                           servos=dict(x=servo), max_step_s=.000025))
    return job


class StageServo(unittest.TestCase):
    def test_step(self):
        # m=1, k=1e7 + 6e6, critical damping, step load 6 N.
        result = solve(carriage())["motion"]
        for row in result["samples"]:
            u = 4000*row["time_s"]
            x = 6/16e6*(1-(1+u)*np.exp(-u))
            v = 6/4000*u*np.exp(-u)
            control = row["servos"]["x"]
            self.assertAlmostEqual(control["position_m"], x, places=15)
            self.assertAlmostEqual(control["force_N"], 6-6e6*x-8000*v, places=9)
            self.assertAlmostEqual(control["work_J"], .5*(1e7*x*x+v*v), places=15)
        self.assertLess(abs(result["imbalance_J"]), 1e-15)

    def test_hot_lock(self):
        job = carriage()
        servo = job["motion"]["servos"]["x"]
        servo.update(encoder_m_K=-1e-6, trim_m=0., limit_N=5.)
        with self.assertRaisesRegex(ValueError, "needs thermal"):
            solve(job)
        # Locked until a 2 K bath step heats the encoder by 0.5 K.
        job["motion"].update(
            brake=dict(stage="X", point_m=servo["point_m"], static_N=3., kinetic_N=1.),
            thermal=dict(initial_K=300., capacity_J_K=.001,
                         baths=dict(hot=dict(temperature_K=302., conductance_W_K=1.))))
        result = solve(job)["motion"]
        self.assertEqual(result["events"][0]["event"], "breakaway")
        self.assertAlmostEqual(result["events"][0]["time_s"], -.001*np.log(.75), places=11)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)
        self.assertLess(abs(result["samples"][-1]["thermal_imbalance_J"]), 1e-14)

    def test_saturation_and_restart(self):
        job = examples.load("stage_motion")
        job["motion"]["servos"] = dict(track=dict(stage="X", point_m=[0, 0, .015],
            kp_N_m=1e7, kd_Ns_m=1000., limit_N=2., encoder_m_K=1e-4))
        job["motion"]["thermal"] = dict(initial_K=300., capacity_J_K=.01)
        result = solve(job)["motion"]
        row = result["samples"][1]["servos"]["track"]
        self.assertTrue(row["saturated"])
        self.assertEqual(row["force_N"], -2.)
        last = result["samples"][-1]
        self.assertAlmostEqual(last["servos"]["track"]["encoder_bias_m"],
                               last["loss_J"]*.01, places=16)
        self.assertLess(abs(result["imbalance_J"]), 1e-11)
        saved = json.loads(json.dumps(result["restart"]))
        job["travel_m"] = [job["travel_m"][-1]]*2
        job["motion"].update(times_s=[.006, .007], velocity_m_s=[[0., 0.]]*2, restart=saved)
        self.assertEqual(solve(job)["motion"]["samples"][0], last)
        job["motion"]["servos"]["track"]["limit_N"] = 3.
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(job)

    def test_motor_self_heating(self):
        job = carriage()
        motion = job["motion"]
        servo = motion["servos"]["x"]
        servo.update(limit_N=4., motor=dict(force_N_A=2., resistance_ohm=1.,
                                           alpha_K_inv=.004, idle_W=1.))
        with self.assertRaisesRegex(ValueError, "motor needs thermal"):
            solve(job)
        motion.update(brake=dict(stage="X", point_m=servo["point_m"], static_N=7., kinetic_N=1.),
                      thermal=dict(initial_K=300., capacity_J_K=.001,
                                   baths=dict(air=dict(temperature_K=300., conductance_W_K=1.))))
        result = solve(job)["motion"]
        for row in result["samples"]:
            # Saturation, stalled at 2 A. C dT/dt = 5 - 0.984 (T-300).
            rise = -5/.984*np.expm1(-984*row["time_s"])
            self.assertAlmostEqual(row["temperature_K"], 300+rise, places=10)
            drive = row["servos"]["x"]
            self.assertEqual(drive["current_A"], 2.)
            self.assertAlmostEqual(drive["loss_W"], 5+.016*rise)
            self.assertEqual(drive["loss_J"], row["motor_loss_J"])
            self.assertEqual(row["servo_work_J"], 0.)
            self.assertLess(abs(row["thermal_imbalance_J"]), 1e-15)
        motion.update(times_s=[.001, .00125, .002], restart=json.loads(json.dumps(result["restart"])))
        self.assertEqual(solve(job)["motion"]["samples"][0], result["samples"][-1])

    def test_motor_releases_brake(self):
        job = carriage()
        motion = job["motion"]
        servo = motion["servos"]["x"]
        servo.update(trim_m=0., encoder_m_K=-1e-6)
        # One drive stalls at -2 N, heating the shared encoder of another.
        motion["servos"]["heater"] = dict(servo, trim_m=-1e-6, limit_N=2., encoder_m_K=0.,
                                         motor=dict(force_N_A=2., resistance_ohm=2.))
        motion.update(brake=dict(stage="X", point_m=servo["point_m"], static_N=4., kinetic_N=1.),
                      thermal=dict(initial_K=300., capacity_J_K=.001))
        result = solve(job)["motion"]
        # Required hold = 6 N/K * 2000 K/s * t - 2 N.
        self.assertAlmostEqual(result["events"][0]["time_s"], .0005, places=11)
        self.assertEqual(result["events"][0]["event"], "breakaway")
        self.assertLess(abs(result["imbalance_J"]), 1e-11)
        last = result["samples"][-1]
        self.assertAlmostEqual(last["temperature_K"],
                               300+1000*(last["motor_loss_J"]+last["loss_J"]))

    def test_deflected_seating(self):
        job = carriage()
        stage = job["stages"][0]
        del job["motion"]["servos"]
        job["motion"]["deflected_overlap"] = True
        stage["loads"] = [dict(point_m=stage["centre_m"], force_N=[14., 0, 0])]
        stage["pads"]["edge"] = dict(point_m=stage["centre_m"], stiffness_N_m=[1e7, 0, 0],
                                      rail=dict(length_m=1e-5, span_m=[-2e-5, 0]))
        # x = 1 µm solves 14 N = 10 MN/m x (1 + 0.5 - x / 10 µm).
        result = solve(job)["motion"]
        for row in result["samples"]:
            edge = row["pads"]["X"]["edge"]
            self.assertAlmostEqual(row["pose_m_rad"][0][0], 1e-6, places=14)
            self.assertAlmostEqual(edge["fraction"], .4, places=9)
            self.assertAlmostEqual(edge["force_on_child_N"][0], -4., places=8)
            self.assertAlmostEqual(edge["point_m"][0], -3e-6, places=14)
        job["motion"].update(times_s=[.001, .00125, .002], restart=json.loads(json.dumps(result["restart"])))
        self.assertEqual(solve(job)["motion"]["samples"][0], result["samples"][-1])
        del job["motion"]["deflected_overlap"]
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(job)

    def test_deflected_unloading(self):
        job = carriage()
        stage = job["stages"][0]
        for name, span in [("parent", [0., 1e-4]), ("child", [-1e-4, 0.])]:
            stage["pads"][name] = dict(point_m=stage["centre_m"], rides=name,
                                       stiffness_N_m=[1e6, 0, 0], damping_Ns_m=[200, 0, 0],
                                       rail=dict(length_m=1e-6, span_m=span))
        job["motion"].update(deflected_overlap=True, initial=dict(
            pose_m_rad=[[.25e-6, 0, 0, 0, 0, 0]], velocity_m_rad_s=[[.003, 0, 0, 0, 0, 0]]))
        result = solve(job)["motion"]
        first, middle, _ = result["samples"]
        for name in ("parent", "child"):
            pad = first["pads"]["X"][name]
            self.assertAlmostEqual(pad["force_on_child_N"][0], -.25*(.25+.6))
            self.assertAlmostEqual(pad["loss_W"], .25*200*.003**2)
            self.assertEqual(middle["pads"]["X"][name]["force_on_child_N"], [0.]*3)
        self.assertEqual([e["event"] for e in result["rail_events"]], ["exit", "exit", "entry", "entry"])
        self.assertLess(abs(result["imbalance_J"]), 1e-11)

    def test_sampled_drive(self):
        job = carriage()
        motion = job["motion"]
        motion.update(controller=dict(period_s=.00025, delay_steps=1),
                      thermal=dict(capacity_J_K=.01, initial_K=300.))
        motion["servos"]["x"]["motor"] = dict(force_N_A=2., resistance_ohm=1.)
        motion["times_s"] = [0, .00025, .0005]
        result = solve(job)["motion"]
        first, step, end = result["samples"]
        self.assertEqual(first["servos"]["x"]["force_N"], 0.)
        self.assertEqual(step["servos"]["x"]["force_N"], 6.)
        self.assertEqual(end["servos"]["x"]["force_N"], 6.)
        w = np.sqrt(1e7)
        x = 6/1e7*(1-np.cos(w*.00025))
        self.assertAlmostEqual(end["pose_m_rad"][0][0], x, places=15)
        self.assertAlmostEqual(end["servo_work_J"], 6*x, places=15)
        self.assertAlmostEqual(end["motor_loss_J"], .00025*9, places=14)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_delayed_brake_and_restart(self):
        job = carriage()
        motion = job["motion"]
        motion.update(controller=dict(period_s=.0002, delay_steps=2),
                      brake=dict(stage="X", point_m=[0, 0, .015], static_N=3., kinetic_N=1.))
        result = solve(job)["motion"]
        self.assertEqual(result["events"][0], dict(time_s=.0004, stage="X", event="breakaway"))
        job["travel_m"] = [[0]]*2
        motion.update(times_s=[0, .00025], velocity_m_s=[[0]]*2)
        first = solve(job)["motion"]
        motion.update(times_s=[.00025, .001], restart=json.loads(json.dumps(first["restart"])))
        second = solve(job)["motion"]
        self.assertEqual(second["samples"][-1], result["samples"][-1])
        self.assertEqual(second["events"], result["events"])
        motion["restart"]["controller"]["tick"] += 1
        with self.assertRaisesRegex(ValueError, "clock mismatch"):
            solve(job)
        motion["controller"]["delay_steps"] = -1
        with self.assertRaisesRegex(ValueError, "delay_steps"):
            solve(job)

    def test_winding(self):
        job = carriage()
        motion = job["motion"]
        servo = motion["servos"]["x"]
        coil = dict(capacity_J_K=.001, conductance_W_K=1.)
        servo.update(limit_N=4., motor=dict(force_N_A=2., resistance_ohm=1., winding=coil))
        motion.update(brake=dict(stage="X", point_m=servo["point_m"], static_N=7., kinetic_N=1.),
                      thermal=dict(initial_K=300., capacity_J_K=.001))
        result = solve(job)["motion"]
        for row in result["samples"]:
            # Equal capacities, 4 W into the winding, 1 W/K to the stage.
            t = row["time_s"]
            half_gap = -np.expm1(-2000*t)
            self.assertAlmostEqual(row["temperature_K"], 300+2000*t-half_gap, places=10)
            self.assertAlmostEqual(row["servos"]["x"]["winding_K"], 300+2000*t+half_gap, places=10)
            self.assertLess(abs(row["thermal_imbalance_J"]), 1e-15)
        motion.update(times_s=[.001, .00125, .002], restart=json.loads(json.dumps(result["restart"])))
        self.assertEqual(solve(job)["motion"]["samples"][0], result["samples"][-1])
        del motion["restart"]
        coil.update(conductance_W_K=0.)
        servo["motor"]["alpha_K_inv"] = .004
        end = solve(job)["motion"]["samples"][-1]
        self.assertEqual(end["temperature_K"], 300.)
        self.assertAlmostEqual(end["servos"]["x"]["resistance_ohm"], np.exp(.016))
        coil.update(capacity_J_K=0.)
        with self.assertRaisesRegex(ValueError, "winding"):
            solve(job)

class FractionalDelay(unittest.TestCase):
    def test_pending(self):
        job = carriage()
        m = job["motion"]
        m.update(controller=dict(period_s=.0002, delay_steps=1, extra_delay_s=.000075),
                 brake=dict(stage="X", point_m=[0, 0, .015], static_N=3., kinetic_N=1.))
        full = solve(job)["motion"]
        self.assertAlmostEqual(full["events"][0]["time_s"], .000275, places=15)
        self.assertEqual(full["samples"][1]["servos"]["x"]["force_N"], 0.)
        job["travel_m"] = [[0]]*2
        m.update(times_s=[0, .00025], velocity_m_s=[[0]]*2)
        saved = solve(job)["motion"]["restart"]
        self.assertEqual(saved["controller"]["commands_N"][0], [6.])
        m.update(times_s=[.00025, .001], restart=json.loads(json.dumps(saved)))
        tail = solve(job)["motion"]
        self.assertEqual(tail["samples"][-1], full["samples"][-1])
        self.assertEqual(tail["events"], full["events"])

    def test_arrival(self):
        job = carriage()
        m = job["motion"]
        m.update(controller=dict(period_s=.0004, delay_steps=0, extra_delay_s=.00025),
                 times_s=[0, .00025, .0005])
        start, arrival, end = solve(job)["motion"]["samples"]
        self.assertEqual(start["servos"]["x"]["force_N"], 0.)
        self.assertEqual(arrival["servos"]["x"]["force_N"], 6.)
        x = 6e-7*(1-np.cos(np.sqrt(1e7)*.00025))
        self.assertAlmostEqual(end["pose_m_rad"][0][0], x, places=15)
        m["controller"]["extra_delay_s"] = .0004
        with self.assertRaisesRegex(ValueError, "extra_delay_s"):
            solve(job)
