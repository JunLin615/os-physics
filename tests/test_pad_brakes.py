import unittest
import json

import numpy as np

from os_physics import examples, solve


def case():
    job = examples.load("stage_motion")
    stage = job["stages"][0]
    for pad in stage["pads"].values():
        pad["point_m"][2] = .015
        pad.update(gap_z_m=0., damping_Ns_m=[0]*3)
    brake = dict(stage="X", pads=list(stage["pads"]), mu=.2, transition_m_s=.001,
                 command=[1., .5, 0.])
    job.update(stages=[stage], probes={}, sight=None, travel_m=[[0.]]*3,
               motion=dict(times_s=[0., 1e-5, 2e-5], velocity_m_s=[[0.]]*3, max_step_s=2e-6,
                           thermal=dict(capacity_J_K=.001, initial_K=300.),
                           pad_brakes=dict(bank=brake),
                           initial=dict(pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]],
                                        velocity_m_rad_s=[[0, 0, 0, 0, 0, 1.]])))
    return job


class Distributed(unittest.TestCase):
    def test_pure_yaw(self):
        job = case()
        result = solve(job)["motion"]
        # Each pad has 2.5 N normal, 80 mm radius and tangential slip.
        # I theta'' + 4 k r² theta = -T (1 - t/d).
        inertia = job["stages"][0]["inertia_kg_m2"][2]
        w = np.sqrt(1e7*.08**2/inertia)
        d = 2e-5
        for row in result["samples"]:
            bank = row["pad_brakes"]["bank"]
            t = row["time_s"]
            np.testing.assert_allclose(bank["force_N"], [0]*3, atol=1e-13)
            self.assertAlmostEqual(bank["yaw_Nm"], -.16*(1-t/d), places=12)
            omega = np.cos(w*t) - .16/inertia*(np.sin(w*t)/w - (1-np.cos(w*t))/(d*w*w))
            self.assertAlmostEqual(row["velocity_m_rad_s"][0][-1], omega, places=12)
            self.assertAlmostEqual(bank["loss_W"], -bank["yaw_Nm"]*omega)
            self.assertAlmostEqual(bank["loss_J"], row["loss_J"])
            self.assertAlmostEqual(row["temperature_K"], 300+1000*bank["loss_J"])
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_zones_restart(self):
        self.test_groups_restart(zones=True)

    def test_groups_restart(self, zones=False):
        job = case()
        m = job["motion"]
        m["initial"]["velocity_m_rad_s"][0] = [1, 0, 0, 0, 0, 0]
        bank = m["pad_brakes"]["bank"]
        bank["pads"] = ["0", "1"]
        m["pad_brakes"]["other"] = dict(bank, pads=["2", "3"], command=[.25]*3)
        if zones:
            bank["half_capacity_J"] = 1e-5
            m["thermal"]["brake_zones"] = dict(left=dict(capacity_J_K=.001, initial_K=300.,
                conductance_W_K=1., pad_brakes=dict(bank=.3)))
        full = solve(job)["motion"]["samples"]
        a, b = (full[0]["pad_brakes"][k] for k in ("bank", "other"))
        self.assertAlmostEqual(a["yaw_Nm"], -.048)
        self.assertAlmostEqual(b["yaw_Nm"], .012)
        first = json.loads(json.dumps(job))
        first["travel_m"].pop()
        for key in ("times_s", "velocity_m_s"):
            first["motion"][key].pop()
            m[key].pop(0)
        for name, law in m["pad_brakes"].items():
            first["motion"]["pad_brakes"][name]["command"].pop()
            law["command"].pop(0)
        job["travel_m"].pop(0)
        del m["initial"]
        m["restart"] = json.loads(json.dumps(solve(first)["motion"]["restart"], sort_keys=True))
        self.assertEqual(solve(job)["motion"]["samples"][-1], full[-1])
        bank["command"][0] = .8
        with self.assertRaisesRegex(ValueError, "restart"):
            solve(job)

    def test_conflicting(self):
        job = case()
        bank = job["motion"]["pad_brakes"]["bank"]
        bank["command"][0] = -1.
        with self.assertRaisesRegex(ValueError, "command"):
            solve(job)
        bank["command"][0] = 1.
        bank["pads"].append("1")
        with self.assertRaisesRegex(ValueError, "distinct"):
            solve(job)


def locked():
    job = case()
    m = job["motion"]
    m["initial"]["velocity_m_rad_s"][0] = [0]*6
    m["servos"] = dict(x=dict(stage="X", point_m=[0, 0, .015], kp_N_m=1e6,
                               kd_Ns_m=0., limit_N=10., trim_m=2e-6))
    m["pad_brakes"]["bank"] = dict(stage="X", pads=list(job["stages"][0]["pads"]),
                                   lock=dict(static_mu=.4, kinetic_mu=.1),
                                   command=[1., 1., 1.])
    return job


class PadLock(unittest.TestCase):
    def test_hold(self):
        result = solve(locked())["motion"]
        for row in result["samples"]:
            bank = row["pad_brakes"]["bank"]
            self.assertAlmostEqual(bank["force_N"][0], -2.)
            self.assertAlmostEqual(bank["yaw_Nm"], 0.)
            self.assertEqual(bank["loss_J"], 0.)
            for p in row["pads"]["X"].values():
                self.assertTrue(p["lock"]["sticking"])
                self.assertAlmostEqual(p["lock"]["force_N"], -.5)

    def test_release(self):
        job = locked()
        m = job["motion"]
        m["controller"] = dict(period_s=1e-5, delay_steps=1, extra_delay_s=2e-6)
        m["servos"]["x"]["trim_m"] = 6e-6
        result = solve(job)["motion"]
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertEqual(event["event"], "breakaway")
            self.assertAlmostEqual(event["time_s"], 12e-6, places=15)
        end = result["samples"][-1]
        self.assertAlmostEqual(end["pad_brakes"]["bank"]["force_N"][0], -1.)
        self.assertGreater(end["loss_J"], 0.)
        self.assertAlmostEqual(end["pad_brakes"]["bank"]["loss_J"], end["loss_J"], places=15)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_reducing_command(self):
        job = locked()
        bank = job["motion"]["pad_brakes"]["bank"]
        bank["command"] = [1., .25, 0.]
        result = solve(job)["motion"]
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertAlmostEqual(event["time_s"], 1e-5*2/3, places=15)
        bank["command"] = [0.]*3
        end = solve(job)["motion"]["samples"][-1]
        self.assertGreater(end["pose_m_rad"][0][0], 0.)
        self.assertEqual(end["pad_brakes"]["bank"]["force_N"], [0.]*3)


def planar_job():
    job = locked()
    job["motion"]["pad_brakes"]["bank"]["lock"]["planar"] = True
    return job


class PlanarPads(unittest.TestCase):
    def test_yaw_breakaway(self):
        job = planar_job()
        m = job["motion"]
        m["pad_brakes"]["bank"]["command"] = [1., .25, 0.]
        servos = m["servos"]
        servos["x"]["point_m"][1] = -.04
        servos["opposite"] = dict(servos["x"], trim_m=-2e-6, point_m=[0., .04, .015])
        result = solve(job)["motion"]
        start, mid, end = result["samples"]
        # Opposing 2 N drives 80 mm apart, four equal disks on an
        # 80 mm radius. Breakaway when command * .32 Nm reaches .16 Nm.
        for pad in start["pads"]["X"].values():
            x, y, _ = pad["point_m"]
            lock = pad["lock"]
            self.assertTrue(lock["sticking"])
            np.testing.assert_allclose(lock["friction_xy_N"], np.array([y, -x])*.5/.08)
        self.assertEqual(len(result["events"]), 4)
        self.assertEqual({e["pad"] for e in result["events"]}, set(start["pads"]["X"]))
        for event in result["events"]:
            self.assertEqual(event["event"], "breakaway")
            self.assertAlmostEqual(event["time_s"], 1e-5*2/3, places=15)
        bank = mid["pad_brakes"]["bank"]
        np.testing.assert_allclose(bank["force_N"], [0.]*3, atol=1e-13)
        self.assertAlmostEqual(bank["yaw_Nm"], -.02)
        self.assertAlmostEqual(bank["loss_W"], .02*mid["velocity_m_rad_s"][0][5], places=14)
        self.assertGreater(end["loss_J"], 0.)
        self.assertAlmostEqual(end["temperature_K"], 300.+1000*end["loss_J"])
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_offset_thrust(self):
        job = planar_job()
        job["motion"]["servos"]["x"].update(trim_m=3.3e-6, point_m=[0., -.04, .015])
        # The least-norm split would overload the two lower pads.
        self.assertGreater(np.hypot(.825 + .132*.048/.0256, .132*.064/.0256), 1.)
        row = solve(job)["motion"]["samples"][-1]
        for pad in row["pads"]["X"].values():
            lock = pad["lock"]
            self.assertTrue(lock["sticking"])
            self.assertLess(np.linalg.norm(lock["friction_xy_N"]), lock["static_N"])
        bank = row["pad_brakes"]["bank"]
        np.testing.assert_allclose(bank["force_N"], [-3.3, 0., 0.], atol=1e-13)
        self.assertAlmostEqual(bank["yaw_Nm"], -.132)
        self.assertEqual(bank["loss_J"], 0.)

    def test_diagonal_capture(self):
        job = planar_job()
        del job["motion"]["servos"]
        job["motion"]["initial"]["velocity_m_rad_s"][0][:2] = [6e-6, 8e-6]
        result = solve(job)["motion"]
        start, _, end = result["samples"]
        np.testing.assert_allclose(start["pad_brakes"]["bank"]["force_N"], [-.6, -.8, 0.])
        w = np.sqrt(1e7)
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertEqual(event["event"], "stick")
            self.assertAlmostEqual(event["time_s"], np.arctan(1e-5*w)/w, delta=2e-10)
        self.assertAlmostEqual(end["loss_J"], (np.sqrt(1.001)-1.)/1e7, places=16)
        np.testing.assert_allclose(end["velocity_m_rad_s"], np.zeros((1, 6)), atol=1e-16)


def mixed_job():
    job = planar_job()
    groups = job["motion"]["pad_brakes"]
    bank = groups["bank"]
    bank["pads"] = ["1", "2"]
    groups["guided"] = dict(bank, pads=["0", "3"], lock=dict(static_mu=.4, kinetic_mu=.1))
    return job


class MixedPads(unittest.TestCase):
    def test_mixed_release(self):
        job = mixed_job()
        for bank in job["motion"]["pad_brakes"].values():
            bank["command"] = [1., .25, 0.]
        result = solve(job)["motion"]
        start, mid, end = result["samples"]
        for name in ("bank", "guided"):
            self.assertAlmostEqual(start["pad_brakes"][name]["force_N"][0], -1.)
            self.assertAlmostEqual(mid["pad_brakes"][name]["force_N"][0], -.125)
        self.assertCountEqual([e["pad"] for e in result["events"]], list("0123"))
        for event in result["events"]:
            self.assertEqual(event["event"], "breakaway")
            self.assertAlmostEqual(event["time_s"], 1e-5*2/3, places=15)
        self.assertGreater(end["loss_J"], 0.)
        self.assertAlmostEqual(sum(b["loss_J"] for b in end["pad_brakes"].values()),
                               end["loss_J"], places=15)

    def test_corner_lift(self):
        for pitch, corner in ((.3, "2"), (-.3, "3")):
            with self.subTest(corner=corner):
                job = mixed_job()
                m = job["motion"]
                m["initial"]["velocity_m_rad_s"][0][3:5] = [.4, pitch]
                m["servos"]["x"]["trim_m"] = 1e-6
                result = solve(job)["motion"]
                event, = result["events"]
                self.assertEqual((event["event"], event["pad"]), ("lift_off", corner))
                # Before first lift the two rotations are independent
                # oscillators and the initial vertical compression is fixed.
                arms = np.array([.048, .064])
                inertia = job["stages"][0]["inertia_kg_m2"][:2]
                w = arms*np.sqrt(4*5e6/np.array(inertia))
                rise = (arms*[.4, abs(pitch)]) @ (np.sin(w*event["time_s"])/w)
                self.assertAlmostEqual(rise, 5e-7, delta=1e-12)
                end = result["samples"][-1]
                for key, pad in end["pads"]["X"].items():
                    self.assertEqual(pad["lock"]["sticking"], key != corner)
                opened = end["pads"]["X"][corner]
                self.assertEqual(opened["force_on_child_N"][2], 0.)
                self.assertEqual(opened["lock"]["static_N"], 0.)
                if corner == "2":
                    self.assertEqual(opened["lock"]["friction_xy_N"], [0., 0.])
                else:
                    self.assertEqual(opened["lock"]["force_N"], 0.)
                banks = end["pad_brakes"].values()
                np.testing.assert_allclose(np.sum([b["force_N"] for b in banks], axis=0),
                                           [-1., 0., 0.], atol=1e-12)
                self.assertAlmostEqual(sum(b["yaw_Nm"] for b in banks), 0., places=12)
                self.assertEqual(sum(b["loss_J"] for b in banks), 0.)


def combined_job():
    job = planar_job()
    spec = dict(stage="X", point_m=[0, 0, .015], static_N=2., kinetic_N=.5)
    # The disk axes are nonadjacent in name order.
    job["motion"].update(brakes=dict(a=spec, b=spec, c=dict(spec, direction=[0,1,0])),
                         brake_pairs=[dict(disk=["c","a"])])
    return job


class CombinedBrakes(unittest.TestCase):
    def test_static_split(self):
        job = combined_job()
        del job["motion"]["servos"]
        job["stages"][0]["loads"] = [dict(point_m=[0, 0, .015], force_N=[5.1, 2.7, 0.])]
        # Projection on (.8,.6) bounds the load by utilization times
        # 6 N of disk capacity plus .8 times the 2 N scalar capacity.
        row = solve(job)["motion"]["samples"][-1]
        pair, = row["brake_pairs"]
        self.assertAlmostEqual(pair["static_fraction"], .75)
        np.testing.assert_allclose(pair["force_N"], [-1.2, -.9, 0.], atol=1e-7)
        np.testing.assert_allclose(row["pad_brakes"]["bank"]["force_N"], [-2.4, -1.8, 0.], atol=1e-7)
        self.assertAlmostEqual(row["brakes"]["b"]["force_N"], -1.5)
        self.assertEqual(row["loss_J"], 0.)

    def test_corner_return(self):
        job = combined_job()
        m = job["motion"]
        m["pad_brakes"] = mixed_job()["motion"]["pad_brakes"]
        m["brake_pairs"][0]["normal"] = dict(pads=["2"], reference_N=2.5)
        m["initial"]["pose_m_rad"][0][3:5] = [6e-6, 5e-6]
        m["initial"]["velocity_m_rad_s"][0][3:5] = [-.4, -.3]
        m["servos"]["x"]["trim_m"] = 1e-6
        result = solve(job)["motion"]
        event, = result["events"]
        self.assertEqual((event["event"], event["pad"]), ("impact", "2"))
        self.assertLess(event["gap_rate_m_s"], 0.)
        for i, row in enumerate(result["samples"]):
            pad = row["pads"]["X"]["2"]
            pair, = row["brake_pairs"]
            self.assertEqual(pad["lock"]["sticking"], i > 0)
            self.assertEqual(pair["sticking"], i > 0)
            self.assertAlmostEqual(pair["static_N"], .8*pad["force_on_child_N"][2])
            banks = row["pad_brakes"].values()
            force = np.sum([b["force_N"] for b in banks], axis=0) + pair["force_N"]
            force[0] += row["brakes"]["b"]["force_N"]
            np.testing.assert_allclose(force, [-1., 0., 0.], atol=1e-11)
            self.assertAlmostEqual(sum(b["yaw_Nm"] for b in banks), 0.)
            self.assertEqual(row["loss_J"], 0.)

    def test_joint_sliding_heat(self):
        job = combined_job()
        job["motion"]["servos"]["x"]["trim_m"] = 10e-6
        end = solve(job)["motion"]["samples"][-1]
        # 1 N from the pads and .5 N from each independent device.
        x = end["pose_m_rad"][0][0]
        self.assertGreater(x, 0.)
        self.assertAlmostEqual(end["loss_J"], 2*x, delta=1e-14)
        self.assertAlmostEqual(end["temperature_K"], 300+1000*end["loss_J"])
        self.assertAlmostEqual(end["brakes"]["b"]["hold_required_N"], -(10-11e6*x-1.5))
        self.assertAlmostEqual(sum(b["loss_J"] for b in end["brakes"].values()) +
                               end["pad_brakes"]["bank"]["loss_J"], end["loss_J"], places=15)

    def test_one_axis_sliding(self):
        job = combined_job()
        m = job["motion"]
        del m["servos"]
        m["brake_pairs"] = [["a", "c"]]
        m["brakes"]["b"] = dict(m["brakes"]["c"])
        m["initial"]["velocity_m_rad_s"][0][0] = .01
        job["stages"][0]["loads"] = [dict(point_m=[0, 0, .015], force_N=[0., 1., 0.])]
        row = solve(job)["motion"]["samples"][0]
        # The sliding line spends .5/sqrt(2) N of the 2 N disk.
        # Equal utilization requires c² + .125 = (1-c)².
        self.assertAlmostEqual(row["brakes"]["c"]["force_N"], -.4375)
        self.assertAlmostEqual(row["brakes"]["b"]["force_N"], -.5625)


class BrakeZones(unittest.TestCase):
    def test_disk_and_pad_wear(self):
        job = combined_job()
        m = job["motion"]
        m["servos"]["x"]["trim_m"] = 1e-5
        for spec in m["brakes"].values():
            spec["half_capacity_J"] = 5e-10
        m["pad_brakes"]["bank"]["half_capacity_J"] = 2e-10
        m["thermal"]["brake_zones"] = dict(
            rim=dict(capacity_J_K=1e-8, initial_K=300., conductance_W_K=0.,
                     brakes=dict(a=.7, c=.7), pad_brakes=dict(bank=.2)),
            shoe=dict(capacity_J_K=2e-8, initial_K=300., conductance_W_K=0.,
                      brakes=dict(a=.3, c=.3, b=1.)))
        end = solve(job)["motion"]["samples"][-1]
        x = end["pose_m_rad"][0][0]

        # Integrate (1+W/H)dW = F0 dx for each sliding element.
        def work(force, half):
            return half*(np.sqrt(1+2*force*x/half)-1)

        disk, pad = work(.5, 5e-10), work(.25, 2e-10)
        self.assertAlmostEqual(end["loss_J"], 2*disk+4*pad, delta=1e-16)
        self.assertAlmostEqual(end["brake_pairs"][0]["static_N"], 2/(1+disk/5e-10))
        self.assertAlmostEqual(end["pads"]["X"]["1"]["lock"]["static_N"], 1/(1+pad/2e-10))
        for name, energy, cap in (("rim", .7*disk+.8*pad, 1e-8), ("shoe", 1.3*disk, 2e-8)):
            self.assertAlmostEqual(end["brake_zones"][name]["temperature_K"], 300+energy/cap)
        self.assertAlmostEqual(end["stored_J"], 3.2*pad, delta=1e-16)
        self.assertLess(abs(end["thermal_imbalance_J"]), 1e-20)
        m["thermal"]["brake_zones"]["shoe"]["brakes"]["a"] = .4
        with self.assertRaisesRegex(ValueError, "fraction"):
            solve(job)

    def test_conduction(self):
        job = case()
        m = job["motion"]
        m["initial"]["velocity_m_rad_s"][0][-1] = 0.
        m["thermal"]["brake_zones"] = dict(
            rim=dict(capacity_J_K=.001, initial_K=310., conductance_W_K=10.))
        end = solve(job)["motion"]["samples"][-1]
        self.assertAlmostEqual(end["temperature_K"], 305-5*np.exp(-.4))
        self.assertAlmostEqual(end["brake_zones"]["rim"]["temperature_K"], 305+5*np.exp(-.4))
