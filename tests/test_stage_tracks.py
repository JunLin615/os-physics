from copy import deepcopy
import json
import unittest
import numpy as np

from os_physics import solve
from benchmarks.stage_track import case


class Tracks(unittest.TestCase):
    def test_linear_fade(self):
        job = case()
        law = job["motion"]["thermal"]["brake_tracks"]["plate"]
        law.update(shape=[1, 1, 1], to_stage_W_m2K=0.,
                   friction_factor=dict(K=[300, 310], values=[1., .5]))
        cap = np.prod(law["size_m"])*law["capacity_J_m3K"]
        for row in solve(job)["motion"]["samples"]:
            # C dT/dx = f F0 (1 - beta (T-T0)), positive slip throughout.
            x = row["pose_m_rad"][0][0]
            factor = np.exp(-.05*.8*.001*x/cap)
            plate = row["brake_tracks"]["plate"]
            self.assertAlmostEqual(plate["contact_K"], 300+(1-factor)/.05, places=10)
            self.assertAlmostEqual(row["brake"]["kinetic_N"], .001*factor, places=14)
            self.assertAlmostEqual(plate["stored_J"], .8*row["loss_J"], places=20)

    def test_heat_and_restart(self):
        job = case()
        result = solve(job)["motion"]
        end = result["samples"][-1]
        plate = end["brake_tracks"]["plate"]
        self.assertAlmostEqual(plate["centre_m"][0], 1e-6+end["pose_m_rad"][0][0], places=16)
        self.assertGreater(plate["temperature_K"][2][0][0], plate["contact_K"])
        self.assertGreater(plate["to_stage_J"], 0.)
        self.assertLess(abs(plate["residual_J"]), 1e-20)
        self.assertLess(abs(end["thermal_imbalance_J"]), 1e-20)
        self.assertLess(abs(result["imbalance_J"]), 1e-14)
        part = deepcopy(job)
        part["travel_m"].pop()
        part["motion"]["times_s"].pop()
        part["motion"]["velocity_m_s"].pop()
        saved = solve(part)["motion"]["restart"]
        del part["motion"]["initial"]
        part["motion"].update(times_s=[1e-5, 2e-5], restart=json.loads(json.dumps(saved)))
        self.assertEqual(solve(part)["motion"]["samples"][-1], end)

    def test_disk(self):
        job = case()
        motion = job["motion"]
        brake = motion.pop("brake")
        motion.update(brakes=dict(a=brake, b=dict(brake, direction=[0, 1, 0])),
                      brake_pairs=[dict(disk=["a", "b"])])
        plate = motion["thermal"]["brake_tracks"]["plate"]
        plate["axes"] = {"a": [1, 0]}
        with self.assertRaisesRegex(ValueError, "complete pair"):
            solve(job)
        plate["axes"]["b"] = [0, 1]
        motion["initial"]["velocity_m_rad_s"][0][1] = .05
        end = solve(job)["motion"]["samples"][-1]
        row = end["brake_tracks"]["plate"]
        self.assertGreater(row["centre_m"][1], 10e-6)
        self.assertAlmostEqual(end["brake_pairs"][0]["static_N"], row["friction_factor"])
        self.assertLess(abs(row["residual_J"]), 1e-20)

    def test_limits(self):
        job = case()
        th = job["motion"]["thermal"]
        th["brake_zones"] = dict(shoe=dict(capacity_J_K=1., initial_K=301.,
                                          conductance_W_K=1., brakes=dict(legacy=.3)))
        with self.assertRaisesRegex(ValueError, "fraction"):
            solve(job)
        th.pop("brake_zones")
        th["brake_tracks"]["plate"]["centre_m"][0] = 3e-6
        with self.assertRaisesRegex(ValueError, "left track"):
            solve(job)

    def test_uniform_traction(self):
        from os_physics._track_elastic import TrackElastic
        material = dict(E_Pa=1e9,nu=0.,alpha_per_K=1e-5,normal_N=8.,shoe_N_m=2e6)
        model = TrackElastic(material,(2,2,3),np.array([.01,.02,.003]))
        weight, row = model.solve(np.full((2,2,3),5.),np.full((2,2),.25))
        # For zero Poisson ratio lateral stresses do not couple to the normal.
        pressure = 8./(.02*.04)
        free = -.009*5e-5
        loaded = free+.009*pressure/1e9
        np.testing.assert_allclose(row["pressure_Pa"],pressure)
        np.testing.assert_allclose(row["free_warp_m"],free)
        np.testing.assert_allclose(row["loaded_z_m"],loaded)
        np.testing.assert_allclose(weight,.25)
        self.assertAlmostEqual(row["approach_m"],loaded+8./2e6,places=16)

    def test_pressure_feedback(self):
        job = case()
        plate = job["motion"]["thermal"]["brake_tracks"]["plate"]
        plate["elastic"] = dict(E_Pa=2e11,nu=.25,alpha_per_K=1e-4,
                                normal_N=.002,shoe_N_m=1e6)
        end = solve(job)["motion"]["samples"][-1]
        report = end["brake_tracks"]["plate"]
        face = report["elastic"]
        pressure = np.array(face["pressure_Pa"])
        self.assertGreaterEqual(pressure.min(),0.)
        self.assertAlmostEqual(pressure.sum()*1e-11, .002, places=14)
        np.testing.assert_allclose(pressure/pressure.sum(),report["weights"])
        self.assertLess(abs(report["residual_J"]),1e-20)
        self.assertLess(abs(end["thermal_imbalance_J"]),1e-20)
        plate["elastic"]["alpha_per_K"] = 0.
        cold = solve(job)["motion"]["samples"][-1]["brake_tracks"]["plate"]
        self.assertGreater(abs(cold["contact_K"]-report["contact_K"]),1e-5)
        plate["elastic"]["normal_N"] = 0.
        with self.assertRaisesRegex(ValueError,"positive normal_N"):
            solve(job)

    def test_port_and_moment(self):
        job = case()
        motion = job["motion"]
        plate = motion["thermal"]["brake_tracks"]["plate"]
        plate.update(shape=[1,1,1], size_m=[.02,.02,.01], centre_m=[.01,.01],
                     friction_factor=1., fraction=0.)
        plate["elastic"] = dict(E_Pa=1e9, nu=0., alpha_per_K=0., normal_N=2.,
                                shoe_N_m=2e6, approach_m=2e-6)
        motion["brake"].update(point_m=[0,.01,.015], kinetic_N=0.)
        motion["initial"]["velocity_m_rad_s"][0][2] = .01
        report = solve(job)["motion"]
        first, _, last = report["samples"]
        face = first["brake_tracks"]["plate"]["elastic"]
        # Q1 uniaxial compression in series with shoe, 10 mm roll lever.
        k = 1/(1/2e6+.01/(1e9*.02**2))
        force = k*1.5e-6
        self.assertAlmostEqual(face["normal_N"], force)
        np.testing.assert_allclose(face["generalized_N_Nm"][0], [0,0,-force,-.01*force,0,0])
        self.assertAlmostEqual(face["work_W"], -force*.01)
        self.assertAlmostEqual(first["brake"]["static_N"], force/2)
        self.assertLess(last["pose_m_rad"][0][3], 0.)
        self.assertLess(last["normal_work_J"], 0.)
        self.assertLess(abs(report["imbalance_J"]), 1e-14)
        plate["elastic"]["approach_m"] = -1.e-6
        unloaded = solve(job)["motion"]["samples"][-1]
        self.assertEqual(unloaded["normal_work_J"], 0.)
        self.assertEqual(unloaded["brake"]["static_N"], 0.)
