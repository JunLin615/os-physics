"""Hot path sensitivities compared with finite trajectories and a mass oscillator."""
import json
import unittest
from copy import deepcopy

import numpy as np

from benchmarks.stage_track import case
from os_physics import solve
from test_stage_servo import carriage


def axial(value):
    return [[value,0.,0.,0.,0.,0.]]


def hot():
    job = carriage()
    m = job["motion"]
    m.update(initial=dict(pose_m_rad=axial(0.), velocity_m_rad_s=axial(0.)),
             times_s=[0., .00021, .00073], controller=dict(period_s=.0001, delay_steps=1,
                                                            extra_delay_s=.00003),
             thermal=dict(capacity_J_K=.001, initial_K=300.,
                          baths=dict(room=dict(temperature_K=303., conductance_W_K=1.))),
             variation=dict(pose_m_rad=axial(1e-8)))
    m["servos"]["x"].update(encoder_m_K=1e-6,
                            motor=dict(force_N_A=3., resistance_ohm=.2, alpha_K_inv=.004))
    return job


def pair(job, field, amplitude):
    trial = deepcopy(job)
    motion = trial["motion"]
    del motion["variation"]
    result = []
    for sign in [-1, 1]:
        motion["initial"][field][0][0] = job["motion"]["initial"][field][0][0]+sign*amplitude
        result.append(solve(trial)["motion"]["samples"][-1])
    return result


class PathDerivative(unittest.TestCase):
    def test_delivery_and_resume(self):
        job = hot()
        result = solve(job)["motion"]
        mid, end = (sample["variation"] for sample in result["samples"][1:])
        self.assertAlmostEqual(mid["phase_s"], .00001)
        self.assertNotEqual(mid["held_N"], mid["commands_N"][0])
        self.assertEqual(mid["tick"], 3)
        minus, plus = pair(job, "pose_m_rad", 1e-10)
        for key in ["pose_m_rad", "velocity_m_rad_s", "temperature_K"]:
            estimate = (np.array(plus[key])-minus[key])*50
            np.testing.assert_allclose(end[key],estimate,rtol=2e-6,atol=1e-14)
        a, b = [sample["servos"]["x"]["held_request_N"] for sample in (minus,plus)]
        self.assertAlmostEqual(end["held_N"][0],(b-a)*50,places=8)
        first = deepcopy(job)
        first["travel_m"].pop()
        for key in ("times_s", "velocity_m_s"):
            first["motion"][key].pop()
        state = json.loads(json.dumps(solve(first)["motion"]["restart"]))
        m = job["motion"]
        del m["initial"]
        m.update(restart=state, variation={})
        for key in ("times_s", "velocity_m_s"):
            m[key].pop(0)
        job["travel_m"].pop(0)
        resumed = solve(job)["motion"]
        self.assertEqual(resumed["restart"],result["restart"])
        self.assertEqual(resumed["samples"][0]["variation"],mid)
        del m["variation"]
        with self.assertRaisesRegex(ValueError, "motion restart"):
            solve(job)

    def test_mass_wall_event_time_and_heat(self):
        job = carriage()
        m = job["motion"]
        del m["servos"]
        m.update(walls=dict(stop=dict(stage="X",point_m=[0.,0.,.015],sign=1,
                                      gap_m=1e-5,stiffness_N_m=1e7,damping_Ns_m=2000.)),
                 thermal=dict(capacity_J_K=.01,initial_K=300.),
                 initial=dict(pose_m_rad=axial(0.),velocity_m_rad_s=axial(.1)),
                 variation=dict(pose_m_rad=axial(1e-7)))
        out = solve(job)["motion"]
        entry, exit = out["variation"]["crossings"]
        self.assertLess(entry["time_s"],exit["time_s"])
        # x=v0 sin(wt)/w + x0 cos(wt). At x0=0 an initial displacement
        # changes only phase to first order, so all roots advance equally.
        for e in (entry,exit):
            self.assertAlmostEqual(e["shift_s"],-1e-6,places=10)
        for row in out["samples"][1:]:
            d = row["variation"]
            self.assertAlmostEqual(d["pose_m_rad"][0][0],row["velocity_m_rad_s"][0][0]*1e-6,
                                   places=11)
            self.assertAlmostEqual(d["temperature_K"],row["walls"]["stop"]["loss_W"]*1e-4,
                                   places=7)

    def test_track(self):
        job = case()
        job["motion"]["variation"] = dict(velocity_m_rad_s=axial(.001))
        end = solve(job)["motion"]["samples"][-1]["variation"]
        minus, plus = pair(job,"velocity_m_rad_s",1e-5)
        def temperatures(row):
            return np.array(row["brake_tracks"]["plate"]["temperature_K"])
        np.testing.assert_allclose(temperatures(end),(temperatures(plus)-temperatures(minus))*50,
                                   rtol=2e-5,atol=1e-8)

    def test_critical_damping(self):
        job = carriage()
        job["motion"]["variation"] = dict(velocity_m_rad_s=axial(.001))
        for row in solve(job)["motion"]["samples"]:
            t = row["time_s"]
            self.assertAlmostEqual(row["variation"]["pose_m_rad"][0][0],.001*t*np.exp(-4000*t),
                                   places=15)

    def test_multicycle(self):
        job = carriage()
        m = job["motion"]
        period, delay = .0001, .00003
        m.update(controller=dict(period_s=period, delay_steps=1, extra_delay_s=delay),
                 variation=dict(pose_m_rad=axial(1e-8)), times_s=(period*np.arange(21)).tolist())
        m["velocity_m_s"] = job["travel_m"] = [[0.]]*21
        m["servos"]["x"]["trim_m"] = 0.
        # Independently propagate unit mass and spring over each delayed
        # force hold by shifting the equilibrium and rotating phase.
        w = np.sqrt(1e7)
        x, v, old, pending = 1e-8, 0., 0., 0.
        for row in solve(job)["motion"]["samples"]:
            d = row["variation"]
            self.assertAlmostEqual(d["pose_m_rad"][0][0], x, places=15)
            self.assertAlmostEqual(d["held_N"][0], old, places=9)
            request = -6e6*x - 8000*v
            for force, duration in [(old,delay), (pending,period-delay)]:
                origin = force/w**2
                z = ((x-origin)+1j*v/w)*np.exp(-1j*w*duration)
                x, v = origin+z.real, w*z.imag
            old, pending = pending, request

    def test_stage_heat_seed(self):
        job = carriage()
        job["motion"].update(thermal=dict(capacity_J_K=.001,initial_K=300.,baths=dict(
            room=dict(temperature_K=310.,conductance_W_K=1.))),variation=dict(temperature_K=2.))
        last = solve(job)["motion"]["samples"][-1]
        self.assertAlmostEqual(last["variation"]["temperature_K"],2/np.e)
