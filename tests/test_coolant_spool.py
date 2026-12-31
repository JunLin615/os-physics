"""Synthetic leaky spool, independent scaled-coordinate Radau reference."""
import json
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves
from os_physics.examples import _directory


def sample():
    return json.loads((_directory("study_inputs", "studies")/"coolant_waves.json").read_text())


def reference():
    # Independent mL, mL/s, kPa, mm and mm/s. Integrate direct tank volumes
    # and energy in microjoules, splitting the known upper stop and pump.
    def rhs(t, y):
        a,b,c,q,r,s,x,u,heat = y
        p0,p1,p2 = np.array([100.,120.,100.])/(2-y[:3])**1.4
        pump = 30-.6*q if on else 0.
        slip = q-.01*u
        aperture = 1+3*max(0.,(x-.15)/.35)
        dp = .5*slip*abs(slip)/aperture**2
        return [s-q,r,q-r-s,100*(p0-p2+pump-q-.1*q*abs(q)-dp),
                100*(p2-p1-.5*r),100*(p2-p0),u,2000*dp,1000*dp*slip]

    def hit(t, y):
        return .5-y[6]
    hit.terminal = True

    def step(a, b, state, event=None):
        sol = solve_ivp(rhs, (a, b), state, method="Radau", rtol=1e-10, atol=1e-12, events=event)
        assert sol.success
        return sol.t[-1], sol.y[:, -1]

    on = True
    when, state = step(0., .004, [1.,1.,1.,0.,1.,0.,.1,200.,0.], hit)
    state[7] *= -.5
    _, state = step(when, .004, state)
    on = False
    return when, step(.004, .008, state)[1]


class Spool(unittest.TestCase):
    def test_balance(self):
        when, exact = reference()
        result = coolant_waves.solve(**sample())
        json.dumps(result, allow_nan=False)
        rows = [r for r in result["history"] if r["jacket"]]
        tanks = [r["jacket"]["tanks"] for r in rows]
        mean = [t["mean"] for t in tanks]
        self.assertAlmostEqual(sum(r["jacket"]["duration_s"] for r in rows), .008, 14)
        self.assertAlmostEqual(next(r["time_s"] for r,m in zip(rows, mean) if m["hits"]), when, 10)
        for m,t in zip(mean,tanks):
            self.assertLess(max(map(abs,m["impulse_error_N_s"])), 1e-14)
            self.assertLess(max(map(abs,m["spool_error_N_s"])), 1e-14)
            self.assertLess(abs(t["liquid_error_kg"]), 1e-17)
            self.assertLess(abs(t["mean_error_J"]), 1e-12)
        end = mean[-1]
        volume = np.array(tanks[-1]["liquid_m3"])*1e6
        q = np.array(end["final_m3_s"])*1e6
        x, u = end["position_m"][0], end["speed_m_s"][0]
        throttle = sum(m["throttle_heat_J"][0] for m in mean)
        np.testing.assert_allclose(np.r_[volume,q,x*1e3,u*1e3,throttle*1e6],exact,atol=1e-7,rtol=2e-7)
        # Direct first law from final temperatures, compression, liquid and spool speed.
        thermal = 4*(np.dot(volume,np.subtract(tanks[-1]["liquid_K"],300.))+
                     sum(np.subtract(rows[-1]["jacket"]["temperature_K"],300.)))
        gas = np.dot([.25,.30,.25],(2-volume)**(-.4)-1)
        kinetic = 5e-6*(q@q-1)+.0025*(u*u-.04)
        self.assertAlmostEqual(thermal+gas+kinetic,sum(t["shaft_J"] for t in tanks),9)

    def test_reversal_transport(self):
        case = sample()
        case["continuous_mean"]["valves"] = [None]*3
        case["commands"] = case["commands"][:1]
        case["commands"][0]["duration_s"] = .002
        case["tanks"][2]["suspended_kg"] = [1e-9,0.]
        rows = [r["jacket"] for r in coolant_waves.history(**case) if r["jacket"]]
        forward = reverse = 0.
        for row in rows:
            flow = row["tanks"]["mean"]["average_m3_s"][1]
            feed = row["transport"]["lines"][1]["inlet_kg"][0]
            self.assertGreater(feed,0.)
            if flow > 0:
                self.assertEqual(reverse,0.)
                forward += flow*row["duration_s"]
            else:
                reverse -= flow*row["duration_s"]
        self.assertGreater(forward,0.)
        self.assertGreater(reverse,forward)
        self.assertAlmostEqual(1e-6+forward-reverse,rows[-1]["tanks"]["liquid_m3"][1],18)

    def test_initial_impact_hold_release(self):
        case = sample()
        valve = case["continuous_mean"]["valves"][0]
        valve.update(position_m=0.,speed_m_s=-.2,restitution=0.)
        for cmd,f in zip(case["commands"],[-1.,.1]):
            cmd["streams"][0]["actuator_N"] = f
        rows = [r["jacket"]["tanks"] for r in coolant_waves.history(**case) if r["jacket"]]
        self.assertEqual(rows[0]["mean"]["position_m"][0],0.)
        self.assertAlmostEqual(rows[0]["mean"]["stop_heat_J"][0],1e-4,15)
        self.assertGreater(rows[-1]["mean"]["position_m"][0],0.)
        self.assertLess(max(abs(t["mean_error_J"]) for t in rows),1e-12)
        self.assertLess(max(abs(t["mean"]["spool_error_N_s"][0]) for t in rows),1e-14)
        valve["leak_m2"] = 0.
        with self.assertRaisesRegex(ValueError, "positive areas"):
            coolant_waves.solve(**case)

    def test_simultaneous_stops(self):
        case = sample()
        case["pipes"][1]["ends"] = [0,2]
        case["initial_mean_m3_s"][1] = 0.
        case["continuous_mean"]["valves"][1] = case["continuous_mean"]["valves"][0]
        for cmd in case["commands"]:
            cmd["streams"][1] = cmd["streams"][0]
        rows = [r["jacket"]["tanks"]["mean"] for r in coolant_waves.history(**case) if r["jacket"]]
        self.assertEqual([len(m["hits"]) for m in rows if m["hits"]], [2])
        self.assertAlmostEqual(*rows[-1]["position_m"][:2], places=13)

    def test_repeated_bounce(self):
        case = sample()
        for cmd in case["commands"]:
            cmd["streams"][0]["actuator_N"] = 1.
        rows = [r["jacket"]["tanks"] for r in coolant_waves.history(**case) if r["jacket"]]
        hits = [hit for t in rows for hit in t["mean"]["hits"]]
        self.assertGreater(len(hits),10)
        self.assertEqual(hits[-1]["after_m_s"],0.)
        self.assertEqual(rows[-1]["mean"]["speed_m_s"][0],0.)
        self.assertLess(max(abs(t["mean_error_J"]) for t in rows),1e-12)
