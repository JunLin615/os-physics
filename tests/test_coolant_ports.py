"""Analytical hydraulic decay, signed tank feeds and first law."""
import json
import unittest

import numpy as np

from os_physics import coolant_waves
from test_coolant_inventory import filled
from test_coolant_tanks import circuit


def ports():
    return [dict(area_m2=1e-5, K_to_pipe=2., K_to_tank=3.),
            dict(area_m2=5e-6, K_to_pipe=.5, K_to_tank=1.)]


def ring(sign=-1):
    case = circuit()
    for t in case["tanks"]:
        t.update(liquid_K=300., suspended_kg=[0., 0.])
    case["initial_mean_m3_s"] = [sign*1e-5, 0., sign*1e-5]
    case["continuous_mean"] = dict(max_step_s=.0005, valves=[None]*3)
    case["commands"][0].update(duration_s=.004, streams=[dict(ports=ports()), {}, dict(ports=ports())])
    return case


def windows(case):
    return [r["jacket"] for r in coolant_waves.history(**case) if r["jacket"]]


def heating(j):
    t = j["tanks"]
    return 4*(1e6*np.dot(t["liquid_m3"], np.subtract(t["liquid_K"], 300.))
              +sum(np.subtract(j["temperature_K"], 300.)))


class Port(unittest.TestCase):
    def test_decay(self):
        for sign, weights in [(1, [2, 4, 4]), (-1, [3, 2, 1])]:
            case = ring(sign)
            original = json.dumps(case)
            rows = windows(case)
            self.assertEqual(original, json.dumps(case))
            # Balanced flow leaves all tank pressures equal, du/dt = -K u|u|/(2L).
            speed = sign/(1+.004*sum(weights)/.2)
            loss = .0005*(1-speed**2)
            impulse = .001*(speed-sign)
            state = rows[-1]["tanks"]
            self.assertAlmostEqual(state["mean"]["final_m3_s"][0]*1e5, speed, 12)
            self.assertAlmostEqual(heating(rows[-1]), 2*loss, 10)
            entries = [j["tanks"]["ports"] for j in rows]
            shares = np.array(weights)/sum(weights)
            np.testing.assert_allclose(np.sum([e["impulse_N_s"][0] for e in entries], axis=0),
                                       impulse*shares, rtol=1e-10)
            np.testing.assert_allclose(np.sum([e["fitting_J"][0]+[e["mixing_J"][0]]
                                               for e in entries], axis=0), loss*shares, rtol=1e-10)
            del case["continuous_mean"]
            j = windows(case)[0]
            mid = 2/(1+np.sqrt(1+.01*sum(weights)))
            self.assertAlmostEqual(j["tanks"]["mean"]["midpoint_m3_s"][0]*1e5, sign*mid, 12)
            self.assertAlmostEqual(heating(j), .001*(1-(2*mid-1)**2), 10)

    def test_reverse_supply(self):
        case = ring()
        del case["continuous_mean"], case["initial_mean_m3_s"]
        cmd = case["commands"][0]
        cmd.update(duration_s=.001, streams=[dict(flow_m3_s=-1e-5, ports=ports()),
                                             dict(flow_m3_s=0.), dict(flow_m3_s=0.)])
        j = windows(case)[0]
        t = j["tanks"]
        np.testing.assert_allclose(t["mixing_J"], [5e-6,0.,0.])
        self.assertAlmostEqual(t["liquid_m3"][0], 1.01e-6, 18)
        gas = .25*(.99**(-.4)+1.01**(-.4)-2)
        self.assertAlmostEqual(t["shaft_J"], gas+30e-6, 14)
        self.assertAlmostEqual(heating(j), 30e-6, 10)
        cmd["streams"][0]["ports"][1]["K_to_pipe"] = -1.
        with self.assertRaisesRegex(ValueError, "port area"):
            windows(case)

    def test_reversal(self):
        case = filled()
        for cmd in case["commands"]:
            cmd["streams"][1]["ports"] = ports()
        rows = windows(case)
        directions = set()
        for j in rows:
            t = j["tanks"]
            end = 1 if t["mean"]["average_m3_s"][1] > 0 else 2
            directions.add(end)
            self.assertGreater(t["mixing_J"][end], 0.)
            self.assertEqual(sum(t["mixing_J"]), t["mixing_J"][end])
            self.assertLess(abs(t["mean_error_J"]), 1e-11)
            self.assertLess(abs(j["phases"]["transport_error_J"]), 1e-11)
        self.assertEqual(directions, {1,2})

    def test_two_sided_stroke(self):
        for initial in [250., 400.]:
            case = filled()
            del case["continuous_mean"], case["tanks"][0]["wall"]
            case["initial_mean_m3_s"] = [0.]*3
            for t in case["tanks"]:
                t.update(suspended_kg=[0.,0.], liquid_K=300., gas_Pa=1e5)
            for p in case["pipes"][1:]:
                p["mixture"]["cell_kg"] = [[0.,0.]]*2
            case["transport"][0]["separation_s_inv"] = [0.,0.]
            case["phases"]["relaxation_s_inv"] = [1000.,0.]
            case["phases"]["pipe_class_K"][0] = [[initial, 300.]]*2
            case["jacket"].update(initial_K=[300.]*7, links=[])
            pair = ports()
            for p in pair:
                p["area_m2"] *= .01
            case["commands"] = [dict(injection_m3_s=[0.]*3, duration_s=.002,
                                     streams=[dict(ports=pair),{},{}])]
            j, = windows(case)
            t = j["tanks"]
            v = np.array(t["liquid_m3"])
            p = np.array(t["gas_Pa"])
            line = j["transport"]["lines"][0]
            left, right = v[[0,2]]-1e-6
            self.assertGreater(left*(300-initial), 0.)
            self.assertAlmostEqual(left/right, np.sqrt(2) if initial < 300 else 1., 10)
            self.assertAlmostEqual(line["face_mass_kg"][0], -left*1000, 16)
            self.assertAlmostEqual(line["face_mass_kg"][-1], right*1000, 16)
            wet = np.array(line["liquid_m3"])
            self.assertAlmostEqual(wet.sum()+left+right, 1e-6-287*7e-9*initial/1e5, 18)
            # Independently reconstruct stored thermal energy and external
            # work from endpoint states, including the adiabatic pressure step.
            liquid = 4e6*(v@np.subtract(t["liquid_K"],300.)
                          +wet@np.subtract(j["temperature_K"][:2],300.))
            cushion = (p@(2e-6-v)-.3)/.4
            bubbles = 1004.5e-9*np.array([5.,2.])@np.array(line["final_class_K"])[:,0]
            pressure = bubbles*(1-((p[0]+p[2])/2e5)**(-2/7))
            loss = (4 if left > 0 else 2)*5e16*(left/.002)**2*(abs(left)+abs(right))
            self.assertGreater(loss, 1e-10)
            self.assertAlmostEqual(j["phases"]["return_loss_work_J"], loss, 16)
            self.assertAlmostEqual(liquid+cushion+bubbles-1004.5*7e-9*initial,
                                   pressure+cushion+loss, 11)
