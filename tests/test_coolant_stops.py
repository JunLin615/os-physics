"""Synthetic hard stops, reservoir withdrawal and impulse accounting."""

from copy import deepcopy
import json
import unittest

import numpy as np

from test_coolant_mobile import mobile, windows


def returning():
    case = mobile()
    case["cell_carrier"].update(cushion_kg=[1e-6, 1e-6])
    case["tanks"][1]["suspended_kg"] = [1e-8, 2e-8]
    case["cell_carrier"]["valves"][0].update(
        restitution=.5, capture_m_s=.01, position_m=.000999, speed_m_s=.1)
    return case


class Stops(unittest.TestCase):
    def test_stroke(self):
        # Negligible piston area isolates constant external acceleration.
        for direction in (1, -1):
            case = returning()
            valve = case["cell_carrier"]["valves"][0]
            x = .000999 if direction == 1 else .000001
            valve.update(position_m=x, speed_m_s=.1*direction, piston_m2=1e-18)
            command = case["commands"][0]
            command.update(duration_s=5e-5)
            command["streams"][0].update(actuator_N=.1*direction)
            row, = windows(case)
            event, = row["cell_carrier"]["impacts"]
            incoming = np.sqrt(.1**2+2*100*1e-6)
            hit = (incoming-.1)/100
            self.assertAlmostEqual(event["offset_s"], hit, 15)
            self.assertAlmostEqual(event["before_m_s"], incoming*direction, 13)
            self.assertAlmostEqual(event["after_m_s"], -.5*direction*incoming, 13)
            self.assertAlmostEqual(event["heat_J"], .5*.001*.75*incoming**2, 16)
            state = row["transport"]["lines"][0]["valve"]
            elapsed = 5e-5-hit
            self.assertAlmostEqual(state["position_m"], event["position_m"]+
                                   direction*elapsed*(50*elapsed-.5*incoming), 16)
            self.assertAlmostEqual(state["support_N_s"], .001*1.5*direction*incoming, 15)
            self.assertAlmostEqual(state["actuator_J"], direction*.1*(state["position_m"]-x), 16)

    def test_release(self):
        case = returning()
        case["cell_carrier"]["valves"][0].update(position_m=0., speed_m_s=-.1, capture_m_s=.05)
        cmd = case["commands"][0]
        cmd.update(duration_s=5e-5)
        cmd["streams"][0].update(actuator_N=-.3)
        rev = deepcopy(cmd)
        rev["streams"][0].update(actuator_N=.3)
        case["commands"].append(rev)
        stop, lift = windows(case)
        event, = stop["cell_carrier"]["impacts"]
        self.assertEqual(event["offset_s"], 0.)
        self.assertEqual(event["after_m_s"], 0.)
        state = stop["transport"]["lines"][0]["valve"]
        self.assertTrue(state["held"])
        self.assertEqual(state["position_m"], 0.)
        self.assertAlmostEqual(state["impact_J"], 5e-6, 16)
        self.assertAlmostEqual(state["support_N_s"], -.0001+5e-5*(-.3+1e-5*state["drop_Pa"]), 15)
        self.assertGreater(lift["transport"]["lines"][0]["valve"]["position_m"], 0.)
        self.assertLess(abs(stop["cell_carrier"]["energy_error_J"]), 1e-10)

    def test_return(self):
        case = returning()
        cmd = deepcopy(case["commands"][0])
        cmd["duration_s"] = .002
        cmd["streams"][0].update(pump_rise_Pa=25000., actuator_N=-.2)
        case["commands"].append(cmd)
        original = json.dumps(case)
        old_mass = np.array([[0., 0.], [1e-8, 2e-8]])
        v = np.full(2, 1e-6)
        speed = .1
        signs = set()
        for index, j in enumerate(windows(case)):
            json.dumps(j, allow_nan=False)
            audit = j["cell_carrier"]
            line, = j["transport"]["lines"]
            parts = audit.get("segments", [dict(lines=[line], tanks=j["tanks"], duration_s=j["duration_s"])])
            for part in parts:
                segment, = part["lines"]
                tanks = part["tanks"]
                carried = np.array(segment["face_gas_kg"])
                q = np.array(segment["midpoint_m3_s"])
                signs.add(np.sign(q[0]))
                bubbles = (2e-6-v)*old_mass.sum(axis=1)/(1e-6+old_mass.sum(axis=1))
                for i, face in ((0, 0), (1, -1)):
                    if q[face]*(1-2*i) > 0:
                        expected = q[face]*part["duration_s"]*old_mass[i]/(v[i]+bubbles[i])
                        np.testing.assert_allclose(carried[face], expected, atol=1e-25)
                old_mass += [-carried[0], carried[-1]]
                np.testing.assert_allclose(tanks["suspended_kg"], old_mass, atol=1e-25)
                np.testing.assert_allclose(old_mass.sum(axis=0)+np.sum(segment["mixture"]["cell_kg"], axis=0),
                                           [3e-8, 4e-8], rtol=1e-13)
                v = np.array(tanks["liquid_m3"])
                np.testing.assert_allclose(287*(1e-6+old_mass.sum(axis=1))*tanks["gas_K"],
                                           (2e-6-v)*tanks["gas_Pa"], rtol=1e-13)
            valve = line["valve"]
            force = .1 if index < 20 else -.2
            self.assertAlmostEqual(.001*(valve["speed_m_s"]-speed)+valve["support_N_s"],
                                   j["duration_s"]*(force+1e-5*valve["drop_Pa"]), 14)
            speed = valve["speed_m_s"]
            self.assertLess(abs(audit["energy_error_J"]), 1e-10)
            self.assertLess(abs(audit["mechanical_error_J"]), 1e-14)
        self.assertEqual(signs, {-1, 1})
        self.assertEqual(original, json.dumps(case))

    def test_returns_before_endpoint(self):
        # Without a stop the stroke would return to the starting position.
        case = returning()
        case["cell_carrier"]["valves"][0].update(
            position_m=.000999, piston_m2=1e-18, restitution=1., capture_m_s=0.)
        case["commands"][0].update(duration_s=5e-5, streams=[dict(actuator_N=-4.)])
        row, = windows(case)
        event, = row["cell_carrier"]["impacts"]
        self.assertAlmostEqual(event["offset_s"], (.1-np.sqrt(.01-.008))/4000, 15)
        self.assertEqual(event["heat_J"], 0.)
        self.assertLess(row["transport"]["lines"][0]["valve"]["position_m"], .000999)

    def test_simultaneous(self):
        from test_coolant_ports import ring
        case = ring()
        del case["continuous_mean"]
        valve = returning()["cell_carrier"]["valves"][0]
        valve.update(piston_m2=1e-18, restitution=0.)
        case["cell_carrier"] = dict(
            valves=[valve, None, valve],
            mobile=[dict(pressure_Pa=[1e5], gas_K=[300.], face_m3_s=[q,q], exchange_W_K=[0.])
                    for q in case.pop("initial_mean_m3_s")])
        case["commands"][0].update(duration_s=5e-5, streams=[dict(actuator_N=.1), {}, dict(actuator_N=.1)])
        row, = windows(case)
        events = row["cell_carrier"]["impacts"]
        self.assertEqual([e["pipe"] for e in events], [0,2])
        self.assertEqual(events[0]["offset_s"], events[1]["offset_s"])
        self.assertEqual(len(row["cell_carrier"]["segments"]), 2)
        self.assertLess(abs(row["cell_carrier"]["energy_error_J"]), 1e-10)

    def test_reject(self):
        case = returning()
        case["cell_carrier"]["valves"][0].update(restitution=1.1)
        with self.assertRaisesRegex(ValueError, "restitution"):
            windows(case)
        case = returning()
        case["cell_carrier"]["cushion_kg"][1] = 0.
        with self.assertRaisesRegex(ValueError, "positive"):
            windows(case)
