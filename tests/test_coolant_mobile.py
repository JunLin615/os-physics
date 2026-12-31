"""Synthetic reverse feed, free valve and staggered kinetic audit."""
from copy import deepcopy
import json
import unittest

import numpy as np

from test_coolant_cells import trapped
from test_coolant_ports import ring, windows


def mobile():
    case = trapped()
    valve = dict(position_m=.0005, speed_m_s=.01, piston_m2=1e-5, port_m2=1e-5,
                 travel_m=.001, leak_m2=1e-6, mass_kg=.001)
    case["cell_carrier"] = dict(mobile=case["cell_carrier"], valves=[valve])
    case["commands"][0]["streams"][0]["actuator_N"] = .1
    return case


def columns(wet, bubbles):
    mass = 1000*wet+bubbles.sum(axis=1)
    return .5*np.array([mass[0], mass.sum(), mass[1]])


class Mobile(unittest.TestCase):
    def test_reverse(self):
        case = mobile()
        original = json.dumps(case)
        mass = 2e-8*np.eye(2)
        gas = np.array([310., 280.])
        wet = .5e-6-2e-8*287*gas/1e5
        initial = dual = columns(wet, mass)
        speed = np.full(3, -.2)
        piston = .01
        work = 0.
        for j in windows(case):
            json.dumps(j, allow_nan=False)
            line, = j["transport"]["lines"]
            tank = j["tanks"]
            mix = line["mixture"]
            valve = line["valve"]
            dt = j["duration_s"]
            flow = np.array(line["midpoint_m3_s"])
            self.assertLess(max(flow), 0.)
            carried = np.vstack([mass, [0., 0.]])*(dt*flow[:, None]/.5e-6)
            np.testing.assert_allclose(line["face_gas_kg"], carried, atol=1e-25)
            heated = gas+.4*np.array(line["heat_to_gas_J"])/(287*mass.sum(axis=1))
            enthalpy = carried.sum(axis=1)*np.r_[heated, 0.]*287*3.5
            np.testing.assert_allclose(line["gas_enthalpy_J"], enthalpy, rtol=1e-12)
            mass = mass-np.diff(carried, axis=0)
            np.testing.assert_allclose(mix["cell_kg"], mass, atol=1e-23)
            np.testing.assert_allclose(mass.sum(axis=0)+np.sum(tank["captured_kg"], axis=0),
                                       [2e-8]*2, rtol=1e-13)
            gas = np.array(mix["gas_K"])
            wet = .5e-6-mass.sum(axis=1)*287*gas/mix["pressure_Pa"]
            after = columns(wet, mass)
            np.testing.assert_allclose(line["dual_mass_kg"], after, rtol=1e-13)
            new = np.array(line["final_m_s"])
            mid = flow/1e-5
            flux = np.array(line["face_mass_kg"])
            cross = .5*(flux[1:]+flux[:-1])
            advected = -np.diff(np.r_[flux[0]*mid[0], cross*mid[1:], 0.])
            np.testing.assert_allclose(after*new-dual*speed, advected+line["impulse_N_s"],
                                       atol=2e-18, rtol=0)
            # Reconstruct power with the variable-mass cross term.
            kinetic = mid*(after*new-dual*speed)-.5*mid**2*(after-dual)
            np.testing.assert_allclose(line["kinetic_change_J"], kinetic, atol=1e-19)
            u = .5*(piston+valve["speed_m_s"])
            self.assertAlmostEqual(.001*(valve["speed_m_s"]-piston),
                                   dt*(.1+1e-5*valve["drop_Pa"]), 16)
            self.assertAlmostEqual(valve["heat_J"], dt*(flow[0]-1e-5*u)*valve["drop_Pa"], 17)
            work += dt*(.1*u-5000*flow[0])
            dual, speed, piston = after, new, valve["speed_m_s"]
            v = np.array(tank["liquid_m3"])
            liquid = 4e6*(v@np.subtract(tank["liquid_K"], 300.)
                          +wet@np.subtract(j["temperature_K"], 300.))
            cushion = (np.dot(tank["gas_Pa"], 2e-6-v)-.2)/.4
            gas_change = 287/.4*(mass.sum(axis=1)@gas-2e-8*590)
            motion = .5*(after@new**2-.04*initial.sum()+.001*(piston**2-.01**2))
            self.assertAlmostEqual(work, liquid+cushion+gas_change+motion, 10)
            self.assertLess(abs(j["cell_carrier"]["mechanical_error_J"]), 1e-14)
        self.assertEqual(json.dumps(case), original)
        self.assertGreater(abs(dual[0]-initial[0]), 1e-8)

    def test_clear_cell(self):
        case = mobile()
        case["pipes"][0]["mixture"]["cell_kg"][0] = [0., 0.]
        case["cell_carrier"]["mobile"][0]["exchange_W_K"][0] = 0.
        j = windows(case)[0]
        line, = j["transport"]["lines"]
        self.assertGreater(line["void_fraction"][0], 0.)
        self.assertEqual(j["tanks"]["captured_kg"][0], [0., 0.])
        self.assertLess(abs(j["cell_carrier"]["energy_error_J"]), 1e-10)

    def test_ring(self):
        # Each stirred tank removes incoming momentum and sends stationary
        # liquid. In the pure liquid limit with equal pipes du/dt = -u|u|/L.
        for sign in (-1, 1):
            case = ring(sign)
            del case["continuous_mean"]
            case["commands"][0]["streams"] = [{}, {}, {}]
            case["cell_carrier"] = dict(mobile=[
                dict(pressure_Pa=[1e5], gas_K=[300.], face_m3_s=[q,q], exchange_W_K=[0.])
                for q in case.pop("initial_mean_m3_s")])
            errors = []
            for dt in [.001, .0005, .00025]:
                case["jacket"]["max_step_s"] = dt
                j = windows(case)[-1]
                a, b, c = j["transport"]["lines"]
                np.testing.assert_allclose(a["final_m_s"], c["final_m_s"], atol=1e-13)
                np.testing.assert_allclose(b["final_m_s"], 0., atol=1e-13)
                errors.append(abs(a["final_m_s"][0]-sign/1.04))
            self.assertLess(errors[-1], errors[0]/14)

    def test_reversal(self):
        case = mobile()
        rev = deepcopy(case["commands"][0])
        rev["duration_s"] = .002
        rev["streams"][0].update(pump_rise_Pa=25000., actuator_N=-.2)
        case["commands"].append(rev)
        speeds = []
        for dt in [1e-4, 5e-5, 2.5e-5]:
            case["jacket"]["max_step_s"] = dt
            rows = windows(case)
            line, = rows[-1]["transport"]["lines"]
            self.assertLess(max(rows[0]["transport"]["lines"][0]["final_m_s"]), 0.)
            self.assertGreater(min(line["final_m_s"]), 0.)
            self.assertTrue(np.all(np.asarray(rows[-1]["tanks"]["captured_kg"]) > 0))
            self.assertLess(max(abs(j["cell_carrier"]["energy_error_J"]) for j in rows), 1e-10)
            speeds.append(np.array(line["final_m_s"]))
        self.assertLess(np.linalg.norm(speeds[2]-speeds[1]), np.linalg.norm(speeds[1]-speeds[0]))

    def test_reject(self):
        case = mobile()
        case["cell_carrier"]["valves"][0]["position_m"] = .001
        with self.assertRaisesRegex(ValueError, "travel"):
            windows(case)
        del case["cell_carrier"]["valves"]
        with self.assertRaisesRegex(ValueError, "actuator"):
            windows(case)
