"""Synthetic independent terminal inventories, flow reversal and pressure law."""
import json
import unittest

import numpy as np

from os_physics import coolant_waves
from test_coolant_spool import sample
from test_coolant_tanks import circuit


def hot():
    case = sample()
    case["phases"] = dict(tank_class_K=[[360,365],[370,375],[320,330]],
                          pipe_class_K=[[[320,330]]]*3, relaxation_s_inv=[100,50])
    case["tanks"][2]["suspended_kg"] = [1e-9,0.]
    for line in case["transport"]:
        line.update(separation_s_inv=[10.,20.], collision_m3_kg_s=1e5)
    case["jacket"].update(initial_K=[300.]*3+[325.], capacity_J_K=[4.]*3+[2.],
                          power_W=[0.]*4, reference_K=[300.]*4, log_drag_per_K=[0.]*4,
                          links=[[0,3,20.]])
    return case


class Phases(unittest.TestCase):
    def test_wall_and_reverse(self):
        result = coolant_waves.solve(**hot())
        json.dumps(result, allow_nan=False)
        rows = [r["jacket"] for r in result["history"] if r["jacket"]]
        forward = reverse = False
        upstream = np.array([360.,370.,320.])
        pressure = np.array([100.,120.,100.])
        cp = 287*3.5
        for row in rows:
            self.assertLess(abs(row["phases"]["transport_error_J"]),3e-12)
            state = row["tanks"]
            flow = state["mean"]["average_m3_s"][1]
            if flow > 0:
                forward = True
                self.assertFalse(reverse)
                a = 2
            else:
                reverse = True
                a = 1
            line = row["transport"]["lines"][1]
            expected = upstream[a]*(np.mean(pressure[1:])/pressure[a])**(2/7)
            self.assertAlmostEqual(line["exchange"]["inlet_J"][0]/cp/line["inlet_kg"][0],
                                   expected,10)
            upstream = np.array(state["class_K"])[:,0]
            pressure = np.array(state["gas_Pa"])
        self.assertTrue(forward and reverse)
        # Start and end inventories only. Include wall energy, liquid, suspended
        # enthalpy, cushion compression and two mechanical kinetic energies.
        v = np.array(state["liquid_m3"])*1e6
        q = np.array(state["mean"]["final_m3_s"])*1e6
        u = state["mean"]["speed_m_s"][0]
        fluid = 4*(v@np.subtract(state["liquid_K"],300.)+
                   sum(np.subtract(row["temperature_K"][:3],300.)))
        wall = 2*(row["temperature_K"][3]-325.)
        self.assertLess(wall, -1.)
        gas = np.sum(np.array(state["suspended_kg"])*state["class_K"])
        for line in row["transport"]["lines"]:
            gas += np.sum(np.array(line["mixture"]["cell_kg"])*line["final_class_K"])
        gas = cp*(gas-1e-9*(5*360+3*370+320))
        cushion = np.dot([.25,.30,.25],(2-v)**(-.4)-1)
        kinetic = 5e-6*(q@q-1)+.0025*(u*u-.04)
        supply = sum(b["tanks"]["shaft_J"]+b["phases"]["pressure_work_J"] for b in rows)
        vent = sum(b["phases"]["separated_J"] for b in rows)
        self.assertGreater(vent,0.)
        self.assertAlmostEqual(fluid+wall+gas+cushion+kinetic+vent,supply,9)

    def test_retained_pressure(self):
        case = circuit()
        case["phases"] = hot()["phases"]
        case["phases"]["relaxation_s_inv"] = [0.,0.]
        case["commands"][0]["duration_s"] = .001
        case["commands"][0]["streams"][2]["flow_m3_s"] = 0.
        state = next(coolant_waves.history(**case))["jacket"]["tanks"]
        self.assertAlmostEqual(state["class_K"][0][0],360/1.01**.4,11)

    def test_invalid(self):
        case = hot()
        case["jacket"]["capacity_J_K"][1] = 5.
        with self.assertRaisesRegex(ValueError, "capacity"):
            next(coolant_waves.history(**case))
        case = hot()
        case["phases"]["tank_class_K"][0][0] = 1e6
        with self.assertRaisesRegex(ValueError, "exhausts"):
            next(coolant_waves.history(**case))
