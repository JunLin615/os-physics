"""Synthetic tank wall and cushion heat with independent terminal inventories."""
import json
import unittest

import numpy as np

from os_physics import coolant_waves
from test_coolant_phases import hot
from test_coolant_tanks import circuit


def vessel():
    case = hot()
    case["tanks"][0]["wall"] = dict(
        capacity_J_K=.2, initial_K=340., cushion_K=300., ambient_K=290.,
        liquid_W_K=12., cushion_W_K=.3, ambient_W_K=1.)
    case["commands"][0]["streams"][0]["pump_curve"] = [[q,30000.,1.] for q in (-1e-4,1e-4)]
    return case


class Vessel(unittest.TestCase):
    def test_static(self):
        case = circuit()
        wall = case["tanks"][0]["wall"] = vessel()["tanks"][0]["wall"]
        wall.update(liquid_W_K=0., ambient_W_K=0.)
        case["commands"][0]["streams"] = [dict(flow_m3_s=0.)]*3
        state = coolant_waves.solve(**case)["history"][-1]["jacket"]["tanks"]
        cv = .25/300
        gap = 40*np.exp(-.02*.3*(5+1/cv))
        gas = (.2*(340-gap)+cv*300)/(.2+cv)
        self.assertAlmostEqual(state["walls"][0]["cushion_K"], gas, 10)
        self.assertAlmostEqual(state["walls"][0]["wall_K"], gas+gap, 10)
        self.assertAlmostEqual(state["gas_Pa"][0]/1e5, gas/300, 11)
        self.assertAlmostEqual(state["compliance_m3_Pa"][0]*1.4e11, 300/gas, 11)
        self.assertIsNone(state["walls"][1])

    def test_flow_feedback(self):
        case = circuit()
        case["commands"][0]["streams"] = [{} for _ in range(3)]
        case["initial_mean_m3_s"] = [0.]*3
        case["tanks"][0]["wall"] = vessel()["tanks"][0]["wall"]
        a,b = (r["jacket"]["tanks"] for r in coolant_waves.solve(**case)["history"][:2])
        self.assertEqual(a["mean"]["final_m3_s"], [0.]*3)
        self.assertGreater(a["gas_Pa"][0], 1e5)
        self.assertGreater(b["mean"]["final_m3_s"][0], 0.)
        self.assertLess(abs(b["mean_error_J"]), 1e-13)

    def test_terminal(self):
        result = coolant_waves.solve(**vessel())
        json.dumps(result, allow_nan=False)
        rows = [r["jacket"] for r in result["history"] if r["jacket"]]
        walls = [r["tanks"]["walls"][0] for r in rows]
        self.assertEqual(sum(w["duration_s"] > 0 for w in walls),4)
        self.assertAlmostEqual(sum(w["duration_s"] for w in walls),.008,14)
        self.assertLess(max(abs(w["error_J"]) for w in walls),1e-12)
        self.assertLess(max(abs(r["phases"]["transport_error_J"]) for r in rows),5e-12)
        self.assertLess(max(abs(r["tanks"]["mean_error_J"]) for r in rows),1e-11)
        end = rows[-1]
        t = end["tanks"]
        # mL, kPa, K. Derive cushion energy from PV, work from pumped
        # volume and fixed head, and all mechanical stores from speeds.
        v = np.array(t["liquid_m3"])*1e6
        cushion = (np.dot(np.array(t["gas_Pa"])*.001, 2-v)-320)*.0025
        q = np.array(t["mean"]["final_m3_s"])*1e6
        u = t["mean"]["speed_m_s"][0]
        kinetic = 5e-6*(q@q-1)+.0025*(u*u-.04)
        water = 4*(v@np.subtract(t["liquid_K"],300.)+
                   sum(np.subtract(end["temperature_K"][:3],300.)))
        solid = 2*(end["temperature_K"][3]-325.)+.2*(walls[-1]["wall_K"]-340.)
        gas = np.sum(np.array(t["suspended_kg"])*t["class_K"])
        for line in end["transport"]["lines"]:
            gas += np.sum(np.array(line["mixture"]["cell_kg"])*line["final_class_K"])
        gas = 1004.5*(gas-1e-9*(5*360+3*370+320))
        pump = .004+30000*sum(r["jacket"]["duration_s"]*
                              r["jacket"]["tanks"]["mean"]["average_m3_s"][0]
                              for r in result["history"] if r["jacket"] and r["command"] == 0)
        vent = sum(r["phases"]["separated_J"] for r in rows)
        correction = sum(r["phases"]["pressure_work_J"] for r in rows)
        ambient = sum(w["to_ambient_J"] for w in walls)
        self.assertGreater(ambient,0.)
        self.assertAlmostEqual(cushion+kinetic+water+solid+gas+vent+ambient,pump+correction,9)

    def test_invalid(self):
        case = vessel()
        case["tanks"][0]["wall"]["ambient_W_K"] = -1.
        with self.assertRaisesRegex(ValueError,"conductances"):
            next(coolant_waves.history(**case))
