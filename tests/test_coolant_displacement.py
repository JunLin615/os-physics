"""Tank volume closure and independent first law from physical states."""
import unittest

import numpy as np

from os_physics import coolant_waves
from test_coolant_vessel import vessel
from test_coolant_phases import hot
from test_coolant_tanks import circuit


def feedback():
    case = vessel()
    case["phases"]["tank_displacement"] = True
    return case


class Displacement(unittest.TestCase):
    def test_static(self):
        case = circuit()
        case["commands"][0].update(streams=[{}]*3, duration_s=.002)
        case["initial_mean_m3_s"] = [0.]*3
        case["phases"] = dict(hot()["phases"], tank_displacement=True)
        a, b = [r["jacket"]["tanks"] for r in coolant_waves.history(**case)]
        # First window is stagnant. Exact two-temperature relaxation at
        # frozen pressure precedes the common pressure adjustment.
        c = 5e-9*1004.5
        heat = 50*c/(1+c/4)*(-np.expm1(-.1*(1+c/4)))
        self.assertAlmostEqual(a["gas_Pa"][0], 1e5-.4*heat/1e-6, 8)
        self.assertEqual(a["mean"]["final_m3_s"], [0.]*3)
        self.assertLess(b["mean"]["final_m3_s"][0], 0.)
        case["tanks"][0]["capacity_m3"] = 1.001e-6
        with self.assertRaisesRegex(ValueError, "sealed cushion"):
            next(coolant_waves.history(**case))

    def test_terminal(self):
        # Single class, one stirred cell per line and a separate ambient
        # wall. Reconstruct every supply without reading a work or heat log.
        case = feedback()
        case["phases"]["relaxation_s_inv"] = [0., 0.]
        for spec in case["transport"]:
            spec.update(collision_m3_kg_s=0., max_step_s=.002)
        case["tanks"][0]["wall"].update(ambient_W_K=0.)
        case["tanks"][1]["wall"] = dict(case["tanks"][0]["wall"], liquid_W_K=0.,
                                           cushion_W_K=0., ambient_W_K=1.)
        p = np.array([1e5, 1.2e5, 1e5])
        v = np.ones(3)
        h = 1004.5*np.array([5*360, 3*370, 320])*1e-9
        line = np.zeros(3)
        pump = vent = work = 0.
        for r in coolant_waves.history(**case):
            j = r["jacket"]
            if not j:
                continue
            t = j["tanks"]
            dt = j["duration_s"]
            flow = np.array(t["mean"]["average_m3_s"])*1e6
            if r["command"] == 0:
                pump += dt*(1+.03*flow[0])
            vol = np.array(t["liquid_m3"])*1e6
            end = np.array(t["gas_Pa"])
            ad = p*((2-v)/(2-vol))**1.4
            decay = np.exp(-5*dt)
            for i, pipe in enumerate(case["pipes"]):
                a,b = pipe["ends"][::1 if flow[i]>=0 else -1]
                mid = (p[a]+p[b])/2
                tau = abs(flow[i])*dt
                sent = h[a]*tau/v[a]
                feed = sent*(mid/p[a])**(2/7)
                after = line[i]*decay*np.exp(-tau)
                if tau:
                    after += feed*(-np.expm1(-tau))/tau
                out = line[i]*decay+feed-after
                vent += (line[i]+after)*(1-decay)
                new = after*decay*((end[a]+end[b])/(2*mid))**(2/7)
                work += (feed-sent*(ad[a]/p[a])**(2/7)
                         +out*((ad[b]/mid)**(2/7)-1)+new-after*decay)
                line[i] = new
            p,v = end,vol
            h = 1004.5*np.sum(np.array(t["suspended_kg"])*t["class_K"],axis=1)
            np.testing.assert_allclose(t["suspended_m3"], h/(3.5*p),atol=1e-21)
            np.testing.assert_allclose(np.add(t["suspended_m3"],t["cushion_m3"]),
                                       (2-v)*1e-6,atol=1e-20)
            self.assertLess(abs(t["mean_error_J"]),1e-11)
        ambient = 10*(-np.expm1(-.008/.2))
        q = np.array(t["mean"]["final_m3_s"])*1e6
        kinetic = 5e-6*(q@q-1)+.0025*(t["mean"]["speed_m_s"][0]**2-.04)
        gas = (p@(2-v)-320000)*2.5e-6
        solid = 2*(j["temperature_K"][3]-325)+sum(.2*(w["wall_K"]-340)
                                                   for w in t["walls"] if w)
        liquid = 4*(v@np.subtract(t["liquid_K"],300)+sum(np.subtract(j["temperature_K"][:3],300)))
        pipe = sum(1004.5*np.sum(np.array(x["mixture"]["cell_kg"])*x["final_class_K"])
                   for x in j["transport"]["lines"])
        self.assertGreater(vent,0.)
        self.assertAlmostEqual(pipe,sum(line),13)
        self.assertAlmostEqual(gas+kinetic+solid+liquid+pipe+ambient+vent,pump+work,9)
