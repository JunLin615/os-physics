"""Independent balances for a synthetic displaced circuit."""
import json
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves
from test_coolant_displacement import feedback


def filled():
    case = feedback()
    case["phases"].update(pipe_displacement=True, relaxation_s_inv=[0., 0.],
                          pipe_class_K=[[[335., 300.], [310., 300.]]]*3)
    for p, spec in zip(case["pipes"], case["transport"]):
        p.update(cells=2)
        p["mixture"]["cell_kg"] = [[5e-9, 0.], [2e-9, 0.]]
        spec.update(collision_m3_kg_s=0., max_step_s=.003)
    case["jacket"].update(nodes=[[0,1],[2,3],[4,5]], initial_K=[300.,320.]*3+[325.],
                          capacity_J_K=[2.]*7, power_W=[0.]*7,
                          reference_K=[300.]*7, log_drag_per_K=[0.]*7)
    case["tanks"][0]["wall"].update(ambient_W_K=0.)
    return case


class Inventory(unittest.TestCase):
    def test_loop(self):
        case = filled()
        p = np.array([1e5, 1.2e5, 1e5])
        v = np.full(3, 1e-6)
        h = 1004.5e-9*np.array([5*360, 3*370, 320])
        pipe = np.tile(1004.5e-9*np.array([5*335, 2*310]), (3,1))
        initial = pipe.sum()
        wet = .5e-6-pipe/(3.5*np.array([[1e5],[1.1e5],[1e5]]))
        total = v.sum()+wet.sum()
        start = 4e6*20*wet[:,1].sum()
        mass = wet*1000+np.array([5e-9, 2e-9])
        kinetic = .5*mass[1].sum()*.01
        work = vent = pump = carry = 0.
        for r in coolant_waves.history(**case):
            j = r["jacket"]
            if not j:
                continue
            json.dumps(j, allow_nan=False)
            dt = j["duration_s"]
            t = j["tanks"]
            flow = np.array(t["mean"]["average_m3_s"])
            speed = np.array(t["mean"]["final_m3_s"])/1e-5
            if not r["command"]:
                pump += dt*(1+30000*flow[0])
            stroke = v.copy()
            for q, spec in zip(flow, case["pipes"]):
                a,b = spec["ends"]
                stroke[a] -= q*dt
                stroke[b] += q*dt
            ad = p*((2e-6-v)/(2e-6-stroke))**1.4
            end = np.array(t["gas_Pa"])
            vol = np.array(t["liquid_m3"])
            before = end*((2e-6-vol)/(2e-6-stroke))**1.4
            work += (end@(2e-6-vol)-before@(2e-6-stroke))/.4
            for i, line in enumerate(j["transport"]["lines"]):
                q = flow[i]
                order = slice(None,None,1 if q >= 0 else -1)
                a,b = case["pipes"][i]["ends"][order]
                mid = .5*(p[a]+p[b])
                sent = abs(q)*dt*h[a]/v[a]
                feed = sent*(mid/p[a])**(2/7)
                rate = abs(q)*dt/wet[i,order]
                # Independent two-cell ODE in normalized time with outlet meter.
                def rhs(time, y):
                    f,g = rate*y[:2]
                    return [feed-f, f-g, g]
                decay = np.exp(-5*dt)
                y = solve_ivp(rhs,(0.,1.),np.r_[pipe[i,order]*decay,0.],
                              rtol=1e-12,atol=1e-16).y[:,-1]
                vent += (pipe[i].sum()+sum(y[:2]))*(1-decay)
                ratio = (.5*(end[a]+end[b])/mid)**(2/7)
                pipe[i] = y[:2][order]*decay*ratio
                work += (feed-sent*(ad[a]/p[a])**(2/7)+y[2]*((ad[b]/mid)**(2/7)-1)
                         +sum(y[:2])*decay*(ratio-1))
                gas = np.array(line["mixture"]["cell_kg"])[:,0]
                np.testing.assert_allclose(pipe[i], gas*1004.5*np.array(line["final_class_K"])[:,0],
                                           rtol=1e-11, atol=1e-16)
                wet[i] = .5e-6-pipe[i]/(3.5*.5*(end[a]+end[b]))
                np.testing.assert_allclose(line["capacity_J_K"], 4e6*wet[i], rtol=1e-12)
                change = gas+1000*wet[i]-mass[i]
                carry += .5*speed[i]**2*sum(change)
                np.testing.assert_allclose(-np.diff(line["face_momentum_N_s"])
                                           -line["vent_momentum_N_s"],speed[i]*change,atol=1e-18)
                mass[i] += change
            p,v = end,vol
            self.assertAlmostEqual(v.sum()+wet.sum(),total,18)
            h = 1004.5*np.sum(np.array(t["suspended_kg"])*t["class_K"],axis=1)
        gas = (p@(2e-6-v)-.32)/.4+pipe.sum()-initial
        motion = .5*mass.sum(axis=1)@speed**2-kinetic+.0025*(t["mean"]["speed_m_s"][0]**2-.04)
        liquid = 4e6*(v@np.subtract(t["liquid_K"],300)+wet.ravel()@np.subtract(j["temperature_K"][:6],300))-start
        wall = .2*(t["walls"][0]["wall_K"]-340)+2*(j["temperature_K"][6]-325)
        self.assertGreater(abs(carry),1e-8)
        self.assertAlmostEqual(gas+motion+liquid+wall+vent,pump+work+carry,9)

    def test_midpoint(self):
        case = filled()
        del case["continuous_mean"]
        case["commands"][0].update(duration_s=.001, streams=[{}]*3)
        case["commands"] = case["commands"][:1]
        j = next(coolant_waves.history(**case))["jacket"]
        m = j["tanks"]["mean"]
        self.assertAlmostEqual(m["impulse_N_s"][1],
                               (m["final_m3_s"][1]-1e-6)*9940191.363636365e-5,14)
        case["phases"]["tank_displacement"] = False
        with self.assertRaisesRegex(ValueError,"tank_displacement"):
            next(coolant_waves.history(**case))
