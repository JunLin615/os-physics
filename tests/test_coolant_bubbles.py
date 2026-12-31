"""Synthetic cooling tube, equal cells. No measurements."""
import json
import unittest
from math import exp, factorial

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_bubbles as gas, coolant_waves as waves
from test_coolant_waves import arrest


def tube():
    pipe = arrest(4)["pipes"][0]
    return dict(pipe=pipe, pressure_Pa=1e5, gas_K=300., gamma=1.4,
                gas_R_J_kgK=287., max_step_s=.01, collision_m3_kg_s=400.,
                separation_s_inv=[.1, 1.5], commands=[
                    dict(duration_s=1., flow_m3_s=5e-5, inlet_kg=[5e-8, 0.]),
                    dict(duration_s=.4, flow_m3_s=-5e-5, inlet_kg=[0., 0.])])


class Suspension(unittest.TestCase):
    def test_pulse(self):
        case = tube()
        case.update(initial_kg=[[1e-8,0.],[0.,0.],[0.,0.],[0.,0.]],
                    max_step_s=1., collision_m3_kg_s=0., separation_s_inv=[0.,0.])
        case["commands"][0]["inlet_kg"] = [0.,0.]
        r = next(gas.history(**case))
        expected = [1e-8*exp(-2)*2**i/factorial(i) for i in range(4)]
        np.testing.assert_allclose(np.array(r["mixture"]["cell_kg"])[:,0], expected, rtol=1e-13)
        self.assertAlmostEqual(r["outlet_kg"][0], 1e-8-sum(expected), 21)

    def test_reversal(self):
        case = tube()
        first, last = json.loads(json.dumps(list(gas.history(**case)), allow_nan=False))
        for r in (first,last):
            np.testing.assert_allclose(r["class_error_kg"], 0., atol=1e-20)
        self.assertEqual(last["outlet_end"],0)
        self.assertEqual(last["mixture"],next(gas.history(**dict(case,
            initial_kg=first["mixture"]["cell_kg"], commands=case["commands"][1:])))["mixture"])
        # Independent unsplit equations in nanograms (1e-12 kg), rates per s.
        y = np.zeros(8)
        for row, direction, t in ((first,1,1.),(last,-1,.4)):
            def rhs(_, y):
                cells = y.reshape(4,2)
                incoming = np.roll(cells, direction, axis=0)
                incoming[0 if direction == 1 else -1] = [25000.,0.] if direction == 1 else 0.
                change = 2*(incoming-cells)-[.1,1.5]*cells
                for a, b in zip(cells, change):
                    rate = 400*1e-12*a[0]**2/2.5e-5
                    b += [-rate,rate]
                return change.ravel()
            y = solve_ivp(rhs, (0,t), y, method="DOP853", atol=1e-11, rtol=1e-12).y[:,-1]
            np.testing.assert_allclose(np.ravel(row["mixture"]["cell_kg"]), y*1e-12, atol=2e-13,rtol=0)

    def test_frozen_wave(self):
        case = tube()
        r = next(gas.history(**case))
        job = arrest(4)
        job["pipes"][0]["mixture"] = r["mixture"]
        # Same nonuniform impedances via independent single-reach pipes.
        alpha = np.ravel(r["mixture"]["cell_kg"]).reshape(4,2).sum(axis=1)*0.861/2.5e-5
        other = arrest(1)
        other.update(junction_m3_Pa=[0.]*5, max_step_s=job["max_step_s"], pipes=[])
        other["commands"][0]["injection_m3_s"] = [1e-6,0.,0.,0.,0.]
        for i,a in enumerate(alpha):
            rho = 1000.+a*(1e5/86100.-1000.)
            beta = 1e-9+a*(1/140000.-1e-9)
            other["pipes"].append(dict(arrest(1)["pipes"][0], length_m=.25,
                ends=[i,i+1],density_kg_m3=rho,speed_m_s=(beta*rho)**-.5))
        for x,y in zip(waves.history(**job),waves.history(**other)):
            np.testing.assert_allclose(x["pipes"][0]["pressure_Pa"],y["junction_Pa"],atol=1e-9)
            self.assertLess(abs(x["energy_error_J"]),1e-18)

    def test_pickup(self):
        row = dict(duration_s=.5,gas_network=dict(lane_withdrawal_m3=[1e-5,0.],
                   bubbles=[dict(tank=0,screen_kg=1e-8)]))
        r = next(gas.history(**dict(tube(), commands=gas.pickup([row],0,.25))))
        self.assertEqual(r["inlet_kg"], [2.5e-9,0.])
        self.assertGreater(sum(r["coalesced_kg"]),0.)

    def test_dry_screen(self):
        dry = dict(duration_s=.1,gas_network=dict(lane_withdrawal_m3=[0.],
                   bubbles=[dict(tank=0,screen_kg=1.22e-24)]))
        wet = dict(duration_s=.1,gas_network=dict(lane_withdrawal_m3=[2e-6],
                   bubbles=[dict(tank=0,screen_kg=0.)]))
        a,b = gas.pickup([dry,wet],0,1.)
        self.assertEqual(a["pickup_held_kg"],1.22e-24)
        self.assertEqual(b["inlet_kg"],[1.22e-24,0.])

    def test_invalid(self):
        for kw in (dict(max_step_s=0.),dict(gamma=1.),dict(initial_kg=[[1.,0.]]*4),
                   dict(separation_s_inv=[0.,-1.])):
            with self.assertRaises(ValueError):
                next(gas.history(**dict(tube(),**kw)))
