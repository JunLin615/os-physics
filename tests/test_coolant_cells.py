"""Independent inventories and a reversible trapped-pocket circuit."""
import json
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves
from test_coolant_ports import ports, windows
from test_coolant_tanks import circuit


def trapped():
    a = circuit()
    a["tanks"] = a["tanks"][:2]
    for t in a["tanks"]:
        t.update(suspended_kg=[0., 0.])
    a["junction_m3_Pa"] = [0., 0.]
    a["pipes"] = a["pipes"][:1]
    a["pipes"][0].update(ends=[0,1], cells=2)
    a["pipes"][0]["mixture"]["cell_kg"] = [[2e-8,0.],[0.,2e-8]]
    a["transport"] = a["transport"][:1]
    a["jacket"].update(nodes=[[0,1]], max_step_s=.00005, initial_K=[300.,300.],
                       capacity_J_K=[2.,2.], power_W=[0.,0.], reference_K=[300.]*2,
                       log_drag_per_K=[0.,0.])
    a["cell_carrier"] = [dict(pressure_Pa=[1e5]*2, gas_K=[310.,280.],
                               face_m3_s=[-2e-6]*3, exchange_W_K=[.1,.1])]
    a["commands"] = [dict(duration_s=.001, injection_m3_s=[0., 0.], streams=[dict(
        ports=ports(), pump_rise_Pa=-5000., mean_drag_Pa_s_m3=1e8, quadratic_Pa_s2_m6=5e12)])]
    return a


class Carrier(unittest.TestCase):
    def test_energy(self):
        case = trapped()
        before = json.dumps(case)
        free = 2e-8*287*np.array([310.,280.])/1e5
        total = 3e-6-free.sum()
        work = 0.
        for j in windows(case):
            json.dumps(j, allow_nan=False)
            dt = j["duration_s"]
            t = j["tanks"]
            line, = j["transport"]["lines"]
            flow = np.array(line["midpoint_m3_s"])
            work -= 5000*dt*flow[0]
            gas = np.array(line["mixture"]["gas_K"])
            wet = .5e-6-2e-8*287*gas/line["mixture"]["pressure_Pa"]
            np.testing.assert_allclose(wet, line["liquid_m3"], atol=1e-21, rtol=0)
            v = np.array(t["liquid_m3"])
            self.assertAlmostEqual(sum(v)+sum(wet), total, 18)
            tanks = (np.dot(t["gas_Pa"], 2e-6-v)-.2)/.4
            pockets = (gas.sum()-590)*287*2e-8/.4
            liquid = 4e6*(v@np.subtract(t["liquid_K"],300.)
                          +wet@np.subtract(j["temperature_K"],300.))
            kinetic = -2e-5+1.25e6*np.dot([1.,2.,1.], np.square(line["final_m3_s"]))
            self.assertAlmostEqual(liquid+tanks+pockets+kinetic,work,10)
            self.assertLess(abs(j["cell_carrier"]["mechanical_error_J"]),1e-13)
            self.assertLess(abs(j["cell_carrier"]["energy_error_J"]),1e-11)
            self.assertLess(j["cell_carrier"]["max_impulse_error_N_s"],1e-18)
        self.assertLess(flow[-1],0.)
        self.assertLess(t["liquid_K"][0],310.)
        self.assertEqual(json.dumps(case),before)

    def test_counterflow(self):
        a = trapped()
        a["cell_carrier"][0].update(gas_K=[310.]*2, face_m3_s=[0.]*3)
        a["commands"][0].update(duration_s=.00005, streams=[{}])
        j, = windows(a)
        q = j["transport"]["lines"][0]["midpoint_m3_s"]
        self.assertGreater(q[0],0.)
        self.assertAlmostEqual(q[2],-q[0],17)
        self.assertAlmostEqual(q[1],0.,17)
        self.assertGreater(j["tanks"]["gas_Pa"][0], j["transport"]["lines"][0]["mixture"]["pressure_Pa"][0])

    def test_refinement(self):
        a = trapped()
        a["cell_carrier"][0].update(face_m3_s=[0.]*3, exchange_W_K=[0.]*2, gas_K=[300.]*2)
        a["commands"][0].update(streams=[dict(pump_rise_Pa=1000.)],duration_s=.0004)
        free = np.array([1e-6, 2e-8*.861, 2e-8*.861, 1e-6])
        def rhs(_, state):
            gas = free+np.diff(np.r_[0.,state[:3],0.])
            p = 1e5*(free/gas)**1.4
            return np.r_[state[3:], ([1000.,0.,0.]-np.diff(p))/[2.5e6,5e6,2.5e6]]
        target = solve_ivp(rhs,(0.,.0004),np.zeros(6),method="DOP853",
                           atol=1e-21,rtol=1e-11).y[3:,-1]
        errors = []
        for dt in [1e-4,5e-5,2.5e-5]:
            a["jacket"]["max_step_s"] = dt
            final = windows(a)[-1]["transport"]["lines"][0]["final_m3_s"]
            errors.append(np.linalg.norm(final-target))
        self.assertLess(errors[-1],errors[0]/14)

    def test_invalid(self):
        a = trapped()
        a["initial_mean_m3_s"] = [0.]
        with self.assertRaisesRegex(ValueError,"mean drives"):
            windows(a)
        del a["initial_mean_m3_s"]
        a["pipes"][0]["mixture"]["cell_kg"][1] = [0.,0.]
        with self.assertRaisesRegex(ValueError,"exchange only"):
            windows(a)

    def test_liquid_loop(self):
        from test_coolant_ports import ring
        a = ring()
        del a["continuous_mean"]
        a["cell_carrier"] = [dict(pressure_Pa=[1e5], gas_K=[300.],
                                  face_m3_s=[q,q], exchange_W_K=[0.])
                             for q in a.pop("initial_mean_m3_s")]
        j = windows(a)[0]
        lines = j["transport"]["lines"]
        # Zero-divergence column, K=6 with reverse exit and two equal half lengths.
        mid = -1e-5*2/(1+np.sqrt(1+.06))
        for i in (0,2):
            np.testing.assert_allclose(lines[i]["midpoint_m3_s"],mid,rtol=1e-12)
        np.testing.assert_allclose(lines[1]["midpoint_m3_s"],0.,atol=1e-18)
        self.assertLess(abs(j["cell_carrier"]["mechanical_error_J"]),1e-15)

    def test_mixed(self):
        a = trapped()
        a["pipes"][0]["mixture"]["cell_kg"][1] = [0.,0.]
        a["cell_carrier"][0]["exchange_W_K"][1] = 0.
        a["initial_Pa"] = [15.,-2.]
        for row in coolant_waves.history(**a):
            j = row["jacket"]
            line = j["transport"]["lines"][0]
            q = line["midpoint_m3_s"]
            self.assertAlmostEqual(q[1],q[2],17)
            self.assertAlmostEqual(line["void_fraction"][1],0.)
            self.assertLess(abs(j["cell_carrier"]["energy_error_J"]),1e-11)
            self.assertLess(j["transport"]["max_volume_error_m3"],1e-20)
