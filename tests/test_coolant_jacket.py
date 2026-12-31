"""Damped pipe coupled to a thermal network. SI, synthetic."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves as waves


def circuit():
    return dict(junction_m3_Pa=[0.,0.], max_step_s=2e-6,
                pipes=[dict(ends=[0,1], cells=1, area_m2=1e-4, length_m=1.,
                            speed_m_s=1000., density_kg_m3=1000.,
                            initial_m3_s=1e-6, resistance_Pa_s_m3=1e10)],
                commands=[dict(duration_s=.002, injection_m3_s=[0.,0.])],
                jacket=dict(nodes=[[0]], max_step_s=.0001, initial_K=[300.,300.],
                            power_W=[0.,.002], capacity_J_K=[1e-6,2e-6],
                            links=[[0,1,.001]], convection=[[1,.0005,300.]],
                            reference_K=[300.,300.], log_drag_per_K=[-.2,0.]))


class Feedback(unittest.TestCase):
    def test_continuous(self):
        # Scaled antisymmetric acoustic mode, tau in ms, flow in mL/s,
        # pressure in 10 kPa. Jacket and support temperatures above bath.
        def rhs(_, y):
            p,q,t,u = y
            drag = np.exp(-.2*t)
            return [2*q, -2*p-drag*q, 10*drag*q*q+u-t, (2+t-1.5*u)/2]
        expected = solve_ivp(rhs, (0,2), [0,1,0,0], method="DOP853",
                             atol=1e-12,rtol=1e-12).y[:,-1]
        errors = []
        job = circuit()
        for size in [.0005,.0001,.00002]:
            job["jacket"]["max_step_s"] = size
            rows = list(waves.history(**job))
            updates = [r["jacket"] for r in rows if r["jacket"] is not None]
            self.assertEqual(len(updates),round(.002/size))
            self.assertLess(max(abs(b["system_error_J"]) for b in updates),1e-18)
            actual = [rows[-1]["junction_Pa"][1]/1e4,
                      rows[-1]["pipes"][0]["flow_m3_s"][0]*1e6,
                      *np.subtract(updates[-1]["temperature_K"],300.)]
            errors.append(np.max(np.abs(expected-actual)))
        self.assertLess(errors[1],errors[0]/3)
        self.assertLess(errors[2],errors[1]/3)
        self.assertLess(errors[2],.01)

    def test_mapping(self):
        j = circuit()
        j["pipes"][0]["cells"] = 3
        j["jacket"].update(nodes=[[1,0,1]],log_drag_per_K=[0.,0.])
        j["commands"] *= 2
        wet = list(waves.history(**j))
        # Equal step limits alone give 2002 vs 2040 samples (see docs).
        # Split the uncoupled run at exactly the same physical boundaries.
        j.pop("jacket")
        j["commands"] = [dict(duration_s=.0001,injection_m3_s=[0.,0.])]*40
        dry = list(waves.history(**j))
        np.testing.assert_allclose(wet[-1]["junction_Pa"],dry[-1]["junction_Pa"],atol=1e-8)
        self.assertAlmostEqual(sum(sum(r["jacket"]["deposited_J"]) for r in wet if r["jacket"]),
                               sum(r["loss_J"] for r in dry),17)

    def test_invalid(self):
        j = circuit()
        j["jacket"]["nodes"] = [[4]]
        with self.assertRaisesRegex(ValueError,"reach"):
            next(waves.history(**j))
