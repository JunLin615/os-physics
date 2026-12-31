"""Pressure-fed synthetic loop, independent continuous carrier balances."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves
from test_coolant_tanks import circuit


def loop(dt=.0005):
    case = circuit()
    case["initial_mean_m3_s"] = [0., 0., 0.]
    case["jacket"]["max_step_s"] = dt
    case["tanks"][1]["gas_Pa"] = 120000.
    streams = [dict(mean_drag_Pa_s_m3=1e9, quadratic_Pa_s2_m6=1e14,
                    pump_curve=[[-3e-5, 38000., .5], [0., 30000., 1.], [3e-5, 12000., 2.]]),
               dict(mean_drag_Pa_s_m3=5e8), {}]
    case["commands"] = [dict(duration_s=.004, injection_m3_s=[0.]*3, streams=streams),
                        dict(duration_s=.004, injection_m3_s=[0.]*3,
                             streams=[dict(mean_drag_Pa_s_m3=1e9, quadratic_Pa_s2_m6=1e14),
                                      streams[1], {}])]
    return case


def reference():
    # mL and mL/s. Integrate instantaneous pressure and shaft power.
    def rhs(t, state):
        a,b,c = state[3:6]
        x,y,z = np.array([1e5,1.2e5,1e5])/(2-state[:3])**1.4
        h = (30000.-(600 if a >= 0 else 800/3)*a) if on else 0.
        return [c-a,b,a-b-c,(x-z+h-1000*a-100*a*abs(a))/10,
                (z-y-500*b)/10,(z-x)/10,h*a*1e-6]
    state = [1.,1.,1.,0.,0.,0.,0.]
    for on in [True,False]:
        state = solve_ivp(rhs, (0.,.004), state, method="DOP853",
                          atol=1e-14, rtol=1e-12).y[:,-1]
    return state


class Driven(unittest.TestCase):
    def test_continuous(self):
        exact = reference()
        errors = []
        for dt in [.001,.0005,.00025]:
            rows = [r["jacket"] for r in coolant_waves.history(**loop(dt)) if r["jacket"]]
            tanks = [r["tanks"] for r in rows]
            end = tanks[-1]
            actual = np.array(end["liquid_m3"]+end["mean"]["final_m3_s"])*1e6
            errors.append(max(abs(actual-exact[:6])))
            for tank, row in zip(tanks, rows):
                mean = tank["mean"]
                self.assertLess(abs(tank["mean_error_J"]),1e-14)
                self.assertLess(max(map(abs, mean["impulse_error_N_s"])),1e-14)
                self.assertLess(abs(tank["liquid_error_kg"]),1e-17)
                self.assertLess(abs(tank["heat_error_J"]),3e-12)
                self.assertAlmostEqual(row["external_J"],
                                       sum(mean["drag_heat_J"])+sum(tank["pump_loss_J"]),13)
            # Independent global first law including carrier, jacket,
            # cushion and moving liquid, with zero acoustic perturbations.
            heat = 4*(np.dot(actual[:3],np.subtract(end["liquid_K"],300.))+
                      sum(np.subtract(rows[-1]["temperature_K"],300.)))
            gas = np.dot([.25,.30,.25],(2-actual[:3])**(-.4)-1)
            kinetic = 5e-6*sum(actual[3:]**2)
            self.assertAlmostEqual(heat+gas+kinetic,sum(t["shaft_J"] for t in tanks),9)
        self.assertLess(errors[1],.3*errors[0])
        self.assertLess(errors[2],.3*errors[1])
        self.assertAlmostEqual(sum(sum(t["mean"]["pump_work_J"]) for t in tanks),
                               exact[6],delta=2e-6)

    def test_no_extrapolation(self):
        case = loop()
        curve = case["commands"][0]["streams"][0]["pump_curve"]
        curve[-1] = [1e-9,30000.,1.]
        with self.assertRaisesRegex(ValueError,"outside pump"):
            next(coolant_waves.history(**case))
        curve[-1] = [1e-9,32000.,1.]
        with self.assertRaisesRegex(ValueError,"reduce jacket"):
            next(coolant_waves.history(**case))

    def test_reversal_and_rest(self):
        case = loop()
        case["initial_mean_m3_s"][1] = 1e-7
        first = next(coolant_waves.history(**case))["jacket"]["tanks"]["mean"]
        self.assertTrue(first["reversal"][1])
        self.assertLess(first["midpoint_m3_s"][1],0.)
        case = circuit()
        case["initial_mean_m3_s"] = [0.]*3
        case["commands"][0]["streams"] = [{}]*3
        rest = next(coolant_waves.history(**case))["jacket"]["tanks"]
        self.assertEqual(rest["mean"]["final_m3_s"],[0.]*3)
        self.assertEqual(rest["shaft_J"],0.)
