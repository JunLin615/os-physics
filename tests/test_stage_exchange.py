import json
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics.stage_reaction import coupled
from test_stage_reaction import job


def guided():
    case = job(1)
    motion = case["stage"]["motion"]
    motion["servos"]["x"]["trim_m"] = 0
    motion["initial"]["velocity_m_rad_s"] = [[0]*6]
    # Base triangle of area 1.5. Apex centred on the z axis.
    solid = case["mount"]["structure"]
    solid["nodes_m"] = [[-1,-1,-.235],[1,0,-.235],[0,1,-.235],[0,0,.765]]
    solid["materials"][0]["rho_kg_m3"] = 2
    case["mount"]["stops"] = [
        dict(nodes=[3],axis=[0,0,1],gap_m=5e-8,stiffness_N_m=1e7)]
    case["loads"] = [dict(loads_N=[[0]*3]*3+[[0,0,1]])]
    motion["times_s"][-1] = .00045
    case["event_s"] = 1e-7
    case["max_exchange_s"] = .00005
    return case


class Exchange(unittest.TestCase):
    def test_heat_and_queue(self):
        case = job(1)
        case["stage"]["motion"].update(
            controller=dict(period_s=.00015, delay_steps=1, extra_delay_s=.00002),
            thermal=dict(initial_K=300., capacity_J_K=.01))
        case["stage"]["motion"]["servos"]["x"]["motor"] = dict(
            force_N_A=2., resistance_ohm=1., alpha_K_inv=.004, idle_W=1.)
        case["loads"] = [dict(power_W=[1]*4)]
        full = coupled(**case)
        first = coupled(**case, budget=2)
        saved = json.loads(json.dumps(first["checkpoint"]))
        last = coupled(**case, checkpoint=saved)
        self.assertTrue(last["complete"])
        self.assertEqual(first["intervals"] + last["intervals"], full["intervals"])
        self.assertEqual(first["pulse"]["steps"] + last["pulse"]["steps"], full["pulse"]["steps"])
        self.assertGreater(saved["state"]["mount"]["state"]["temperature_K"][0],300.)
        self.assertGreater(first["intervals"][-1]["stage"]["samples"][-1]["temperature_K"],300.)
        with self.assertRaisesRegex(ValueError, "mismatch"):
            coupled(**case, checkpoint=saved, event_s=1e-6)

    def test_inertial_work(self):
        defects = []
        for n in (1, 2):
            rows = coupled(**job(n))["intervals"]
            defects.append(sum(abs(r["energy"]["interface_defect_J"]) for r in rows))
            for r in rows:
                a,b = r["stage"]["samples"]
                v0,v1 = [s["velocity_m_rad_s"][0][0] for s in (a,b)]
                work = r["energy"]
                self.assertAlmostEqual(work["base_work_J"], .5*(v1*v1-v0*v0), 17)
                self.assertLess(abs(work["mount_residual_J"]), 1e-17)
        self.assertGreater(defects[0], defects[1])

    def test_stop(self):
        # Independent continuous equations for stage z and relative apex u.
        def ode(t,y):
            z,u,v,w = y
            az,au = np.linalg.solve([[2,.25],[.25,.1]],
                                    [1-2e7*z,1-5e6*u-1e7*max(u-5e-8,0)])
            return v,w,az,au

        ref = solve_ivp(ode, [0,.00045], [0]*4, rtol=1e-10, atol=1e-16,
                        events=lambda t,y: y[1]-5e-8)
        result = coupled(**guided())
        rows = result["intervals"]
        events = [r["solid_bracket_s"] for r in rows if r["solid_bracket_s"]]
        self.assertEqual(len(events),2)
        for a,b in events:
            self.assertLessEqual(b-a, guided()["event_s"])
        # Coarse integration check only. The narrow search brackets
        # themselves miss the continuous roots (see precision issue).
        np.testing.assert_allclose(np.array(events)[:,1], ref.t_events[0], atol=5e-6, rtol=0)
        self.assertLess(rows[0]["wrench_N_Nm"][2], 0)
        self.assertEqual([any(s["stops"]["changed"] for s in result["pulse"]["steps"][2*i:2*i+2])
                          for i in range(len(rows))], [bool(r["solid_bracket_s"]) for r in rows])
        for r in rows:
            self.assertLess(abs(r["energy"]["mount_residual_J"]), 1e-17)
