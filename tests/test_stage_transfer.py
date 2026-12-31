import unittest

import numpy as np

from os_physics.stage_reaction import coupled
from test_stage_exchange import guided
from test_stage_reaction import job


def heated():
    case = job(2)
    case["stage"]["motion"]["thermal"] = dict(initial_K=320., capacity_J_K=.1)
    case["bridge"] = dict(weights=[.25]*4, conductance_W_K=10.)
    case["loads"] = [dict(impulse_Ns_Nms=[.0002]+[0]*5)]*2
    return case


class Transfer(unittest.TestCase):
    def test_balance(self):
        case = heated()
        data = coupled(**case)
        first = coupled(**case,budget=1)
        last = coupled(**case,checkpoint=first["checkpoint"])
        self.assertEqual(data["intervals"],first["intervals"]+last["intervals"])
        difference = 20.
        for row in data["intervals"]:
            jump = row["impulse"]
            self.assertAlmostEqual(jump["stage_jump_m_rad_s"][0],.0001,14)
            self.assertAlmostEqual(jump["on_stage_Ns_Nms"][0],-.0001,14)
            self.assertLess(abs(jump["residual_J"]),1e-18)
            difference /= 1+10*.000125*(10+6/100)
            self.assertAlmostEqual(row["to_mount_W"],10*difference,8)
            self.assertLess(abs(row["energy"]["thermal_residual_J"]),1e-11)
            end = row["stage"]["samples"][-1]
            self.assertLess(abs(end["thermal_imbalance_J"]),1e-13)
        self.assertAlmostEqual(end["temperature_K"]-np.mean(data["pulse"]["steps"][-1]["temperature_K"]),
                               difference,10)

    def test_free_coordinate(self):
        case = guided()
        case["loads"] = [dict(impulse_N_s=[[0]*3]*3+[[0,0,-1e-5]])]
        first = coupled(**case,budget=1)["intervals"][0]["impulse"]
        z,u = np.linalg.solve([[2,.25],[.25,.1]],[-1e-5,-1e-5])
        self.assertAlmostEqual(first["stage_jump_m_rad_s"][2],z,14)
        self.assertAlmostEqual(first["relative_jump_m_s"][3][2],u,14)

    def test_bad_port(self):
        case = heated()
        case["bridge"]["weights"][0] = -.25
        with self.assertRaisesRegex(ValueError,"weights"):
            coupled(**case)


def returning():
    return dict(job=job(1),cycles=2,epsilon=.01,
                scales={"stage/motion/initial/pose_m_rad/0/0":1e-6,
                        "stage/motion/initial/velocity_m_rad_s/0/0":.001})


class Return(unittest.TestCase):
    def test_return(self):
        from os_physics.stage_return import solve
        from scipy.linalg import expm
        for row in solve(**returning())["samples"]:
            exact = expm(np.array([[0,1000],[-8000,-4000]])*.00025*row["cycle"])
            self.assertTrue(row["matched_event_history"])
            self.assertLess(row["directional_split"],1e-10)
            self.assertLess(np.linalg.norm(row["transition"]-exact,2),.1)
            self.assertLess(row["spectral_radius"],1.)


def crossing():
    case = guided()
    case["stage"]["motion"]["times_s"][-1] = .00015
    case["max_exchange_s"] = .00015
    case["event_s"] = 1e-8
    return dict(job=case,cycles=1,fields=["solid/relative_m/3/2","stage/pose_m_rad/0/2"],
                direction={"loads/0/loads_N/3/2":1},epsilon=.02,linear_step=.01,track_events=True)


def reference():
    from scipy.integrate import solve_ivp

    def trajectory(force):
        def ode(t,y):
            z,u,v,w = y
            acceleration = np.linalg.solve([[2,.25],[.25,.1]],
                [force-2e7*z,force-5e6*u-1e7*max(u-5e-8,0)])
            return v,w,*acceleration
        sol = solve_ivp(ode,[0,.00015],[0]*4,events=lambda t,y:y[1]-5e-8,
                        rtol=1e-11,atol=1e-17)
        return np.r_[sol.t_events[0],sol.y[1,-1],sol.y[0,-1]]

    return (trajectory(1.001)-trajectory(.999))/.002


class Crossing(unittest.TestCase):
    def test_shift(self):
        from os_physics.stage_cycle_response import solve
        sample, = solve(**crossing())["samples"]
        self.assertTrue(sample["matched_event_history"])
        direct = [sample["event_shift_s"][0]]+[v["central"] for v in sample["response"].values()]
        tangent = sample["implicit"]
        predicted = [tangent["intervals"][0]["end_shift_s"],*tangent["fields"].values()]
        np.testing.assert_allclose(predicted,direct,rtol=.001,atol=0)
        self.assertEqual(tangent["intervals"][1]["start_shift_s"],predicted[0])
        self.assertTrue((np.sign(reference()) == np.sign(predicted)).all())
