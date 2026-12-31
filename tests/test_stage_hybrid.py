import unittest
import numpy as np
from scipy.integrate import solve_ivp

from os_physics.stage_continuous import solve
from test_stage_continuous import reduced


def hybrid():
    data = reduced()
    data.update(times_s=[0,.00015,.00024,.00031], restitution=[.55],
                force_N=[[1,1],[0,0],[0,0]], scan_s=.00015, audit_s=1e-9,
                controller=dict(queue_N=[[.01,.02],[.03,.04]],
                                gain_N_m=[[1e5,0],[0,2e5]],gain_Ns_m=[[50,0],[0,100]]),
                direction=dict(queue_N=[[.1,.2],[.03,.05]],gaps_m=[1e-8],
                               restitution=[.2],mass_kg=[[0,0],[0,.02]]))
    return data


def independent(scale):
    # Integrate with an adaptive RK method. Eliminate the carriage
    # velocity by conservation of momentum at the single rebound.
    data = hybrid()
    mass = .1+.02*scale
    e = .55+.2*scale
    queue = np.array(data["controller"]["queue_N"])+scale*np.array(data["direction"]["queue_N"])
    y = np.zeros(4)
    t = 0.
    for i,b in enumerate(data["times_s"][1:]):
        def ode(t,y):
            z,u,v,w = y
            force = data["force_N"][i]+queue[0]
            return v,w,*np.linalg.solve([[2,.25],[.25,mass]],force-[2e7*z,5e6*u])
        def impact(t,y):
            return y[1]-5e-8-1e-8*scale
        impact.terminal = True
        kw = dict(rtol=1e-12,atol=1e-19,method="DOP853")
        if not i:
            sol = solve_ivp(ode,[t,b],y,events=impact,**kw)
            t, y = sol.t[-1], sol.y[:,-1]
            dp = (1+e)*y[3]
            p = (mass-.25**2/2)*dp
            event = [t,p,.5*p*(1-e)*y[3]]
            y[2] += .125*dp
            y[3] *= -e
        y = solve_ivp(ode,[t,b],y,**kw).y[:,-1]
        queue = np.vstack([queue[1], -np.array([1e5,2e5])*y[:2]-np.array([50,100])*y[2:]])
        t = b
    return np.r_[event,y,queue.ravel()]


class Hybrid(unittest.TestCase):
    def test_rebound(self):
        data = solve(**hybrid())
        self.assertEqual(data["uncertain_windows"],[])
        e, = data["events"]
        s = data["samples"][-1]
        actual = [e["time_s"],e["impulse_N_s"],e["loss_J"],*s["q_m"],*s["v_m_s"],
                  *np.ravel(s["queue_N"])]
        delta = [e["shift_s"],e["delta_impulse_N_s"],e["delta_loss_J"],*s["delta_m"],
                 *s["delta_m_s"],*np.ravel(s["delta_queue_N"])]
        np.testing.assert_allclose(actual,independent(0),rtol=1e-9,atol=0)
        np.testing.assert_allclose(delta,(independent(1e-4)-independent(-1e-4))/2e-4,
                                   rtol=1e-6,atol=0)

    def test_unseen(self):
        # Free harmonic oscillator returns to its initial side in one scan.
        job = dict(mass_kg=[[1]],stiffness_N_m=[[1]],damping_Ns_m=[[0]],normals=[[1]],
                   gaps_m=[.9999],stops_N_m=[1],force_N=[[0]],times_s=[0,6.3],
                   initial_m_s=[1],scan_s=6.3,direction=dict(initial_m_s=[1]))
        self.assertFalse(solve(**job)["events"])
        self.assertTrue(solve(**job,audit_s=6.3)["uncertain_windows"])
        result = solve(**job,audit_s=1e-6)
        self.assertEqual(len(result["events"]),2)
        self.assertAlmostEqual(result["events"][0]["time_s"],np.arcsin(.9999),11)
        self.assertFalse(result["uncertain_windows"])
