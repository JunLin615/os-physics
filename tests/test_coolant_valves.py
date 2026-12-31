"""Independent kinematics and flooded-line momentum checks."""
import unittest
import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_valves
from test_manifold_capture import switch


def job():
    case = switch()
    case["manifold"]["commands"] = [
        dict(duration_s=.12,pump_Pa=[1000.,-1000.]),
        dict(duration_s=.48,pump_Pa=[0.,0.],delta_m_s=[.025,0.])]
    spool = dict(travel_m=.004, overlap_m=.001, mass_kg=.01, restitution=.5)
    return dict(case=case, max_step_s=.01,
                valves=[dict(spool,position_m=.004,speed_m_s=-.1),
                        dict(spool,position_m=0.,speed_m_s=0.)])


class Travel(unittest.TestCase):
    def test_hits(self):
        j = job()
        j["case"]["manifold"]["commands"] = [dict(duration_s=.6,pump_Pa=[0.,0.])]
        _, ledger = coolant_valves.compile_case(**j)
        v = ledger[0]["valves"][0]
        np.testing.assert_allclose([h["offset_s"] for h in v["hits"]],[.04,.12,.28,.6])
        self.assertAlmostEqual(sum(h["heat_J"] for h in v["hits"]),
                               .005*(.1**2-v["speed_m_s"]**2),16)
        self.assertAlmostEqual(sum(h["support_N_s"] for h in v["hits"]),
                               .01*(-.1-v["speed_m_s"]),16)

    def test_travel(self):
        j = job()
        out = coolant_valves.solve(**j)
        self.assertTrue(out["complete"])
        x = v = 0.
        time = 0.
        impulse = 0.
        for cmd in out["aperture_commands"]:
            dt = cmd["duration_s"]
            mid = time+.5*dt
            height = .004-.1*mid if mid < .04 else min(.004,.05*(mid-.04))
            f = max(0.,(height-.001)/.003)
            self.assertAlmostEqual(cmd["conductance_fraction"][0],f,12)
            if not f:
                impulse += .005*v
                v = 0.
            else:
                def rhs(t,y):
                    pos,speed = y
                    gas = 1e5*((1+pos/4)**-1.4-(1-pos/4)**-1.4)
                    force = gas-2000*pos-(5000+10000/f)*speed-1000*speed*abs(speed)
                    return speed,(force+(2000 if mid<.12 else 0))/500
                x,v = solve_ivp(rhs,(0,dt),[x,v],method="DOP853",
                                rtol=1e-12,atol=1e-14).y[:,-1]
            time += dt
        rows = out["steps"]
        self.assertGreater(impulse,0.)
        self.assertAlmostEqual(sum(r["gas_network"]["impulse_to_support_N_s"][0]
                                   for r in rows),impulse,11)
        self.assertAlmostEqual(sum(r["port_in_m3"][0] for r in rows),x*1e-5,14)
