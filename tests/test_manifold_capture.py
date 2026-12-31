"""Independent synthetic reference for an abrupt change in coolant delivery."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics._manifold_columns import capture
from test_manifold_columns import column, parallel_cycle


def switch(sign=1):
    job = column()
    job["manifold"]["commands"] = [
        dict(duration_s=.04, pump_Pa=[1000.*sign,-1000.*sign], conductance_fraction=[1.,0.]),
        dict(duration_s=.56, pump_Pa=[0.,0.], conductance_fraction=[0.,0.])]
    return job


class Capture(unittest.TestCase):
    def test_switch(self):
        for sign in [1,-1]:
            # Physical displacement in a 0.5 m flooded column. Tank pressure
            # from adiabatic compression, linear surface head, quadratic ports.
            def rhs(_, state):
                x,v,_,_ = state
                air = 1e5*((1+x/4)**-1.4-(1-x/4)**-1.4)
                drive = sign*2000+air-2000*x-15000*v-1000*v*abs(v)
                return v, drive/500, .15*v*v, .01*abs(v)**3
            x,v,drag,cross = solve_ivp(rhs,(0,.04),[0.]*4,method="DOP853",
                                        rtol=1e-12,atol=1e-14).y[:,-1]
            a,b = parallel_cycle.solve(**switch(sign),budget=2)["steps"]
            g,h = a["gas_network"], b["gas_network"]
            np.testing.assert_allclose(a["port_in_m3"],[x*1e-5,-x*1e-5],atol=1e-17,rtol=0)
            self.assertAlmostEqual(a["pump_work_J"],sign*.02*x,13)
            self.assertAlmostEqual(g["column_exchange_loss_J"][0],cross,14)
            self.assertAlmostEqual(a["resistance_J"],drag+cross,13)
            self.assertAlmostEqual(h["impulse_to_support_N_s"][0],.005*v,12)
            self.assertAlmostEqual(b["branches"][0]["resistance_J"],.0025*v*v,13)
            self.assertEqual(b["port_in_m3"],[0.,0.])
            self.assertAlmostEqual(h["column_final_kg"][0],.005,15)

    def test_groups(self):
        # Two disjoint events, left end with two islands and right with one.
        spec = dict(density_kg_m3=1000.,velocity_m_s=[.3,-.1,.7],
                    attached=dict(stub_m3=1e-6, velocity_m_s=[.6,.2]))
        islands = [(0,[(v,300.)]) for v in (1e-6,2e-6,3e-6)]
        groups = []
        lost = capture(spec,islands,{0,1,3},[2e-6,1e-6],groups=groups)
        expected = 0.
        for item,m,v in zip(groups,[[.003,.001,.002],[.003,.002]],[[.6,.3,-.1],[.7,-.2]]):
            self.assertAlmostEqual(item["merged_kg"],sum(m),15)
            self.assertAlmostEqual(item["merged_m_s"]*sum(m),np.dot(m,v),15)
            heat = sum(m[i]*m[j]*(v[i]-v[j])**2 for i in range(len(m))
                       for j in range(i))/(2*sum(m))
            self.assertAlmostEqual(item["heat_J"],heat,15)
            expected += heat
        self.assertEqual(len(groups),2)
        self.assertAlmostEqual(lost,expected,15)

    def test_fill(self):
        r = parallel_cycle.solve(**column(),budget=3)["steps"]
        item, = r[-1]["gas_network"]["capture_groups"]
        self.assertAlmostEqual(item["merged_kg"],.005,14)
        self.assertAlmostEqual(item["merged_m_s"],0.,12)
        for row in r:
            g = row["gas_network"]
            delta = np.subtract(g["column_final_kg"],g["column_initial_kg"])
            np.testing.assert_allclose(delta,np.multiply(row["port_in_m3"],1000.),atol=1e-15)
