"""Synthetic through-flow and unsteady tank pressure. SI."""
import unittest
from math import exp

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import coolant_waves as waves
from test_coolant_jacket import circuit


def line():
    j = circuit()
    j["junction_m3_Pa"][1] = waves.tank_compliance(
        dict(capacity_m3=1e-6, liquid_m3=9.86e-7, gas_Pa=1e5), 1.4)
    j["pipes"][0].update(mixture=dict(cell_kg=[[0.,0.]], pressure_Pa=1e5,
                                      gas_K=300., gas_R_J_kgK=287., gamma=1.4))
    j["jacket"].update(capacity_J_K=[400.,1.], links=[], convection=[], power_W=[0.,0.])
    j["commands"][0]["streams"] = [dict(flow_m3_s=1e-4, inlet_K=310.,
                                         inlet_kg=[2e-9/.861,0.])]
    j["transport"] = [dict(cp_J_kgK=4000., collision_m3_kg_s=0., separation_s_inv=[0.,0.],
                           max_step_s=.001, source="synthetic")]
    return j


class MeanFlow(unittest.TestCase):
    def test_reference(self):
        # Independent continuous system. State is excess volume at right in µL,
        # momentum per area in Pa s and work in nJ, K above 300. Time in ms.
        def rhs(t, y):
            x, m, _, rise = y
            a = .01*(1-exp(-.001*t))
            da = .00001*exp(-.001*t)
            c = .05*(1-a+a*1e9/140000.)
            inertia = 10*(1-a+a/861.)
            left, right, flow = -x/c, x/(.1+c), m/inertia
            drag = 10*exp(-.2*rise)
            dc = .05*da*(1e9/140000.-1)
            di = 10*da*(1/861.-1)
            return (flow, left-right-drag*flow, -500.*(dc*(left**2+right**2)+di*flow**2),
                    .001*(10-rise)+drag*flow**2*1e-6/400)
        x,m,w,rise = solve_ivp(rhs,(0,2),[0,10,0,0],method="DOP853",
                          atol=1e-12,rtol=1e-12).y[:,-1]
        alpha = .01*(1-exp(-.002))
        c = .05*(1-alpha+alpha*1e9/140000.)
        pressure = 1000*x/(.1+c)
        errors = []
        for dt in [.0002,.00005,.00001]:
            j = line()
            j["jacket"]["max_step_s"] = dt
            rows = list(waves.history(**j))
            blocks = [r["jacket"] for r in rows if r["jacket"]]
            work = sum(b["transport"]["parameter_work_J"] for b in blocks)
            temp = blocks[-1]["temperature_K"][0]
            p = rows[-1]["junction_Pa"][1]
            errors.append([abs(pressure-p),abs(w-work*1e9)])
            self.assertAlmostEqual(temp,300.+rise,7)
            self.assertLess(max(abs(b["system_error_J"]) for b in blocks),1e-10)
            last = rows[-1]["pipes"][0]
            inertance = 1e7*(1-alpha+alpha/861.)
            energy = .5*(c*1e-12*last["pressure_Pa"][0]**2
                         +(.1+c)*1e-12*p**2 + inertance*last["flow_m3_s"][0]**2)
            self.assertLess(abs(energy+sum(r["loss_J"] for r in rows)-5e-6-work),1e-17)
        self.assertTrue(np.all(np.diff(errors,axis=0)<0))
        self.assertLess(errors[-1][0],10.)
        self.assertLess(errors[-1][1],1.)

    def test_reversal(self):
        j = line()
        j["pipes"][0].update(cells=2, initial_m3_s=0.)
        j["pipes"][0]["mixture"]["cell_kg"] *= 2
        j["jacket"].update(nodes=[[0,1]],capacity_J_K=[200.,200.])
        cmd = j["commands"][0]
        j["commands"].append(dict(cmd,streams=[dict(cmd["streams"][0],flow_m3_s=-1e-4,
                                                     inlet_K=300.,inlet_kg=[0.,0.])]))
        blocks = [r["jacket"] for r in waves.history(**j) if r["jacket"]]
        gas = blocks[-1]["transport"]["lines"][0]
        # Identical residence times for heat and gas in either direction.
        np.testing.assert_allclose(np.subtract(blocks[-1]["temperature_K"],300.),
                                   np.multiply(gas["void_fraction"],1000.),atol=1e-12)
        exported = sum(sum(b["thermal"]["coolant_J"][0]) for b in blocks)
        self.assertAlmostEqual(exported, -200*sum(np.subtract(blocks[-1]["temperature_K"],300.)),9)

    def test_reject(self):
        j = line()
        j["commands"][0]["streams"] = []
        with self.assertRaisesRegex(ValueError,"mean stream"):
            next(waves.history(**j))
