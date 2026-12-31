import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import stage_hot_reference


def example():
    return json.loads((Path(__file__).resolve().parents[1]/"studies/stage_hot_reference.json").read_text())


class HotReference(unittest.TestCase):
    def test_coupled(self):
        data = example()
        row, = stage_hot_reference.solve(**data)["samples"]
        # Independent consistent P1 kinetic energy. Each tetrahedron weighs
        # 10 kg, integral N_i N_j dm = (1 + Kronecker_ij) / 2 kg.
        job = data["job"]
        x = np.array(job["mount"]["structure"]["nodes_m"])-[0.,0.,.015]
        mass = np.diag([1.,1.,1.,.001275,.0022083333,.0033333333,0.])
        for group in (range(4),range(4,8)):
            for i in group:
                for j in group:
                    def point(k):
                        return np.c_[np.eye(3),np.cross(np.eye(3),x[k]).T,[k==1,0,0]]
                    mass += (.5+.5*(i==j))*point(i).T@point(j)
        spring = np.array([1e7,1e7,2e7,2e7*.048**2,2e7*.064**2,
                           1e7*(.048**2+.064**2),2000.])
        # Bolt length sqrt(5)/3, axial projection on free node 1/(3 sqrt(5)).
        def core(t):
            return .25+.75*np.exp(-8000*t)
        def tension(t,q):
            return 900*(q/(3*np.sqrt(5))-.002*np.sqrt(5)/3*core(t))
        def rate(t,y):
            force = -spring*y[:7]
            force[6] -= tension(t,y[6])/(3*np.sqrt(5))
            return np.r_[y[7:],np.linalg.solve(mass,force)]
        t = row["time_s"]
        delta = solve_ivp(rate,[0,t],np.zeros(14),method="DOP853",rtol=1e-12,atol=1e-22).y[:,-1]
        np.testing.assert_allclose(row["delta"][:14],delta,rtol=1e-9,atol=0)
        self.assertAlmostEqual(row["delta_tension_N"][0],tension(t,delta[6]),12)
        self.assertAlmostEqual(row["delta"][-1],core(t),12)
        self.assertAlmostEqual(2*row["delta"][-1]+sum(row["delta"][14:-1]),2.,12)

    def test_reengage(self):
        data = example()
        mount = data["job"]["mount"]
        mount["structure"]["fixed"] = list(range(24))
        mount["preload"]["shortening_m"] = [1.95*.002*np.sqrt(5)/3]
        event, = stage_hot_reference.solve(**data)["events"]
        self.assertTrue(event["taut"])
        self.assertAlmostEqual(event["time_s"], -np.log((1.95-.5)/1.5)/8000,14)
        self.assertAlmostEqual(event["shift_s"], .975/(8000*1.45),14)

    def test_thermal_load(self):
        data = example()
        job = data["job"]
        job["mount"]["structure"]["materials"][0]["alpha_per_K"] = 1e-5
        job["mount"]["initial"]["temperature_K"] = [300.]*8
        data.update(cycles=2,direction={"mount/initial/temperature_K/1":1.})
        job["loads"] = [dict(power_W=[1.]*8)]
        row = stage_hot_reference.solve(**data)["samples"][-1]
        self.assertAlmostEqual(sum(row["state"][14:-1])+2*row["state"][-1],3004+16e-5,10)
        self.assertGreater(row["delta"][6],0.)
        job["mount"]["preload"]["patches"][0]["slope_W_KN"] = 1.
        with self.assertRaisesRegex(ValueError,"constant face"):
            stage_hot_reference.solve(**data)

    def test_slide(self):
        data = example()
        data["job"]["mount"]["initial"]["relative_m"] = [[0.,0.,0.],[.003,0.,0.]]+[[0.,0.,0.]]*6
        with self.assertRaisesRegex(ValueError,"face branch"):
            stage_hot_reference.solve(**data)
