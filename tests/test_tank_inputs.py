import unittest

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.tank_inputs import case
from os_physics.tank_baths import solve


class TankInputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = solve(**case())

    def test_common_scale_symmetry(self):
        nominal,scaled = self.report["scenarios"][:2]
        factor = 1.02*1.03
        for row in nominal,scaled:
            self.assertLess(row["chi_square"],1e-12)
        np.testing.assert_allclose(list(scaled["parameters"].values()),
                                   [.008*1.02,6*factor,2*factor,.4,.04*factor],rtol=1e-8)
        a,b = nominal["holdout"],scaled["holdout"]
        for k in "fluid_K","wall_K","probe_K":
            np.testing.assert_allclose(a[k],b[k],rtol=0,atol=1e-8)
        for k,power in (("total_J",1),("covariance_J2",2)):
            np.testing.assert_allclose(np.array(a[k])*factor**power,b[k],rtol=1e-7)

    def test_tilted_table_temperature_equation(self):
        # Independent forward integration with fitted parameters, no enthalpy inverse.
        rates = np.array(case()["rates_kg_s"])*np.array([[1.003],[.997]])
        row = self.report["scenarios"][2]
        m,c,g,tau,loss = row["parameters"].values()
        state = [310.05,309.98,310.03,0.,0.]
        # cp(290)=895, cp(330)=1305. Reference enthalpy at 300 K.
        def h(x):
            return 997.5*x+5.125*x*x

        for i in range(16):
            def rhs(u,y):
                a,b = (1-u)*rates[:,i]+u*rates[:,i+1]
                x = y[0]-300.
                export = (a+b)*h(x)-b*h(20.)
                transfer = g*(y[0]-y[1])
                leak = loss*(y[1]-296.)
                return [(-export-transfer)/(m*(997.5+10.25*x)),(transfer-leak)/c,
                        (y[0]-y[2])/tau,export,leak]

            step = solve_ivp(rhs,[0,1],state,rtol=1e-12,atol=1e-12)
            self.assertTrue(step.success)
            state = step.y[:,-1]
            for j,k in enumerate(("fluid_K","wall_K","probe_K")):
                self.assertAlmostEqual(state[j],row["holdout"][k][i],places=8)
        np.testing.assert_allclose(state[3:],row["holdout"]["total_J"],atol=1e-8,rtol=0)
        self.assertGreater(self.report["summary"]["scenario_covariance_J2"][0][0],.3)

    def test_bad_inputs(self):
        data = case()
        for row in ({"rate_factors":[1,0]}, {"rate_factors":[1]},
                    {"initial_shifts_K":[[0,0,0]]}, {"initial_shifts_K":[[0,0,21]]*3},
                    {"unexpected":True}):
            data["input_corrections"][0] = row
            with self.assertRaises(ValueError):
                solve(**data)
        data["input_corrections"] = []
        with self.assertRaises(ValueError):
            solve(**data)
