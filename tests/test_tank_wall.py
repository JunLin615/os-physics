import unittest
import numpy as np

from benchmarks.tank_wall import case
from os_physics.calorimetry import solve


def fit(data):
    return solve(**data)["mass_balance"]["tank"]["attempts"][0]


class TankWall(unittest.TestCase):
    def test_information(self):
        self.assertEqual(fit(case("sparse"))["status"],"insufficient_observations")
        mixed = fit(case())
        dense = fit(case("dense"))
        for row in (mixed,dense):
            self.assertEqual(row["observations"],8)
            np.testing.assert_allclose([row[k] for k in ("inventory_kg","capacity_J_K",
                "conductance_W_K","response_s")],[.008,6,2,.4],rtol=1e-6)
            self.assertLess(row["probe_test_rmse_K"],1e-7)
            self.assertEqual(row["combined"]["rank"],4)
        self.assertEqual(mixed["probe_only"]["rank"],3)
        self.assertLess(mixed["wall_test_rmse_K"],1e-7)
        self.assertGreater(mixed["combined"]["singular_values"][-1],dense["combined"]["singular_values"][-1])
        self.assertGreater(max(mixed["probe_test_parameter_std_K"]),max(dense["probe_test_parameter_std_K"]))

    def test_blind_wall(self):
        data = case()
        data["mass_balance"]["tank"]["wall"]["wall_K"][-1] += 1
        row = fit(data)
        self.assertAlmostEqual(row["wall_test_rmse_K"],.5)
        self.assertAlmostEqual(row["capacity_J_K"],6)

    def test_bad_rows(self):
        data = case()
        wall = data["mass_balance"]["tank"]["wall"]
        wall["wall_intervals"] = [0,12]
        with self.assertRaisesRegex(ValueError,"training"):
            fit(data)
        wall["wall_sigma_K"] = -1
        with self.assertRaisesRegex(ValueError,"wall_sigma"):
            fit(data)

    def test_derivatives(self):
        from os_physics._fluid import Fluid
        from os_physics._tank_wall import _history
        table = Fluid(source="synthetic",csv_text="T_K,cp_J_kgK\n290,850\n310,1100\n330,1300")
        edges = np.arange(4.)
        streams = [(edges,np.array([1,3,2,2])*.001),(edges,np.array([3,1,2,3])*.001)]
        fixed = [1.,1.,0.,0.]
        def run(x):
            return _history(edges,streams,table.enthalpy([300,320]),table,310,fixed,x)
        values = np.log([.008,6,2,.4])
        _,_,jac,fluid = run(values)
        for k,step in enumerate(1e-4*np.eye(4)):
            a,b = run(values+step),run(values-step)
            np.testing.assert_allclose((a[1]-b[1])/2e-4,jac[:,:,k],atol=2e-5)
            np.testing.assert_allclose((a[0]-b[0])/2e-4,fluid[:,k],atol=2e-5)
