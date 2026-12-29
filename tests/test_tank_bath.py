import unittest
import numpy as np

from benchmarks.tank_bath import generate
from os_physics._fluid import Fluid
from os_physics._tank_wall import _history
from os_physics.calorimetry import solve


def fit(data):
    return solve(**data)["mass_balance"]["tank"]["attempts"][0]


class TankBath(unittest.TestCase):
    def test_signed_heat(self):
        for temperature in (300.,320.):
            data,rows = generate(ambient=temperature)
            row = fit(data)
            ledger = row["ledger"]
            self.assertLess(row["probe_test_rmse_K"],1e-7)
            self.assertAlmostEqual(row["capacity_J_K"],6.,places=6)
            for j,key in enumerate(("exported_J","bath_loss_J"),3):
                np.testing.assert_allclose(ledger[key],np.diff(np.array(rows)[:,j]),atol=1e-7)
            np.testing.assert_allclose(ledger["imbalance_J"],0.,atol=1e-9)
            np.testing.assert_allclose(ledger["wall_transfer_J"],
                                       np.add(ledger["wall_storage_J"],ledger["bath_loss_J"]),atol=1e-9)
        data,_ = generate()
        del data["mass_balance"]["tank"]["wall"]["bath"]
        self.assertEqual(fit(data)["diagnostic"]["active_bounds"],{"capacity_J_K":"upper"})

    def test_bath_domain(self):
        data,_ = generate()
        for key,value in (("conductance_W_K",-1),("temperature_K",350),("source","")):
            wall = data["mass_balance"]["tank"]["wall"]
            bath = wall["bath"]
            wall["bath"] = dict(bath,**{key:value})
            with self.assertRaisesRegex(ValueError,"bath"):
                fit(data)
            wall["bath"] = bath

    def test_export_gradient(self):
        edges = np.arange(4.)
        times = np.arange(-1.,5.)
        streams = [(times,np.array([2,1,3,2,2,3])*.001),(times,np.array([2,3,1,2,3,1])*.001)]
        table = Fluid(source="synthetic",csv_text="T_K,cp_J_kgK\n290,900\n330,1300")
        bath = dict(temperature_K=300.,conductance_W_K=.4)
        x = np.r_[np.log([.008,6,2,.4]),1.,1.,.12,-.08]

        def run(point,joint=False):
            audit = dict(samples=edges,joint=joint)
            _history(edges,streams,table.enthalpy([300,320]),table,310.,point[4:],point[:4],audit,bath)
            return audit

        audit = run(x,True)
        jac = np.column_stack([audit["gradient"],audit["direct_heat"]])
        for j,step in enumerate(np.eye(8)*1e-5):
            diff = run(x+step)["exported_J"]-run(x-step)["exported_J"]
            np.testing.assert_allclose(diff/2e-5,jac[:,j],atol=2e-6)
