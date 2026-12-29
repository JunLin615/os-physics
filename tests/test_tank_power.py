import unittest

import numpy as np

from benchmarks.tank_power import case
from os_physics._fluid import Fluid
from os_physics._tank_wall import _history
from os_physics.tank_scale import solve


class TankPower(unittest.TestCase):
    def test_independent_ode_and_holdout(self):
        data,rows = case()
        # Holdout temperatures never enter the fitted residual.
        data["holdout"]["probe_K"] = [300.]*16
        result = solve(**data)
        self.assertEqual(result["rank"],11)
        self.assertEqual(result["observations"],67)
        self.assertLess(result["chi_square"],1e-12)
        self.assertAlmostEqual(result["cp_scale_k"],1.03)
        u = np.linspace(-.9375,.9375,16)
        np.testing.assert_allclose(result["efficiency"],[.9+.07*u,.9+.07*u,.9-.07*u])
        hold = result["holdout"]
        np.testing.assert_allclose(hold["probe_K"],rows[1:,2],rtol=0,atol=1e-8)
        heat = hold["heat"]
        self.assertAlmostEqual(heat["total_exported_J"],rows[-1,3],places=7)
        np.testing.assert_allclose(heat["exported_J"],np.diff(rows[:,3]),rtol=0,atol=1e-8)
        np.testing.assert_allclose(heat["imbalance_J"],0.,atol=1e-9)
        self.assertGreater(np.sqrt(heat["export_loss_covariance_J2"][0][0]),.25)

    def test_missing_training_power_scale(self):
        data,_ = case()
        data["efficiency_fit"]["readings"].pop(0)
        result = solve(**data)
        self.assertEqual(result["rank"],10)
        self.assertEqual(result["status"],"unresolved")
        self.assertNotIn("holdout",result)

    def test_power_tangents(self):
        data,_ = case()
        t = np.array([0.,.2,.8,2.,3.])
        streams = [(t,np.array(r[:len(t)])) for r in data["rates_kg_s"]]
        table = Fluid(**data["fluid"])
        x = np.log([.008,6.,2.,.4,.04,1.04,1.0506,.8,.9])

        def evaluate(point):
            audit = dict(samples=t)
            parts = np.array([[1.,0.],[.7,.3],[.4,.6],[0.,1.]])*np.exp(point[7:])
            eta = parts.sum(axis=1)
            _,y,j,_ = _history(t,streams,table.enthalpy([300.,320.]),table,310.,
                               np.array([1.,1.,0.,0.]),point,audit=audit,
                               bath=dict(temperature_K=296.,conductance_W_K=.04),
                               drift=np.linspace(-1,1,len(t)),heater=eta*np.array([8.,8.,0.,2.]),
                               wall_heater=eta*np.array([0.,1.,0.,.3]),log_power_jac=parts/eta[:,None])
            return y,j,audit

        _,jac,audit = evaluate(x)
        for j in (7,8):
            step = np.eye(9)[j]*1e-4
            y1,_,high = evaluate(x+step)
            y0,_,low = evaluate(x-step)
            np.testing.assert_allclose(jac[:,:,j],(y1-y0)/2e-4,atol=1e-7)
            for heat,key in (("exported_J","gradient"),("bath_loss_J","bath_gradient")):
                np.testing.assert_allclose((high[heat]-low[heat])/2e-4,audit[key][:,j],atol=1e-7)

    def test_invalid_observations_and_knots(self):
        data,_ = case()
        fit = data["efficiency_fit"]
        for row in ([0,1,1,0],[1,.5,5,.1],[3,0,1,.1],[0,16,2,.1],[1,0,np.nan,.1]):
            fit["readings"] = [row]
            with self.assertRaisesRegex(ValueError,"reading"):
                solve(**data)
        fit["readings"] = []
        data["bounds"]["eta_0"] = [.7,1.1]
        with self.assertRaisesRegex(ValueError,"efficiency bounds"):
            solve(**data)
        fit["weights"][0][0][0] = .8
        with self.assertRaisesRegex(ValueError,"weights"):
            solve(**data)
